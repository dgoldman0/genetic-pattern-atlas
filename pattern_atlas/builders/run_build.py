"""Command-line builder runner for producing and evaluating a schema: 1 AtlasStore.

Requires the compute extra and pinned read-only inputs supplied via CLI arguments.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import time
from typing import Any

import numpy as np

from ..adapters.discovery import CATALOG_REVIEW_PRESETS, catalog_review_policy, load_packed_panel
from ..models.baselines import fit_loco_pca_suite, project_pca_ridge
from ..store import AtlasStore
from .partition import build_catalog_partition, build_partition
from .pipeline import PAIR_CORE_ALLOWED_SUPPORTS, build_and_evaluate


def parse_chroms(spec: str) -> list[int]:
    out: set[int] = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            lo, hi = part.split("-", 1)
            for c in range(int(lo), int(hi) + 1):
                out.add(c)
        else:
            out.add(int(part))
    chroms = sorted(out)
    if not chroms or any(not 1 <= c <= 22 for c in chroms):
        raise ValueError(f"Invalid autosomal chromosome list: {spec!r}")
    return chroms


def run_build(
    release_dir: Path,
    panel_dir: Path,
    out_dir: Path,
    chroms: list[int],
    name: str,
    expected_collection: str | None = None,
    include_evaluation: bool = False,
    n_pcs: int = 10,
    mode: str = "benchmark",
    review_policy: str = "catalog",
    include_unassessed: bool = True,
    include_alternate_maps: bool = True,
    include_jewish_exploratory: bool = True,
    include_pair_cores: bool = True,
    source_panel: str = "merged_45panel",
) -> dict[str, Any]:
    if mode not in ("benchmark", "catalog"):
        raise ValueError(f"Unknown build mode {mode!r}; expected 'benchmark' or 'catalog'")
    if mode == "catalog" and include_evaluation:
        raise ValueError("Descriptive catalog mode cannot run held-out evaluation; use --mode benchmark")

    t0 = time.perf_counter()
    if mode == "catalog":
        plan, part_census = build_catalog_partition(
            release_dir=release_dir,
            roster_path=panel_dir / "panel.tsv",
            chroms=chroms,
            markers_path=panel_dir / "markers.snp",
            expected_collection=expected_collection,
            review_policy=review_policy,
            include_unassessed=include_unassessed,
            include_alternate_maps=include_alternate_maps,
            include_jewish_exploratory=include_jewish_exploratory,
        )
    else:
        plan, part_census = build_partition(
            release_dir=release_dir,
            roster_path=panel_dir / "panel.tsv",
            chroms=chroms,
            expected_collection=expected_collection,
        )
    if source_panel != "merged_45panel":
        plan["source_panel"] = source_panel
    t_part = time.perf_counter()

    packed, _, tv_map = load_packed_panel(panel_dir)
    t_panel = time.perf_counter()

    pca_by_chrom: dict[int, dict[str, dict[str, np.ndarray]]] = {}
    if mode == "benchmark":
        ref_rows = np.array([e[0] for e in plan["roles"]["reference"]], dtype=np.int64)
        loco_models = fit_loco_pca_suite(packed, tv_map, ref_rows, target_chroms=chroms, n_components=n_pcs)
        active_roles = ("fit", "discovery", "evaluation") if include_evaluation else ("fit", "discovery")
        for c in chroms:
            model_c = loco_models[c]
            pca_by_chrom[c] = {}
            for role in active_roles:
                rows_r = np.array([e[0] for e in plan["roles"][role]], dtype=np.int64)
                pcs, cov = project_pca_ridge(packed, rows_r, model_c)
                pca_by_chrom[c][role] = {"pcs": pcs, "coverage": cov}
    t_pca = time.perf_counter()

    if mode == "catalog":
        store_meta: dict[str, Any] = {
            "mode": "catalog",
            "chroms": chroms,
            "source_release": plan["release"],
            "source_collection": plan["collection"],
            "review_policy": plan["policy"]["review_policy"],
            "reviews": list(plan["policy"]["reviews"]),
            "include_unassessed": bool(include_unassessed),
            "include_alternate_maps": bool(include_alternate_maps),
            "include_jewish_exploratory": bool(include_jewish_exploratory),
            "include_pair_cores": bool(include_pair_cores),
            "pair_core_supports": sorted(PAIR_CORE_ALLOWED_SUPPORTS) if include_pair_cores else [],
        }
        if source_panel not in ("merged_45panel", "merged_45panel_tarrega"):
            store_meta["source_panel"] = source_panel
    else:
        store_meta = {
            "chroms": chroms,
            "source_release": plan["release"],
            "source_collection": plan["collection"],
            "n_pcs": n_pcs,
            "include_evaluation": include_evaluation,
        }

    store = AtlasStore(name=name, metadata=store_meta)
    summary = build_and_evaluate(
        store=store,
        packed=packed,
        tv_map=tv_map,
        plan=plan,
        pca_by_chrom=pca_by_chrom,
        include_evaluation=include_evaluation,
        include_pair_cores=include_pair_cores if mode == "catalog" else False,
    )
    t_build = time.perf_counter()

    out_dir.mkdir(parents=True, exist_ok=True)
    store_dir = out_dir / "store"
    manifest = store.save(store_dir, include_profiles=True)
    t_save = time.perf_counter()

    if summary.get("eval_cores"):
        eval_tsv = out_dir / "eval_cores.tsv"
        cols = list(summary["eval_cores"][0].keys())
        with eval_tsv.open("w", encoding="utf-8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(summary["eval_cores"])

    report = {
        "name": name,
        "chroms": chroms,
        "partition": part_census,
        "summary": {k: v for k, v in summary.items() if k != "eval_cores"},
        "n_eval_cores": len(summary.get("eval_cores", [])),
        "store_census": manifest["census"],
        "timings_sec": {
            "partition": round(t_part - t0, 3),
            "load_panel": round(t_panel - t_part, 3),
            "loco_pca": round(t_pca - t_panel, 3),
            "build_and_eval": round(t_build - t_pca, 3),
            "save_store": round(t_save - t_build, 3),
            "total": round(t_save - t0, 3),
        },
    }
    if summary.get("eval_cores"):
        rows = summary["eval_cores"]
        def _mean(key: str) -> float:
            vals = [float(r[key]) for r in rows if not np.isnan(float(r[key]))]
            return round(float(np.mean(vals)), 6) if vals else float("nan")

        report["eval_aggregates"] = {
            "auc_pc_net": _mean("auc_pc_net"),
            "auc_cons_net": _mean("auc_cons_net"),
            "auc_mp_net": _mean("auc_mp_net"),
            "auc_mc_sum_net": _mean("auc_mc_sum_net"),
            "auc_mc_hmm_net": _mean("auc_mc_hmm_net"),
            "auc_sp_mc_net": _mean("auc_sp_mc_net"),
            "auc_sp_gated_flank_net": _mean("auc_sp_gated_flank_net"),
            "auc_fu_gated_flank_net": _mean("auc_fu_gated_flank_net"),
            "brier_ref": _mean("brier_ref"),
            "brier_cons": _mean("brier_cons"),
            "brier_mp_loo": _mean("brier_mp_loo"),
            "brier_mc_loo": _mean("brier_mc_loo"),
            "brier_mc_blend_loo": _mean("brier_mc_blend_loo"),
            "sparse_flank_wins": sum(1 for r in rows if r["auc_sp_gated_flank_net"] > r["auc_sp_mc_net"] + 1e-6),
            "sparse_flank_ties": sum(1 for r in rows if abs(r["auc_sp_gated_flank_net"] - r["auc_sp_mc_net"]) <= 1e-6),
            "sparse_flank_losses": sum(1 for r in rows if r["auc_sp_gated_flank_net"] < r["auc_sp_mc_net"] - 1e-6),
            "full_flank_wins": sum(1 for r in rows if r["auc_fu_gated_flank_net"] > r["auc_mc_sum_net"] + 1e-6),
            "full_flank_ties": sum(1 for r in rows if abs(r["auc_fu_gated_flank_net"] - r["auc_mc_sum_net"]) <= 1e-6),
            "full_flank_losses": sum(1 for r in rows if r["auc_fu_gated_flank_net"] < r["auc_mc_sum_net"] - 1e-6),
            "mc_beats_mp_brier": sum(1 for r in rows if r["brier_mc_loo"] < r["brier_mp_loo"] - 1e-9),
            "mc_blend_beats_mp_brier": sum(1 for r in rows if r["brier_mc_blend_loo"] < r["brier_mp_loo"] - 1e-9),
            "mc_blend_beats_cons_brier": sum(1 for r in rows if r["brier_mc_blend_loo"] < r["brier_cons"] - 1e-9),
        }

    (out_dir / "build_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--release-dir", type=Path, required=True)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--chroms", default="20-22", help="Autosome spec, e.g. '20-22' or '1-22'")
    parser.add_argument("--name", default="genetic-pattern-atlas")
    parser.add_argument("--expected-collection", default=None)
    parser.add_argument("--mode", choices=("benchmark", "catalog"), default="benchmark")
    parser.add_argument("--review-policy", type=catalog_review_policy,
                        choices=tuple(CATALOG_REVIEW_PRESETS), default="catalog")
    parser.add_argument("--exclude-unassessed", action="store_true")
    parser.add_argument("--exclude-alternate-maps", action="store_true")
    parser.add_argument("--exclude-jewish-exploratory", action="store_true")
    parser.add_argument("--exclude-pair-cores", action="store_true")
    parser.add_argument("--include-evaluation", action="store_true")
    parser.add_argument("--n-pcs", type=int, default=10)
    parser.add_argument("--source-panel", default="merged_45panel", help="Source genotype bundle label recorded on blocks")
    args = parser.parse_args(argv)

    chroms = parse_chroms(args.chroms)
    report = run_build(
        release_dir=args.release_dir,
        panel_dir=args.panel_dir,
        out_dir=args.out_dir,
        chroms=chroms,
        name=args.name,
        expected_collection=args.expected_collection,
        include_evaluation=args.include_evaluation,
        n_pcs=args.n_pcs,
        mode=args.mode,
        review_policy=args.review_policy,
        include_unassessed=not args.exclude_unassessed,
        include_alternate_maps=not args.exclude_alternate_maps,
        include_jewish_exploratory=not args.exclude_jewish_exploratory,
        include_pair_cores=not args.exclude_pair_cores,
        source_panel=args.source_panel,
    )
    print(json.dumps(report, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
