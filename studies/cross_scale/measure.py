"""Lock discovery calibrations and nominations, then run evaluation on CrossScaleStore (schema v2)."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import time

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cs_io import (
    N_PERMUTATIONS,
    PINS,
    bind,
    digest,
    dump_json,
    load_plan,
    load_tv_map,
    read,
    require,
    save_ledger,
    sha,
    table,
)
from baselines import fit_out_of_chrom_pca, project_pca_ridge
from engine import run_cross_scale_pilot
from store import CrossScaleStore


def load_panel(panel_dir: Path) -> tuple[np.ndarray, dict[int, tuple[np.ndarray, np.ndarray]]]:
    bind()
    for name in ("panel.tsv", "markers.snp", "panel.npz"):
        pin = PINS["merged_45panel/" + name]
        path = panel_dir / name
        require(path.stat().st_size == int(pin["bytes"]) and digest(path) == pin["sha256"], f"Input mismatch: {name}")
    with np.load(panel_dir / "panel.npz") as z:
        require(
            z["genetic_id"].tolist() == [r["genetic_id"] for r in read(panel_dir / "panel.tsv")],
            "Panel row order mismatch",
        )
        require(str(z["snp_sha256"]) == PINS["merged_45panel/markers.snp"]["sha256"], "Map digest mismatch")
        packed = z["packed_mat"]
    packed.setflags(write=False)
    tv_map = load_tv_map(panel_dir / "markers.snp")
    return packed, tv_map


def build_unified_pca(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict,
    include_evaluation: bool,
) -> tuple[dict, list[dict]]:
    roles = plan["roles"]
    ref_rows = np.array([e[0] for e in roles["reference"]], dtype=np.int64)
    model = fit_out_of_chrom_pca(packed, tv_map, ref_rows)
    active = ("reference", "catalog", "fit", "discovery", "evaluation") if include_evaluation else ("reference", "catalog", "fit", "discovery")
    bundle = {}
    for r in active:
        rows_r = np.array([e[0] for e in roles[r]], dtype=np.int64)
        pcs, cov = project_pca_ridge(packed, rows_r, model)
        bundle[r] = {"pcs": pcs, "cov": cov}
    summary = [{
        "view": "unified_five_role",
        "pca_markers_chr1_19": int(len(model.cols)),
        "ref_n": int(len(ref_rows)),
        "pc1_var": round(float(model.variance_explained[0]), 6),
        "pc1_10_var": round(float(model.variance_explained.sum()), 6),
    }]
    return bundle, summary


def _seal_rows(tables: dict[str, list[dict]]) -> list[dict]:
    return [
        {"file": f"{name}.tsv", "bytes": len(table(recs)), "sha256": sha(table(recs))}
        for name, recs in sorted(tables.items())
    ]


def run_lock(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    plan = load_plan(args.plan)
    packed, tv_map = load_panel(args.panel)
    pca_bundle, pca_summary = build_unified_pca(packed, tv_map, plan, include_evaluation=False)

    store = CrossScaleStore(
        name="cross-scale-chr20-22-lock",
        metadata={"collection": plan["collection"], "pilot_chroms": plan["pilot_chroms"], "stage": "lock"},
    )
    res = run_cross_scale_pilot(store, packed, tv_map, plan, pca_bundle, include_evaluation=False)
    census = store.validate()

    tables = {
        "pca_summary": pca_summary,
        "calibration": [res["calibration"]],
        "b1_proposals": res["b1_proposals"] or [{"core_vid": "NONE", "flank_vid": "NONE", "disc_dev_gain": 0.0}],
        "support_census": [{
            **res["census_extra"],
            "store_blocks": census["blocks"],
            "store_vertices": census["vertices"],
            "store_incidences": census["incidences"],
            "store_edges": census["edges"],
            "store_cross_scale_edges": census["cross_scale_edges"],
        }],
    }
    args.output.mkdir(parents=True, exist_ok=False)
    for name, recs in sorted(tables.items()):
        (args.output / f"{name}.tsv").write_bytes(table(recs))
    dump_json(args.output / "frozen_state.json", {
        "calibration": res["calibration"],
        "b1_proposals": res["b1_proposals"],
    })
    seal_path = args.output / "seal.tsv"
    seal_path.write_bytes(table(_seal_rows(tables)))
    print(f"Cross-scale lock complete in {time.monotonic() - t0:.2f}s | seal={digest(seal_path)}", flush=True)
    print("Calibration:", res["calibration"], flush=True)
    print("Support census:", tables["support_census"][0], flush=True)


def run_test(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    frozen = args.frozen
    require(digest(frozen / "seal.tsv") == args.sha, "Discovery seal SHA mismatch")
    for pin in read(frozen / "seal.tsv"):
        require(digest(frozen / pin["file"]) == pin["sha256"], f"Frozen file changed: {pin['file']}")
    frozen_state = json.loads((frozen / "frozen_state.json").read_text(encoding="utf-8"))

    plan = load_plan(args.plan)
    packed, tv_map = load_panel(args.panel)
    pca_bundle, pca_summary = build_unified_pca(packed, tv_map, plan, include_evaluation=True)

    store = CrossScaleStore(
        name="cross-scale-chr20-22",
        metadata={"collection": plan["collection"], "pilot_chroms": plan["pilot_chroms"], "stage": "test"},
    )
    res = run_cross_scale_pilot(
        store, packed, tv_map, plan, pca_bundle,
        include_evaluation=True,
        frozen_state=frozen_state,
        n_permutations=args.permutations,
        workers=args.workers,
    )
    require(res["calibration"] == frozen_state["calibration"], "Discovery calibration drifted")
    require(res["b1_proposals"] == frozen_state["b1_proposals"], "Discovery B1 proposals drifted")

    census = store.validate()
    args.output.mkdir(parents=True, exist_ok=False)
    store.save(args.output / "store", include_profiles=True)
    reloaded = CrossScaleStore.load(args.output / "store", verify_digests=True)
    require(reloaded.census() == census, "Reloaded CrossScaleStore census mismatch")

    census_row = {
        **res["census_extra"],
        "single_scale_flank_eval": res["single_scale_flank_eval"],
        "store_blocks": census["blocks"],
        "store_vertices": census["vertices"],
        "store_incidences": census["incidences"],
        "store_incidences_supported": census["incidences_supported"],
        "store_edges": census["edges"],
        "store_cross_scale_edges": census["cross_scale_edges"],
        "store_profiles": census["profiles"],
        "store_manifest_sha256": digest(args.output / "store/manifest.json"),
    }
    ledger_tables = {
        "pca_summary": pca_summary,
        "calibration": [res["calibration"]],
        "support_census": [census_row],
        "eval_a1": res["eval_a1"] or [{"core_index": -1}],
        "eval_a2": res["eval_a2"] or [{"core_index": -1}],
        "eval_b1": res["eval_b1"] or [{"core_idx": -1, "pass_b1": 0}],
        "eval_b2": res["eval_b2"] or [{"core_index": -1}],
        "eval_c1": res["eval_c1"] or [{"core_index": -1}],
        "eval_c2": res["eval_c2"] or [{"core_index": -1}],
        "perm_b1": [res["perm_b1"]],
    }
    save_ledger(args.output / "ledger", ledger_tables)
    print(f"Cross-scale pilot complete in {time.monotonic() - t0:.2f}s | store_manifest_sha={census_row['store_manifest_sha256']}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["lock", "test"])
    parser.add_argument("panel", type=Path)
    parser.add_argument("plan", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--permutations", type=int, default=N_PERMUTATIONS)
    parser.add_argument("--frozen", type=Path)
    parser.add_argument("--sha")
    cli = parser.parse_args()
    if cli.stage == "lock":
        run_lock(cli)
    else:
        require(cli.frozen is not None and cli.sha is not None, "--frozen and --sha required for test")
        run_test(cli)
