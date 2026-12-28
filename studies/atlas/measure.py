"""Lock discovery nominations and test both pluggable builders in one shared AtlasStore."""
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
if str(ROOT / "builders") not in sys.path:
    sys.path.insert(0, str(ROOT / "builders"))

from baselines import fit_out_of_chrom_pca, project_pca_ridge
from ibd_clade import run_ibd_clade_builder
from records_io import (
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
from short_ld import run_short_ld_builder
from store import AtlasStore


def load_panel(panel_dir: Path) -> tuple[np.ndarray, dict[int, tuple[np.ndarray, np.ndarray]]]:
    bind()
    for name in ("panel.tsv", "markers.snp", "panel.npz"):
        pin = PINS["merged_45panel/" + name]
        path = panel_dir / name
        require(path.stat().st_size == int(pin["bytes"]) and digest(path) == pin["sha256"], f"Input digest mismatch: {name}")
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


def build_view_pcas(
    packed: np.ndarray,
    tv_map: dict[int, tuple[np.ndarray, np.ndarray]],
    plan: dict,
    include_evaluation: bool,
) -> tuple[dict, dict, list[dict]]:
    """Fit chr1-19 out-of-chromosome PCA per view strictly on each view's reference split."""
    pca_v1: dict = {}
    pca_v2: dict = {}
    summary: list[dict] = []

    for view_key, dest, roles_list in (
        ("view1_unrelated_sites", pca_v1, ("reference", "catalog", "discovery", "evaluation")),
        ("view2_ibd_clusters", pca_v2, ("reference", "fit", "discovery", "evaluation")),
    ):
        vdata = plan[view_key]
        ref_rows = np.array([e[0] for e in vdata["reference"]], dtype=np.int64)
        model = fit_out_of_chrom_pca(packed, tv_map, ref_rows)
        active_roles = roles_list if include_evaluation else tuple(r for r in roles_list if r != "evaluation")
        for r in active_roles:
            rows_r = np.array([e[0] for e in vdata[r]], dtype=np.int64)
            pcs, cov = project_pca_ridge(packed, rows_r, model)
            dest[r] = {"pcs": pcs, "cov": cov}
        summary.append({
            "view": view_key,
            "pca_markers_chr1_19": int(len(model.cols)),
            "ref_n": int(len(ref_rows)),
            "pc1_var": round(float(model.variance_explained[0]), 6),
            "pc1_10_var": round(float(model.variance_explained.sum()), 6),
        })
    return pca_v1, pca_v2, summary


def _seal_rows(tables: dict[str, list[dict]]) -> list[dict]:
    return [
        {"file": f"{name}.tsv", "bytes": len(table(recs)), "sha256": sha(table(recs))}
        for name, recs in sorted(tables.items())
    ]


def _flatten_short_ld_proposals(tracks: dict[str, list[dict]]) -> list[dict]:
    rows = []
    for tname in ("raw", "pc_adj", "branch"):
        for r in tracks[tname]:
            rec = dict(r)
            rec.setdefault("core_idx", -1)
            rows.append(rec)
    return rows


def run_lock(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    plan = load_plan(args.plan)
    packed, tv_map = load_panel(args.panel)
    pca_v1, pca_v2, pca_summary = build_view_pcas(packed, tv_map, plan, include_evaluation=False)

    store = AtlasStore(
        name="atlas-pilot-chr20-22-lock",
        metadata={"collection": plan["collection"], "pilot_chroms": plan["pilot_chroms"], "stage": "lock"},
    )
    ibd_res = run_ibd_clade_builder(store, packed, tv_map, plan, pca_v2, include_evaluation=False)
    sld_res = run_short_ld_builder(store, packed, tv_map, plan, pca_v1, include_evaluation=False)
    census = store.validate()

    tables = {
        "pca_summary": pca_summary,
        "ibd_cores": ibd_res["core_inventory"],
        "ibd_cross_proposals": ibd_res["cross_proposals"] or [{"src_vid": "NONE", "dst_vid": "NONE", "disc_dev_gain": 0.0}],
        "short_ld_proposals": _flatten_short_ld_proposals(sld_res["disc_tracks"]) or [{"track": "NONE", "src_vid": "NONE", "dst_vid": "NONE", "disc_dev_gain": 0.0}],
        "support_census": [{
            "ibd_cores": len(ibd_res["core_inventory"]),
            "ibd_two_copy_splits": ibd_res["two_copy_splits"],
            "ibd_branches": ibd_res["n_branches"],
            "ibd_cross_proposals": len(ibd_res["cross_proposals"]),
            "sld_windows": sld_res["n_windows"],
            "sld_local_vertices": sld_res["n_local_vertices"],
            "sld_1_5cm_candidates": sld_res["total_1_5cm_candidates"],
            "sld_1_5cm_supported": sld_res["supported_1_5cm_branches"],
            "sld_raw_proposals": len(sld_res["disc_tracks"]["raw"]),
            "sld_pc_adj_proposals": len(sld_res["disc_tracks"]["pc_adj"]),
            "sld_branch_proposals": len(sld_res["disc_tracks"]["branch"]),
            "store_blocks": census["blocks"],
            "store_vertices": census["vertices"],
            "store_incidences": census["incidences"],
            "store_edges": census["edges"],
        }],
    }
    args.output.mkdir(parents=True, exist_ok=False)
    for name, recs in sorted(tables.items()):
        (args.output / f"{name}.tsv").write_bytes(table(recs))
    dump_json(args.output / "frozen_nominations.json", {
        "ibd_cross": ibd_res["cross_proposals"],
        "short_ld_tracks": sld_res["disc_tracks"],
    })
    seal_tbl = _seal_rows(tables)
    seal_path = args.output / "seal.tsv"
    seal_path.write_bytes(table(seal_tbl))
    print(f"Discovery lock complete in {time.monotonic() - t0:.2f}s | seal={digest(seal_path)}", flush=True)
    print("Support census:", tables["support_census"][0], flush=True)


def run_test(args: argparse.Namespace) -> None:
    t0 = time.monotonic()
    frozen = args.frozen
    require(digest(frozen / "seal.tsv") == args.sha, "Discovery seal SHA mismatch")
    for pin in read(frozen / "seal.tsv"):
        require(digest(frozen / pin["file"]) == pin["sha256"], f"Frozen file changed: {pin['file']}")
    frozen_nom = json.loads((frozen / "frozen_nominations.json").read_text(encoding="utf-8"))

    plan = load_plan(args.plan)
    packed, tv_map = load_panel(args.panel)
    pca_v1, pca_v2, pca_summary = build_view_pcas(packed, tv_map, plan, include_evaluation=True)

    store = AtlasStore(
        name="atlas-pilot-chr20-22",
        metadata={"collection": plan["collection"], "pilot_chroms": plan["pilot_chroms"], "stage": "test"},
    )
    ibd_res = run_ibd_clade_builder(
        store, packed, tv_map, plan, pca_v2,
        include_evaluation=True,
        frozen_cross=frozen_nom["ibd_cross"],
        n_permutations=args.permutations,
        workers=args.workers,
    )
    sld_res = run_short_ld_builder(
        store, packed, tv_map, plan, pca_v1,
        include_evaluation=True,
        frozen_tracks=frozen_nom["short_ld_tracks"],
        n_permutations=args.permutations,
        workers=args.workers,
    )

    # Verify discovery nominations reproduced identically before saving evaluation
    require(ibd_res["cross_proposals"] == frozen_nom["ibd_cross"], "IBD discovery proposals drifted during evaluation")
    require(sld_res["disc_tracks"] == frozen_nom["short_ld_tracks"], "Short-LD discovery proposals drifted during evaluation")

    census = store.validate()
    args.output.mkdir(parents=True, exist_ok=False)
    manifest = store.save(args.output / "store", include_profiles=True)
    # Round-trip reload verification
    reloaded = AtlasStore.load(args.output / "store", verify_digests=True)
    require(reloaded.census() == census, "Reloaded AtlasStore census mismatch")

    perm_rows = [ibd_res["perm_summary"], *sld_res["perm_summary"]]
    census_row = {
        "ibd_cores": len(ibd_res["core_inventory"]),
        "ibd_two_copy_splits": ibd_res["two_copy_splits"],
        "ibd_branches": ibd_res["n_branches"],
        "ibd_cross_proposals": len(ibd_res["cross_proposals"]),
        "sld_windows": sld_res["n_windows"],
        "sld_local_vertices": sld_res["n_local_vertices"],
        "sld_1_5cm_candidates": sld_res["total_1_5cm_candidates"],
        "sld_1_5cm_supported": sld_res["supported_1_5cm_branches"],
        "sld_raw_proposals": len(sld_res["disc_tracks"]["raw"]),
        "sld_pc_adj_proposals": len(sld_res["disc_tracks"]["pc_adj"]),
        "sld_branch_proposals": len(sld_res["disc_tracks"]["branch"]),
        "store_blocks": census["blocks"],
        "store_vertices": census["vertices"],
        "store_incidences": census["incidences"],
        "store_incidences_supported": census["incidences_supported"],
        "store_edges": census["edges"],
        "store_profiles": census["profiles"],
        "store_manifest_sha256": digest(args.output / "store/manifest.json"),
    }

    ledger_tables = {
        "pca_summary": pca_summary,
        "support_census": [census_row],
        "ibd_cores": ibd_res["core_inventory"],
        "ibd_eval_carriers": ibd_res["eval_carriers"] or [{"core_index": -1}],
        "ibd_eval_alleles": ibd_res["eval_alleles"] or [{"core_index": -1}],
        "ibd_eval_flanks": ibd_res["eval_flanks"] or [{"branch_vid": "NONE"}],
        "ibd_eval_cross": ibd_res["eval_cross"] or [{"src_vid": "NONE", "dst_vid": "NONE", "pass_1c": 0}],
        "sld_eval_ld": sld_res["eval_ld"] or [{"chrom": -1}],
        "sld_eval_cross": sld_res["eval_cross"] or [{"track": "NONE", "src_vid": "NONE", "dst_vid": "NONE", "pass_2c": 0}],
        "perm_summary": perm_rows,
    }
    save_ledger(args.output / "ledger", ledger_tables)
    print(f"Dual-builder pilot complete in {time.monotonic() - t0:.2f}s | store_manifest_sha={census_row['store_manifest_sha256']}", flush=True)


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
    cli_args = parser.parse_args()
    if cli_args.stage == "lock":
        run_lock(cli_args)
    else:
        require(cli_args.frozen is not None and cli_args.sha is not None, "--frozen and --sha required for test")
        run_test(cli_args)
