"""Aggregate pre-registered cross-scale pilot decisions and summary tables from the archive."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from cs_io import EVIDENCE, load_ledger, require, table


def _fcol(rows: list[dict[str, str]], key: str) -> np.ndarray:
    return np.array([float(r[key]) for r in rows if key in r and r[key] not in ("", ".", "nan")], dtype=np.float64)


def summarize(archive_dir: Path) -> dict[str, list[dict[str, Any]]]:
    tables, _ = load_ledger(archive_dir / "ledger")
    census = tables["support_census"][0]
    cal = tables["calibration"][0]

    # A1: Copy-resolved carrier recovery
    a1 = [r for r in tables["eval_a1"] if int(r.get("core_index", -1)) >= 0]
    n_a1 = len(a1)
    auc_pc_net = _fcol(a1, "auc_pc_net")
    auc_v1_net = _fcol(a1, "auc_v1_net")
    auc_mp_net = _fcol(a1, "auc_mp_net")
    auc_v2_net = _fcol(a1, "auc_v2_net")
    auc_cs_net = _fcol(a1, "auc_cs_int_net")
    mean_pc_net = float(auc_pc_net.mean()) if len(auc_pc_net) else 0.0
    mean_v1_net = float(auc_v1_net.mean()) if len(auc_v1_net) else 0.0
    mean_mp_net = float(auc_mp_net.mean()) if len(auc_mp_net) else 0.0
    mean_v2_net = float(auc_v2_net.mean()) if len(auc_v2_net) else 0.0
    mean_cs_net = float(auc_cs_net.mean()) if len(auc_cs_net) else 0.0
    v2_beats_v1_net = int(sum(float(r["auc_v2_net"]) > float(r["auc_v1_net"]) for r in a1 if r["auc_v2_net"] != "."))
    v2_beats_mp_net = int(sum(float(r["auc_v2_net"]) >= float(r["auc_mp_net"]) for r in a1 if r["auc_v2_net"] != "."))
    cs_beats_v2_net = int(sum(float(r["auc_cs_int_net"]) > float(r["auc_v2_net"]) for r in a1 if r["auc_cs_int_net"] != "."))
    pass_a1 = int(n_a1 >= 15 and mean_v2_net > mean_v1_net)

    # A2: Strict LOO interior allele Brier score
    a2 = [r for r in tables["eval_a2"] if int(r.get("core_index", -1)) >= 0]
    g_cs_pc = _fcol(a2, "gain_cs_vs_pc")
    g_cs_v1 = _fcol(a2, "gain_cs_vs_v1")
    g_cs_v2 = _fcol(a2, "gain_cs_vs_v2")
    g_cs_mp = _fcol(a2, "gain_cs_vs_mp_loo")
    g_v2_mp = _fcol(a2, "gain_v2_vs_mp_loo")
    mean_cs_pc = float(g_cs_pc.mean()) if len(g_cs_pc) else 0.0
    mean_cs_v1 = float(g_cs_v1.mean()) if len(g_cs_v1) else 0.0
    mean_cs_v2 = float(g_cs_v2.mean()) if len(g_cs_v2) else 0.0
    mean_cs_mp = float(g_cs_mp.mean()) if len(g_cs_mp) else 0.0
    mean_v2_mp = float(g_v2_mp.mean()) if len(g_v2_mp) else 0.0
    pass_a2 = int(len(a2) > 0 and mean_cs_pc > 0.0 and mean_cs_v1 > 0.0)

    # B1: Core -> flanking short-LD prediction + PC-stratified permutations
    b1 = [r for r in tables["eval_b1"] if int(r.get("core_idx", -1)) >= 0]
    b1_g_pc = _fcol(b1, "gain_vs_pc")
    b1_mean_pc = float(b1_g_pc.mean()) if len(b1_g_pc) else 0.0
    b1_pos_pc = int((b1_g_pc > 0).sum())
    b1_pass_cnt = int(sum(int(r["pass_b1"]) for r in b1))
    b1_min_p = min((float(r["p_max_pc_perm"]) for r in b1), default=1.0)
    b1_unique_cores = len({r["core_vid"] for r in b1})
    ss_flank_eval = int(census["single_scale_flank_eval"])
    pass_b1 = int(b1_mean_pc > 0.0 and b1_pass_cnt >= 1 and b1_unique_cores > ss_flank_eval)

    # B2: Flanking short-LD rescues 50%-masked sparse core recovery
    b2 = [r for r in tables["eval_b2"] if int(r.get("core_index", -1)) >= 0]
    sp_alone = _fcol(b2, "auc_sparse_v2_net")
    sp_plus = _fcol(b2, "auc_sparse_v2_plus_flank_net")
    fl_only = _fcol(b2, "auc_flank_sld_only_net")
    fu_alone = _fcol(b2, "auc_full_v2_net")
    fu_plus = _fcol(b2, "auc_full_v2_plus_flank_net")
    sp_diff = sp_plus - sp_alone if len(sp_alone) else np.zeros(0)
    sp_wins = int((sp_diff > 0).sum())
    mean_sp_gain = float(sp_diff.mean()) if len(sp_diff) else 0.0
    pass_b2 = int(len(b2) > 0 and mean_sp_gain > 0.0 and sp_wins > len(b2) / 2.0)

    # C1: Flanking short-LD alone distinguishes core copies A vs B
    c1 = [r for r in tables["eval_c1"] if int(r.get("core_index", -1)) >= 0]
    c1_auc_fl = _fcol(c1, "auc_flank_sld")
    c1_auc_pc = _fcol(c1, "auc_pc")
    c1_b_gain = _fcol(c1, "gain_brier_vs_pc")
    mean_c1_auc = float(c1_auc_fl.mean()) if len(c1_auc_fl) else 0.0
    mean_c1_pc = float(c1_auc_pc.mean()) if len(c1_auc_pc) else 0.0
    mean_c1_bgain = float(c1_b_gain.mean()) if len(c1_b_gain) else 0.0
    pass_c1 = int(len(c1) > 0 and mean_c1_auc > 0.60 and (len(c1_b_gain) == 0 or mean_c1_bgain > 0.0))

    # C2: Left-flank -> right-flank coupling among core carriers
    c2 = [r for r in tables["eval_c2"] if int(r.get("core_index", -1)) >= 0]
    c2_g_pc = _fcol(c2, "gain_vs_pc")
    mean_c2_pc = float(c2_g_pc.mean()) if len(c2_g_pc) else 0.0
    c2_wins = int((c2_g_pc > 0).sum())

    decisions = [
        {
            "criterion": "store_v2_cross_scale_integrity",
            "pass": int(int(census["store_cross_scale_edges"]) > 0),
            "detail": f"blocks={census['store_blocks']},vertices={census['store_vertices']},incidences={census['store_incidences']},edges={census['store_edges']},cross_scale_edges={census['store_cross_scale_edges']}",
        },
        {
            "criterion": "A1_copy_resolved_carrier_recovery",
            "pass": pass_a1,
            "detail": f"cores={n_a1},auc_net_v2={mean_v2_net:.4f},v1={mean_v1_net:.4f},mp={mean_mp_net:.4f},cs_int={mean_cs_net:.4f},pc={mean_pc_net:.4f}",
        },
        {
            "criterion": "A2_cross_scale_interior_alleles",
            "pass": pass_a2,
            "detail": f"cores={len(a2)},alpha={cal['best_alpha_allele']},gain_pc={mean_cs_pc:.6f},gain_v1={mean_cs_v1:.6f},gain_v2={mean_cs_v2:.6f},gain_mp_loo={mean_cs_mp:.6f}",
        },
        {
            "criterion": "B1_core_to_flank_short_ld",
            "pass": pass_b1,
            "detail": f"links={len(b1)},cores={b1_unique_cores}_vs_ss={ss_flank_eval},beat_pc={b1_pos_pc},pass_perm={b1_pass_cnt},mean_gain_pc={b1_mean_pc:.6f},min_p={b1_min_p:.4f}",
        },
        {
            "criterion": "B2_flank_short_ld_sparse_rescue",
            "pass": pass_b2,
            "detail": f"cores={len(b2)},sparse_v2={float(sp_alone.mean()) if len(sp_alone) else 0:.4f},plus_flank={float(sp_plus.mean()) if len(sp_plus) else 0:.4f},gain={mean_sp_gain:.4f},wins={sp_wins}/{len(b2)}",
        },
        {
            "criterion": "C1_flank_short_ld_copy_diff",
            "pass": pass_c1,
            "detail": f"cores={len(c1)},auc_flank_sld={mean_c1_auc:.4f},auc_pc={mean_c1_pc:.4f},brier_gain_pc={mean_c1_bgain:.6f}",
        },
    ]

    summary_a = [{
        "cores_eval": n_a1,
        "total_eval_pos": int(sum(int(r["n_eval_pos"]) for r in a1)),
        "cross_site_eval_pos": int(sum(int(r["n_eval_cross_site"]) for r in a1)),
        "mean_auc_pc_all": round(float(_fcol(a1, "auc_pc_all").mean()), 6) if a1 else 0.0,
        "mean_auc_v1_all": round(float(_fcol(a1, "auc_v1_all").mean()), 6) if a1 else 0.0,
        "mean_auc_mp_all": round(float(_fcol(a1, "auc_mp_all").mean()), 6) if a1 else 0.0,
        "mean_auc_v2_all": round(float(_fcol(a1, "auc_v2_all").mean()), 6) if a1 else 0.0,
        "mean_auc_cs_int_all": round(float(_fcol(a1, "auc_cs_int_all").mean()), 6) if a1 else 0.0,
        "mean_auc_pc_net": round(mean_pc_net, 6),
        "mean_auc_v1_net": round(mean_v1_net, 6),
        "mean_auc_mp_net": round(mean_mp_net, 6),
        "mean_auc_v2_net": round(mean_v2_net, 6),
        "mean_auc_cs_int_net": round(mean_cs_net, 6),
        "v2_beats_v1_net": v2_beats_v1_net,
        "v2_ge_mp_net": v2_beats_mp_net,
        "cs_beats_v2_net": cs_beats_v2_net,
        "a2_cores": len(a2),
        "best_alpha": cal["best_alpha_allele"],
        "mean_brier_ref": round(float(_fcol(a2, "brier_ref").mean()), 6) if a2 else 0.0,
        "mean_brier_pc": round(float(_fcol(a2, "brier_pc").mean()), 6) if a2 else 0.0,
        "mean_brier_mp_loo": round(float(_fcol(a2, "brier_max_pair_loo").mean()), 6) if a2 else 0.0,
        "mean_brier_v1": round(float(_fcol(a2, "brier_ibd_v1").mean()), 6) if a2 else 0.0,
        "mean_brier_v2_loo": round(float(_fcol(a2, "brier_ibd_v2_loo").mean()), 6) if a2 else 0.0,
        "mean_brier_sld_core": round(float(_fcol(a2, "brier_sld_core").mean()), 6) if a2 else 0.0,
        "mean_brier_cs": round(float(_fcol(a2, "brier_cross_scale").mean()), 6) if a2 else 0.0,
        "mean_gain_cs_vs_pc": round(mean_cs_pc, 6),
        "mean_gain_cs_vs_v1": round(mean_cs_v1, 6),
        "mean_gain_cs_vs_v2": round(mean_cs_v2, 6),
        "mean_gain_cs_vs_mp_loo": round(mean_cs_mp, 6),
        "mean_gain_v2_vs_mp_loo": round(mean_v2_mp, 6),
        "cs_beats_v1_alleles": int((g_cs_v1 > 0).sum()),
        "cs_beats_v2_alleles": int((g_cs_v2 > 0).sum()),
        "cs_beats_mp_loo_alleles": int((g_cs_mp > 0).sum()),
    }]

    summary_bc = [{
        "b1_links": len(b1),
        "b1_unique_cores": b1_unique_cores,
        "single_scale_flank_eval": ss_flank_eval,
        "b1_beat_pc": b1_pos_pc,
        "b1_pass_perm": b1_pass_cnt,
        "b1_mean_gain_pooled": round(float(_fcol(b1, "gain_vs_pooled").mean()), 6) if b1 else 0.0,
        "b1_mean_gain_pc": round(b1_mean_pc, 6),
        "b1_min_p_max": round(b1_min_p, 6),
        "b2_cores": len(b2),
        "b2_mean_flank_only_net": round(float(fl_only.mean()), 6) if len(fl_only) else 0.0,
        "b2_mean_sparse_v2_net": round(float(sp_alone.mean()), 6) if len(sp_alone) else 0.0,
        "b2_mean_sparse_plus_flank_net": round(float(sp_plus.mean()), 6) if len(sp_plus) else 0.0,
        "b2_sparse_wins": sp_wins,
        "b2_mean_full_v2_net": round(float(fu_alone.mean()), 6) if len(fu_alone) else 0.0,
        "b2_mean_full_plus_flank_net": round(float(fu_plus.mean()), 6) if len(fu_plus) else 0.0,
        "b2_full_wins": int((fu_plus > fu_alone).sum()) if len(fu_alone) else 0,
        "c1_cores": len(c1),
        "c1_mean_auc_pc": round(mean_c1_pc, 6),
        "c1_mean_auc_flank_sld": round(mean_c1_auc, 6),
        "c1_mean_brier_gain_pc": round(mean_c1_bgain, 6),
        "c2_cores": len(c2),
        "c2_wins_pc": c2_wins,
        "c2_mean_gain_pc": round(mean_c2_pc, 6),
    }]

    return {
        "decisions": decisions,
        "pca_summary": tables["pca_summary"],
        "calibration": tables["calibration"],
        "support_census": tables["support_census"],
        "summary_a": summary_a,
        "summary_bc": summary_bc,
        "perm_b1": tables["perm_b1"],
        "b1_top": sorted(b1, key=lambda r: (-float(r["gain_vs_pc"]), r["core_vid"]))[:25],
        "c1_results": c1 or [{"core_index": -1}],
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    out_tables = summarize(args.archive)
    dest = args.out or EVIDENCE
    dest.mkdir(parents=True, exist_ok=True)
    for name, recs in sorted(out_tables.items()):
        path = dest / f"{name}.tsv"
        payload = table(recs) if recs else b"empty\n"
        if args.out is None and path.exists():
            require(path.read_bytes() == payload, f"Summary table mismatch: {name}.tsv")
        else:
            path.write_bytes(payload)
    for d in out_tables["decisions"]:
        print(f"  [{d['pass']}] {d['criterion']}: {d['detail']}")


if __name__ == "__main__":
    main()
