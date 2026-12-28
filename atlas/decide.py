"""Compute pre-registered pilot decision and summary tables from the verified ledger."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from records_io import EVIDENCE, load_ledger, require, table


def _float_col(rows: list[dict[str, str]], key: str) -> np.ndarray:
    vals = [float(r[key]) for r in rows if key in r and r[key] not in ("", ".", "nan")]
    return np.array(vals, dtype=np.float64)


def summarize(archive_dir: Path) -> dict[str, list[dict[str, Any]]]:
    tables, _ = load_ledger(archive_dir / "ledger")
    census = tables["support_census"][0]

    # Endpoint 1A: IBD core carrier recovery & allele prediction
    carriers = [r for r in tables["ibd_eval_carriers"] if int(r.get("core_index", -1)) >= 0]
    alleles = [r for r in tables["ibd_eval_alleles"] if int(r.get("core_index", -1)) >= 0]
    n_cores_eval = len(carriers)
    auc_pc = _float_col(carriers, "auc_pc")
    auc_mp = _float_col(carriers, "auc_max_pair")
    auc_sum = _float_col(carriers, "auc_pattern_sum")
    auc_hmm = _float_col(carriers, "auc_pattern_hmm")
    auc_pc_net = _float_col(carriers, "auc_pc_net")
    auc_mp_net = _float_col(carriers, "auc_max_pair_net")
    auc_hmm_net = _float_col(carriers, "auc_pattern_hmm_net")

    mean_auc_pc = float(auc_pc.mean()) if len(auc_pc) else 0.0
    mean_auc_mp = float(auc_mp.mean()) if len(auc_mp) else 0.0
    mean_auc_sum = float(auc_sum.mean()) if len(auc_sum) else 0.0
    mean_auc_hmm = float(auc_hmm.mean()) if len(auc_hmm) else 0.0
    auc_gain_pc = mean_auc_hmm - mean_auc_pc
    auc_gain_mp = mean_auc_hmm - mean_auc_mp
    hmm_beats_pc = int(sum(float(r["auc_pattern_hmm"]) > float(r["auc_pc"]) for r in carriers))
    hmm_beats_mp = int(sum(float(r["auc_pattern_hmm"]) > float(r["auc_max_pair"]) for r in carriers))

    g_ref = _float_col(alleles, "gain_vs_ref")
    g_pc = _float_col(alleles, "gain_vs_pc")
    g_mp = _float_col(alleles, "gain_vs_max_pair")
    mean_al_ref = float(g_ref.mean()) if len(g_ref) else 0.0
    mean_al_pc = float(g_pc.mean()) if len(g_pc) else 0.0
    mean_al_mp = float(g_mp.mean()) if len(g_mp) else 0.0
    al_beats_pc = int((g_pc > 0).sum())
    al_beats_mp = int((g_mp > 0).sum())

    pass_1a = int(n_cores_eval >= 15 and auc_gain_pc >= 0.05 and mean_al_ref > 0.0 and mean_al_pc > 0.0)

    # Endpoint 1B: Flanking branch continuation
    flanks = [r for r in tables["ibd_eval_flanks"] if r.get("branch_vid", "NONE") != "NONE"]
    flank_g_pc = _float_col(flanks, "gain_vs_pc")
    flank_beats_pc = int((flank_g_pc > 0).sum())

    # Endpoint 1C: Cross-chromosome IBD co-occurrence
    ibd_cross = [r for r in tables["ibd_eval_cross"] if r.get("src_vid", "NONE") != "NONE"]
    ibd_cross_pass = int(sum(int(r["pass_1c"]) for r in ibd_cross))
    ibd_cross_pos_pc = int(sum(float(r["gain_vs_pc"]) > 0.0 for r in ibd_cross))
    ibd_cross_pos_ibd = int(sum(float(r["gain_vs_pc_ibd"]) > 0.0 for r in ibd_cross))
    ibd_best_p = min((float(r["p_max_pc_perm"]) for r in ibd_cross), default=1.0)
    pass_1c = int(ibd_cross_pass >= 1)

    # Endpoint 2A: Short-LD local LD coherence
    ld_rows = [r for r in tables["sld_eval_ld"] if int(r.get("chrom", -1)) >= 0]
    ld_g_ref = _float_col(ld_rows, "gain_vs_ref")
    ld_g_pc = _float_col(ld_rows, "gain_vs_pc")
    ld_win_frac_pc = float((ld_g_pc > 0).mean()) if len(ld_g_pc) else 0.0
    mean_ld_ref = float(ld_g_ref.mean()) if len(ld_g_ref) else 0.0
    mean_ld_pc = float(ld_g_pc.mean()) if len(ld_g_pc) else 0.0
    pass_2a = int(mean_ld_ref > 0.0 and mean_ld_pc > 0.0 and ld_win_frac_pc > 0.80)

    # Endpoint 2B: 1.5 cM multi-block support
    n_15_cand = int(census["sld_1_5cm_candidates"])
    n_15_sup = int(census["sld_1_5cm_supported"])
    pass_2b = int(n_15_sup > 0)

    # Endpoint 2C: Short-LD unrestricted cross-chromosome tracks
    sld_cross = [r for r in tables["sld_eval_cross"] if r.get("track", "NONE") != "NONE"]
    track_summary = []
    pass_2c_count = 0
    for tname in ("raw", "pc_adj", "branch"):
        sub = [r for r in sld_cross if r["track"] == tname]
        pos_raw = int(sum(float(r["gain_raw_vs_pooled"]) > 0.0 for r in sub))
        pos_pc = int(sum(float(r["gain_pat_vs_pc"]) > 0.0 for r in sub))
        pos_snp = int(sum(r["gain_pat_vs_snp"] != "." and float(r["gain_pat_vs_snp"]) > 0.0 for r in sub))
        p_pass = int(sum(int(r["pass_2c"]) for r in sub))
        if tname in ("pc_adj", "branch"):
            pass_2c_count += p_pass
        best_p = min((float(r["p_max_pc_perm"]) for r in sub), default=1.0)
        mean_raw_gain = float(_float_col(sub, "gain_raw_vs_pooled").mean()) if sub else 0.0
        mean_pc_explained = float(_float_col(sub, "gain_pc_vs_pooled").mean()) if sub else 0.0
        mean_pat_over_pc = float(_float_col(sub, "gain_pat_vs_pc").mean()) if sub else 0.0
        track_summary.append({
            "track": tname,
            "tested": len(sub),
            "beat_pooled_raw": pos_raw,
            "beat_pc": pos_pc,
            "beat_pc_and_snp": pos_snp,
            "pass_2c": p_pass,
            "min_p_max": round(best_p, 6),
            "mean_gain_raw_vs_pooled": round(mean_raw_gain, 6),
            "mean_gain_pc_vs_pooled": round(mean_pc_explained, 6),
            "mean_gain_pat_vs_pc": round(mean_pat_over_pc, 6),
        })
    pass_2c = int(pass_2c_count >= 1)

    decisions = [
        {
            "criterion": "store_integrity",
            "pass": 1,
            "detail": f"blocks={census['store_blocks']},vertices={census['store_vertices']},incidences={census['store_incidences']},edges={census['store_edges']}",
        },
        {
            "criterion": "1A_ibd_core_recovery",
            "pass": pass_1a,
            "detail": f"cores={n_cores_eval},auc_hmm={mean_auc_hmm:.4f},auc_pc={mean_auc_pc:.4f},auc_mp={mean_auc_mp:.4f},al_gain_pc={mean_al_pc:.6f},al_gain_mp={mean_al_mp:.6f}",
        },
        {
            "criterion": "1C_ibd_cross_chrom",
            "pass": pass_1c,
            "detail": f"tested={len(ibd_cross)},beat_pc={ibd_cross_pos_pc},beat_pc_ibd={ibd_cross_pos_ibd},pass={ibd_cross_pass},min_p={ibd_best_p:.4f}",
        },
        {
            "criterion": "2A_short_ld_coherence",
            "pass": pass_2a,
            "detail": f"windows={len(ld_rows)},beat_pc_frac={ld_win_frac_pc:.4f},mean_gain_ref={mean_ld_ref:.6f},mean_gain_pc={mean_ld_pc:.6f}",
        },
        {
            "criterion": "2B_short_ld_1_5cm_support",
            "pass": pass_2b,
            "detail": f"supported={n_15_sup}/{n_15_cand}",
        },
        {
            "criterion": "2C_short_ld_beyond_pca_cross_chrom",
            "pass": pass_2c,
            "detail": f"pass_pc_adj_or_branch={pass_2c_count}",
        },
    ]

    ibd_summary = [{
        "cores_fit": int(census["ibd_cores"]),
        "two_copy_splits": int(census["ibd_two_copy_splits"]),
        "flank_branches_fit": int(census["ibd_branches"]),
        "cores_eval": n_cores_eval,
        "mean_auc_pc": round(mean_auc_pc, 6),
        "mean_auc_max_pair": round(mean_auc_mp, 6),
        "mean_auc_pattern_sum": round(mean_auc_sum, 6),
        "mean_auc_pattern_hmm": round(mean_auc_hmm, 6),
        "mean_auc_pc_net": round(float(auc_pc_net.mean()), 6) if len(auc_pc_net) else ".",
        "mean_auc_max_pair_net": round(float(auc_mp_net.mean()), 6) if len(auc_mp_net) else ".",
        "mean_auc_pattern_hmm_net": round(float(auc_hmm_net.mean()), 6) if len(auc_hmm_net) else ".",
        "cores_hmm_beats_pc": hmm_beats_pc,
        "cores_hmm_beats_max_pair": hmm_beats_mp,
        "alleles_eval_cores": len(alleles),
        "mean_allele_gain_ref": round(mean_al_ref, 6),
        "mean_allele_gain_pc": round(mean_al_pc, 6),
        "mean_allele_gain_max_pair": round(mean_al_mp, 6),
        "alleles_beat_pc": al_beats_pc,
        "alleles_beat_max_pair": al_beats_mp,
        "flanks_eval": len(flanks),
        "flanks_beat_pc": flank_beats_pc,
        "flanks_mean_gain_pc": round(float(flank_g_pc.mean()), 6) if len(flank_g_pc) else 0.0,
        "cross_tested": len(ibd_cross),
        "cross_beat_pc": ibd_cross_pos_pc,
        "cross_beat_pc_ibd": ibd_cross_pos_ibd,
        "cross_pass_1c": ibd_cross_pass,
        "cross_min_p_max": round(ibd_best_p, 6),
    }]

    sld_summary = [{
        "windows_populated": int(census["sld_windows"]),
        "local_vertices": int(census["sld_local_vertices"]),
        "ld_eval_windows": len(ld_rows),
        "ld_mean_gain_ref": round(mean_ld_ref, 6),
        "ld_mean_gain_pc": round(mean_ld_pc, 6),
        "ld_beat_pc_windows": int((ld_g_pc > 0).sum()),
        "ld_beat_pc_frac": round(ld_win_frac_pc, 6),
        "branches_1_5cm_candidates": n_15_cand,
        "branches_1_5cm_supported": n_15_sup,
    }]

    return {
        "decisions": decisions,
        "pca_summary": tables["pca_summary"],
        "support_census": tables["support_census"],
        "ibd_summary": ibd_summary,
        "sld_summary": sld_summary,
        "sld_tracks": track_summary,
        "perm_summary": tables["perm_summary"],
        "ibd_cross_top": sorted(ibd_cross, key=lambda r: (-float(r["gain_vs_pc"]), r["src_vid"]))[:25],
        "sld_cross_top": sorted(sld_cross, key=lambda r: (r["track"], -float(r["gain_pat_vs_pc"]), r["src_vid"])),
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
