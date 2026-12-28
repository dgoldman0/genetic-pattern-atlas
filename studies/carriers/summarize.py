"""Summarize compressed carrier-search archives into compact tracked TSV evidence tables."""
import argparse
from collections import defaultdict
import csv
import gzip
import io
from pathlib import Path

import numpy as np

from model import METHODS
from records import file_info, table

TRIALS = ("availability", "historical", "controls")
OUTPUTS = ("archives", "coverage", "metrics", "comparisons", "controls", "decisions")
BOOT_REPS = 4000
BOOT_SEED = 90503
MIN_TARGETS = 60
MIN_COMPONENTS = 12
MIN_OUTSIDE = 15


def read_tsv_gz(path):
    with gzip.open(path, "rb") as f:
        text = f.read().decode("utf-8")
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def read_archive(archive_dir):
    return {name: read_tsv_gz(archive_dir / f"{name}.tsv.gz") for name in TRIALS}


def _loco_thresholds(rows):
    """Leave-one-component-out 95th percentile of max_decoy per row (same track, regime, method)."""
    comps = [r["component"] for r in rows]
    dmax = np.array([float(r["max_decoy"]) for r in rows], dtype=np.float64)
    taus = np.empty(len(rows), dtype=np.float64)
    by_comp = defaultdict(list)
    for idx, c in enumerate(comps):
        by_comp[c].append(idx)
    if len(by_comp) <= 1:
        taus[:] = float(np.quantile(dmax, 0.95))
        return taus
    all_idx = np.arange(len(rows))
    for c, idxs in by_comp.items():
        mask = np.ones(len(rows), dtype=bool)
        mask[idxs] = False
        taus[idxs] = float(np.quantile(dmax[all_idx[mask]], 0.95))
    return taus


def _annotate_loco(rows):
    """Attach leave-one-component-out tau_5% to each row within (track/regime, method)."""
    groups = defaultdict(list)
    for i, r in enumerate(rows):
        groups[(r.get("track", "controls"), r["regime"], r["method"])].append(i)
    taus = np.zeros(len(rows), dtype=np.float64)
    for _, idxs in groups.items():
        sub = [rows[i] for i in idxs]
        sub_t = _loco_thresholds(sub)
        for i, tv in zip(idxs, sub_t):
            taus[i] = tv
    return taus


def _scope_filter(row, scope):
    if scope == "all":
        return True
    if scope == "outside":
        return row["cohort"] != "carpathian_migration"
    if scope == "unlinked":
        return int(row["prior_edges"]) == 0
    if scope == "unlinked_outside":
        return int(row["prior_edges"]) == 0 and row["cohort"] != "carpathian_migration"
    if scope == "linked":
        return int(row["prior_edges"]) > 0
    if scope == "clique_core":
        return float(row["contrib_density"]) >= 0.5
    if scope == "star_only":
        return float(row["contrib_density"]) < 0.5
    return row["cohort"] == scope


def _scopes_for(track, rows):
    cohorts = sorted({r["cohort"] for r in rows})
    if track == "parent_withheld":
        return ["all", "outside", "unlinked", "unlinked_outside", "linked", "clique_core", "star_only", *cohorts]
    return ["all", "outside", *cohorts]


def _bootstrap_delta(comps, diffs, rng):
    """Component-clustered 95% percentile CI preserving target weighting."""
    by_c = defaultdict(list)
    for c, d in zip(comps, diffs):
        by_c[c].append(d)
    c_keys = sorted(by_c)
    if len(c_keys) < 2:
        val = float(np.mean(diffs))
        return val, val, val
    c_sums = np.array([sum(by_c[k]) for k in c_keys], dtype=np.float64)
    c_cnts = np.array([len(by_c[k]) for k in c_keys], dtype=np.float64)
    draws = rng.integers(0, len(c_keys), size=(BOOT_REPS, len(c_keys)))
    boot = c_sums[draws].sum(axis=1) / c_cnts[draws].sum(axis=1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return float(np.mean(diffs)), float(lo), float(hi)


def build_tables(archive_dir):
    data = read_archive(archive_dir)
    avail = data["availability"]
    hist = data["historical"]
    ctrl = data["controls"]

    arch_rows = [file_info(archive_dir / f"{name}.tsv.gz") for name in TRIALS]

    # 1. Coverage summary
    cov_rows = []
    av_by_tr = defaultdict(list)
    for r in avail:
        av_by_tr[(r["track"], r["regime"])].append(r)
    for (track, regime), rows in sorted(av_by_tr.items()):
        for scope in _scopes_for(track, rows):
            sub = [r for r in rows if _scope_filter(r, scope)]
            if not sub:
                continue
            sup = [r for r in sub if int(r["supported"]) == 1]
            cov_rows.append(dict(
                track=track,
                regime=regime,
                scope=scope,
                targets=len(sub),
                components=len({r["component"] for r in sub}),
                supported=len(sup),
                abstained=len(sub) - len(sup),
                elig_markers_med=f"{float(np.median([int(r['n_elig']) for r in sup])):.1f}" if sup else ".",
                rare_markers_med=f"{float(np.median([int(r['n_rare']) for r in sup])):.1f}" if sup else ".",
                target_obs_med=f"{float(np.median([int(r['target_obs']) for r in sup])):.1f}" if sup else ".",
                contrib_obs_med=f"{float(np.median([float(r['contrib_obs_med']) for r in sup])):.1f}" if sup else ".",
                search_n_med=f"{float(np.median([int(r['search_n']) for r in sup])):.1f}" if sup else ".",
                same_site_cases=sum(1 for r in sup if int(r["same_site_n"]) > 0),
            ))

    # 2. Historical metrics (with leave-one-component-out tau_5%)
    hist_taus = _annotate_loco(hist)
    h_by_tr = defaultdict(list)
    for i, r in enumerate(hist):
        h_by_tr[(r["track"], r["regime"])].append((i, r))

    metric_rows = []
    for (track, regime), indexed in sorted(h_by_tr.items()):
        all_rows_tr = [r for _, r in indexed]
        for scope in _scopes_for(track, all_rows_tr):
            for method in METHODS:
                sub = [(i, r) for i, r in indexed if r["method"] == method and _scope_filter(r, scope)]
                if not sub:
                    continue
                n = len(sub)
                comps = len({r["component"] for _, r in sub})
                ranks = np.array([int(r["rank"]) for _, r in sub], dtype=np.float64)
                s_n = np.array([int(r["search_n"]) for _, r in sub], dtype=np.float64)
                sc = np.array([float(r["score"]) for _, r in sub], dtype=np.float64)
                dmax = np.array([float(r["max_decoy"]) for _, r in sub], dtype=np.float64)
                half_s = np.array([float(r["half_score"]) for _, r in sub], dtype=np.float64)
                p78_s = np.array([float(r["p78_score"]) for _, r in sub], dtype=np.float64)
                taus = np.array([hist_taus[i] for i, _ in sub], dtype=np.float64)

                same_idx = [k for k, (_, r) in enumerate(sub) if r["max_same_site"] != "."]
                same_hits = sum(1 for k in same_idx if float(sub[k][1]["max_same_site"]) > taus[k])

                top1_k = int((ranks == 1).sum())
                top5_k = int((ranks <= 5).sum())
                rec5_k = int((sc > taus).sum())
                nc_k = int((dmax > taus).sum())
                half_k = int((half_s > taus).sum())
                p78_k = int((p78_s > taus).sum())
                pct = float(np.mean(1.0 - (ranks - 1.0) / np.maximum(1.0, s_n)))

                metric_rows.append(dict(
                    track=track,
                    regime=regime,
                    scope=scope,
                    method=method,
                    targets=n,
                    components=comps,
                    top1_k=top1_k,
                    top1=f"{top1_k / n:.6f}",
                    top5_k=top5_k,
                    top5=f"{top5_k / n:.6f}",
                    mrr=f"{float((1.0 / ranks).mean()):.6f}",
                    mean_pct=f"{pct:.6f}",
                    rec5_k=rec5_k,
                    rec5=f"{rec5_k / n:.6f}",
                    no_carrier_k=nc_k,
                    no_carrier_fp=f"{nc_k / n:.6f}",
                    same_site_n=len(same_idx),
                    same_site_k=same_hits,
                    same_site_fp=f"{same_hits / len(same_idx):.6f}" if same_idx else ".",
                    half_k=half_k,
                    half_fp=f"{half_k / n:.6f}",
                    p78_k=p78_k,
                    p78_fp=f"{p78_k / n:.6f}",
                ))

    # 3. Paired comparisons with component-clustered 95% CIs
    rng = np.random.default_rng(BOOT_SEED)
    comp_rows = []
    comp_lookup = {}
    for (track, regime), indexed in sorted(h_by_tr.items()):
        by_case_m = {}
        for i, r in indexed:
            by_case_m[(int(r["case"]), r["method"])] = (i, r)
        cases = sorted({int(r["case"]) for _, r in indexed})
        sample_rows = [by_case_m[(c, "pattern_hmm")][1] for c in cases]
        comp_scopes = ["all", "outside"] if track == "clique_carriers" else ["all", "outside", "unlinked", "unlinked_outside", "linked", "clique_core", "star_only"]
        for scope in comp_scopes:
            sc_cases = [c for c in cases if _scope_filter(by_case_m[(c, "pattern_hmm")][1], scope)]
            if not sc_cases:
                continue
            comps = [by_case_m[(c, "pattern_hmm")][1]["component"] for c in sc_cases]
            n_comp = len(set(comps))
            for cand_m in ("pattern_hmm", "pattern_sum"):
                for base_m in ("max_pair", "mean_pair", "weighted_pair"):
                    r_a = np.array([int(by_case_m[(c, cand_m)][1]["rank"]) for c in sc_cases], dtype=np.float64)
                    r_b = np.array([int(by_case_m[(c, base_m)][1]["rank"]) for c in sc_cases], dtype=np.float64)
                    mrr_diff = (1.0 / r_a) - (1.0 / r_b)
                    top1_diff = (r_a == 1).astype(np.float64) - (r_b == 1).astype(np.float64)

                    rec_a = np.array([float(by_case_m[(c, cand_m)][1]["score"]) > hist_taus[by_case_m[(c, cand_m)][0]] for c in sc_cases], dtype=np.float64)
                    rec_b = np.array([float(by_case_m[(c, base_m)][1]["score"]) > hist_taus[by_case_m[(c, base_m)][0]] for c in sc_cases], dtype=np.float64)
                    rec_diff = rec_a - rec_b

                    h_a = np.array([float(by_case_m[(c, cand_m)][1]["half_score"]) > hist_taus[by_case_m[(c, cand_m)][0]] for c in sc_cases], dtype=np.float64)
                    h_b = np.array([float(by_case_m[(c, base_m)][1]["half_score"]) > hist_taus[by_case_m[(c, base_m)][0]] for c in sc_cases], dtype=np.float64)
                    # Positive half_red means cand_m had FEWER half-match false nominations than base_m
                    half_red = h_b - h_a

                    m_est, m_lo, m_hi = _bootstrap_delta(comps, mrr_diff, rng)
                    t_est, t_lo, t_hi = _bootstrap_delta(comps, top1_diff, rng)
                    r_est, r_lo, r_hi = _bootstrap_delta(comps, rec_diff, rng)
                    h_est, h_lo, h_hi = _bootstrap_delta(comps, half_red, rng)

                    row = dict(
                        track=track,
                        regime=regime,
                        scope=scope,
                        candidate=cand_m,
                        baseline=base_m,
                        targets=len(sc_cases),
                        components=n_comp,
                        rank_better=int((r_a < r_b).sum()),
                        rank_worse=int((r_a > r_b).sum()),
                        rank_tied=int((r_a == r_b).sum()),
                        mrr_delta=f"{m_est:.6f}",
                        mrr_low=f"{m_lo:.6f}",
                        mrr_high=f"{m_hi:.6f}",
                        top1_delta=f"{t_est:.6f}",
                        top1_low=f"{t_lo:.6f}",
                        top1_high=f"{t_hi:.6f}",
                        rec5_delta=f"{r_est:.6f}",
                        rec5_low=f"{r_lo:.6f}",
                        rec5_high=f"{r_hi:.6f}",
                        half_fp_reduction=f"{h_est:.6f}",
                        half_red_low=f"{h_lo:.6f}",
                        half_red_high=f"{h_hi:.6f}",
                    )
                    comp_rows.append(row)
                    comp_lookup[(track, regime, scope, cand_m, base_m)] = row

    # 4. Known-inheritance synthetic controls
    ctrl_taus = _annotate_loco(ctrl)
    c_by_r = defaultdict(list)
    for i, r in enumerate(ctrl):
        c_by_r[r["regime"]].append((i, r))
    ctrl_rows = []
    ctrl_lookup = {}
    for regime, indexed in sorted(c_by_r.items()):
        for method in METHODS:
            sub = [(i, r) for i, r in indexed if r["method"] == method]
            n = len(sub)
            ranks = np.array([int(r["rank"]) for _, r in sub], dtype=np.float64)
            sc = np.array([float(r["score"]) for _, r in sub], dtype=np.float64)
            dmax = np.array([float(r["max_decoy"]) for _, r in sub], dtype=np.float64)
            opp_s = np.array([float(r["opp_score"]) for _, r in sub], dtype=np.float64)
            half_s = np.array([float(r["half_score"]) for _, r in sub], dtype=np.float64)
            p78_s = np.array([float(r["p78_score"]) for _, r in sub], dtype=np.float64)
            taus = np.array([ctrl_taus[i] for i, _ in sub], dtype=np.float64)

            row = dict(
                regime=regime,
                method=method,
                targets=n,
                top1_k=int((ranks == 1).sum()),
                top1=f"{(ranks == 1).mean():.6f}",
                top5_k=int((ranks <= 5).sum()),
                top5=f"{(ranks <= 5).mean():.6f}",
                mrr=f"{(1.0 / ranks).mean():.6f}",
                rec5_k=int((sc > taus).sum()),
                rec5=f"{(sc > taus).mean():.6f}",
                no_carrier_k=int((dmax > taus).sum()),
                no_carrier_fp=f"{(dmax > taus).mean():.6f}",
                opp_k=int((opp_s > taus).sum()),
                opp_fp=f"{(opp_s > taus).mean():.6f}",
                half_k=int((half_s > taus).sum()),
                half_fp=f"{(half_s > taus).mean():.6f}",
                p78_k=int((p78_s > taus).sum()),
                p78_fp=f"{(p78_s > taus).mean():.6f}",
            )
            ctrl_rows.append(row)
            ctrl_lookup[(regime, method)] = row

    # 5. Pre-registered decision table
    met_lookup = {(r["track"], r["regime"], r["scope"], r["method"]): r for r in metric_rows}
    dec_rows = []
    for (track, regime) in sorted(h_by_tr):
        m_all = met_lookup[(track, regime, "all", "pattern_hmm")]
        m_out = met_lookup.get((track, regime, "outside", "pattern_hmm"))
        n_all = int(m_all["targets"])
        c_all = int(m_all["components"])
        n_out = int(m_out["targets"]) if m_out else 0
        adequate = (n_all >= MIN_TARGETS and c_all >= MIN_COMPONENTS and n_out >= MIN_OUTSIDE)

        same_fp = float(m_all["same_site_fp"]) if m_all["same_site_fp"] != "." else 0.0

        # Gate 1: pattern_hmm vs max_pair
        g1_all = comp_lookup[(track, regime, "all", "pattern_hmm", "max_pair")]
        g1_out = comp_lookup.get((track, regime, "outside", "pattern_hmm", "max_pair"))
        if not adequate:
            g1_stat = "unresolved"
        else:
            mrr_ok = float(g1_all["mrr_low"]) > 0.0 and float(g1_out["mrr_delta"]) > 0.0
            rec_ok = float(g1_all["rec5_low"]) > 0.0 and float(g1_out["rec5_delta"]) > 0.0
            g1_stat = "pass" if ((mrr_ok or rec_ok) and same_fp <= 0.08) else "fail"
        dec_rows.append(dict(
            track=track,
            regime=regime,
            gate="gate1_vs_max_pair",
            status=g1_stat,
            targets=n_all,
            components=c_all,
            outside_targets=n_out,
            mrr_delta=g1_all["mrr_delta"],
            mrr_low=g1_all["mrr_low"],
            rec5_delta=g1_all["rec5_delta"],
            rec5_low=g1_all["rec5_low"],
            half_fp_reduction=g1_all["half_fp_reduction"],
            half_red_low=g1_all["half_red_low"],
            outside_mrr_delta=g1_out["mrr_delta"] if g1_out else ".",
            same_site_fp=m_all["same_site_fp"],
        ))

        # Gate 2: pattern_hmm vs BOTH mean_pair and weighted_pair
        g2_mean = comp_lookup[(track, regime, "all", "pattern_hmm", "mean_pair")]
        g2_wgt = comp_lookup[(track, regime, "all", "pattern_hmm", "weighted_pair")]
        g2_mean_out = comp_lookup.get((track, regime, "outside", "pattern_hmm", "mean_pair"))
        g2_wgt_out = comp_lookup.get((track, regime, "outside", "pattern_hmm", "weighted_pair"))
        if not adequate:
            g2_stat = "unresolved"
        else:
            def beats_discovery(all_r, out_r):
                return (
                    (float(all_r["mrr_low"]) > 0.0 and float(out_r["mrr_delta"]) > 0.0)
                    or (float(all_r["rec5_low"]) > 0.0 and float(out_r["rec5_delta"]) > 0.0)
                )

            def beats_partial(all_r, out_r):
                return (
                    float(all_r["half_red_low"]) > 0.0
                    and float(out_r["half_fp_reduction"]) > 0.0
                    and float(all_r["mrr_delta"]) >= -0.01
                    and float(all_r["rec5_delta"]) >= -0.01
                )

            disc_ok = beats_discovery(g2_mean, g2_mean_out) and beats_discovery(g2_wgt, g2_wgt_out)
            part_ok = beats_partial(g2_mean, g2_mean_out) and beats_partial(g2_wgt, g2_wgt_out)
            g2_stat = "pass" if (disc_ok or part_ok) else "fail"

        # Record the tighter (worse) of mean_pair / weighted_pair margins in the decision row
        tight = g2_wgt if float(g2_wgt["mrr_delta"]) <= float(g2_mean["mrr_delta"]) else g2_mean
        tight_out = g2_wgt_out if tight is g2_wgt else g2_mean_out
        dec_rows.append(dict(
            track=track,
            regime=regime,
            gate="gate2_vs_pooling",
            status=g2_stat,
            targets=n_all,
            components=c_all,
            outside_targets=n_out,
            mrr_delta=tight["mrr_delta"],
            mrr_low=tight["mrr_low"],
            rec5_delta=tight["rec5_delta"],
            rec5_low=tight["rec5_low"],
            half_fp_reduction=tight["half_fp_reduction"],
            half_red_low=tight["half_red_low"],
            outside_mrr_delta=tight_out["mrr_delta"] if tight_out else ".",
            same_site_fp=m_all["same_site_fp"],
        ))

    # Synthetic control check row
    ctrl_ok = True
    for regime in sorted(c_by_r):
        ph = ctrl_lookup[(regime, "pattern_hmm")]
        mp = ctrl_lookup[(regime, "max_pair")]
        if float(ph["mrr"]) <= float(mp["mrr"]):
            ctrl_ok = False
        if not (0.02 <= float(ph["no_carrier_fp"]) <= 0.08):
            ctrl_ok = False
        if regime == "mixed_copy" and float(ph["opp_fp"]) > 0.05:
            ctrl_ok = False
    dec_rows.append(dict(
        track="controls",
        regime="all_regimes",
        gate="synthetic_controls",
        status="pass" if ctrl_ok else "fail",
        targets=len({int(r["case"]) for r in ctrl}),
        components=len({r["component"] for r in ctrl}),
        outside_targets=len({int(r["case"]) for r in ctrl if r["cohort"] != "carpathian_migration"}),
        mrr_delta=f"{float(ctrl_lookup[('mixed_copy', 'pattern_hmm')]['mrr']) - float(ctrl_lookup[('mixed_copy', 'max_pair')]['mrr']):.6f}",
        mrr_low=".",
        rec5_delta=f"{float(ctrl_lookup[('mixed_copy', 'pattern_hmm')]['rec5']) - float(ctrl_lookup[('mixed_copy', 'max_pair')]['rec5']):.6f}",
        rec5_low=".",
        half_fp_reduction=f"{float(ctrl_lookup[('observed', 'mean_pair')]['half_fp']) - float(ctrl_lookup[('observed', 'pattern_hmm')]['half_fp']):.6f}",
        half_red_low=".",
        outside_mrr_delta=".",
        same_site_fp=ctrl_lookup[("mixed_copy", "pattern_hmm")]["opp_fp"],
    ))

    return dict(
        archives=arch_rows,
        coverage=cov_rows,
        metrics=metric_rows,
        comparisons=comp_rows,
        controls=ctrl_rows,
        decisions=dec_rows,
    )


def write(archive_dir, out_dir):
    tables = build_tables(archive_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    for name in OUTPUTS:
        (out_dir / f"{name}.tsv").write_bytes(table(tables[name]))
    return tables


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    tables = write(args.archive, args.out)
    print(f"Wrote {len(tables)} carrier-search summary tables to {args.out}.")


if __name__ == "__main__":
    main()
