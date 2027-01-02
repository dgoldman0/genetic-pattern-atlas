"""Out-of-sample external transfer for Tier 1 intact cores and Tier 2A nested subclades.

Complements `branch_transfer.py` (Tier 2B branched families). All matrices have one row
per marker and one column per individual, already oriented so state 1 matches the pattern
allele (-1 = missing). Every model parameter and single-marker selector is fitted strictly
on historical training/validation arrays and held fixed on external observations.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .branch_transfer import SingleMarker, log_score, paired_gain
from .linked_cores import conditional
from .recognition import TwoCopyModel, fit_two_copy_em, two_copy_hidden_probs, two_copy_posterior
from .short_ld import ERROR_RATE


@dataclass(frozen=True)
class CoreTransferFit:
    """Frozen historical K=1 core fit and per-marker single-SNP competitors."""

    model: TwoCopyModel
    singles: tuple[SingleMarker, ...]
    taus: tuple[float, ...]
    pi_full: float


@dataclass(frozen=True)
class NestedTransferFit:
    """Frozen historical Tier 2A core model, extension emission, and reverse rates."""

    core_model: TwoCopyModel
    phi_d: float
    tau_c: float
    rev_rates: tuple[float, ...]
    pi_core: float


def _calibrate_tau(post_tr: np.ndarray, seen_tr: np.ndarray, y_tr: np.ndarray) -> float:
    """Choose a training carrier threshold without inspecting external data."""
    valid = seen_tr & np.isfinite(post_tr) & (y_tr >= 0)
    if int(valid.sum()) < 5:
        return 0.50
    best_tau = 0.50
    best_score = -1.0
    p_v = post_tr[valid]
    y_v = y_tr[valid] == 1
    n_tot = float(len(y_v))
    base_rate = float(y_v.mean())
    for tau in (0.20, 0.35, 0.50, 0.65, 0.80):
        exp = p_v >= tau
        k = int(exp.sum())
        if k < 3 or k >= len(y_v):
            continue
        hits = float((exp & y_v).sum())
        # Excess hits over base expectation divided by sqrt(variance proxy)
        z = (hits - k * base_rate) / max(np.sqrt(k * base_rate * (1.0 - base_rate) * (1.0 - k / n_tot)), 1e-6)
        if z > best_score:
            best_score = z
            best_tau = tau
    return best_tau


def _fit_k1_core(o_tr: np.ndarray, p_ref: np.ndarray) -> TwoCopyModel:
    """Fit a frozen K=1 intact-core two-copy model matching lineage_families.evaluate_core.

    Holds the core template allele emission fixed at `1 - ERROR_RATE` (`update_theta=False`)
    so EM estimates clean carrier chromosome frequency `pi[1]` and non-carrier background
    `theta[0]` without absorbing background heterozygotes into a smeared template.
    """
    m = o_tr.shape[0]
    p0 = np.clip(np.asarray(p_ref, dtype=np.float64), 1e-4, 1.0 - 1e-4)
    theta_init = np.vstack([p0, np.full(m, 1.0 - ERROR_RATE, dtype=np.float64)])
    pi_init = np.array([0.95, 0.05], dtype=np.float64)
    mod, _, _ = fit_two_copy_em(
        o_tr.T, theta_init, pi_init, p0,
        error=ERROR_RATE, n_iter=25, update_theta=False, update_bg=True,
        alpha_bg=4.0, pi_prior=pi_init, alpha_pi=1.0,
    )
    return mod


def fit_core_transfer(
    o_tr: np.ndarray,
    o_val: np.ndarray,
    bg_val: np.ndarray,
    p_ref_full: np.ndarray,
    keep_idx: list[int],
    cols_shared: list[int],
) -> CoreTransferFit:
    """Fit frozen K=1 core on full historical markers, project to `keep_idx`, and pick single SNPs.

    `o_tr`, `o_val`: `(M_full, N_*)` oriented draws in `{-1, 0, 1}`.
    `bg_val`: `(M_shared, N_val)` oriented M0 background probabilities on the shared subset.
    """
    full_mod = _fit_k1_core(o_tr, p_ref_full)
    idx = np.asarray(keep_idx, dtype=np.int64)
    sub_mod = TwoCopyModel(theta=full_mod.theta[:, idx].copy(), pi=full_mod.pi.copy(), error=full_mod.error)
    tr_s = o_tr[idx]
    val_s = o_val[idx]
    m_s = len(keep_idx)

    singles: list[SingleMarker] = []
    taus: list[float] = []
    for j in range(m_s):
        vis = [k for k in range(m_s) if k != j]
        # Best single visible marker on historical validation log-score
        y_tr = tr_s[j]
        obs_v = val_s[j] >= 0
        best = None
        for i in vis:
            rates = []
            for st in (0, 1):
                sub = y_tr[(tr_s[i] == st) & (y_tr >= 0)]
                rates.append(float((sub.sum() + 0.5) / (sub.size + 1.0)))
            cand = SingleMarker(i, (rates[0], rates[1]))
            p_v = cand.predict(val_s, bg_val[j])
            sc = float(log_score(val_s[j, obs_v], p_v[obs_v]).sum()) if obs_v.any() else -1e12
            key = (-sc, cols_shared[i], cand)
            if best is None or key[:2] < best[:2]:
                best = key
        assert best is not None
        singles.append(best[2])

        vis_mod = TwoCopyModel(theta=sub_mod.theta[:, vis], pi=sub_mod.pi, error=sub_mod.error)
        post_tr, _ = two_copy_posterior(tr_s[vis].T, vis_mod)
        taus.append(_calibrate_tau(1.0 - post_tr[:, 0, 0], (tr_s[vis] == 1).any(axis=0), y_tr))

    return CoreTransferFit(
        model=sub_mod,
        singles=tuple(singles),
        taus=tuple(taus),
        pi_full=float(full_mod.pi[1]),
    )


def score_core_transfer(
    draws: np.ndarray,
    background: np.ndarray,
    fit: CoreTransferFit,
    strata: np.ndarray,
) -> dict:
    """Evaluate a frozen K=1 core on external draws (M_shared, N) across all leave-one-out cuts."""
    m, n = draws.shape
    vs_bg = np.zeros(n, dtype=np.float64)
    vs_single = np.zeros(n, dtype=np.float64)
    calls = 0
    missing = 0
    invisible = 0
    min_hits = 10**9
    max_cond_p = 0.0
    cut_gains_bg: list[float] = []
    seen_person = np.zeros(n, dtype=bool)
    pos_person = np.zeros(n, dtype=bool)

    for j in range(m):
        vis = [k for k in range(m) if k != j]
        y = draws[j]
        measured = y >= 0
        ok = measured & (draws[vis] >= 0).any(axis=0)
        missing += int((~measured).sum())
        invisible += int((measured & ~ok).sum())
        calls += int(ok.sum())
        seen_person |= ok
        pos_person |= ok & (y == 1)

        vis_mod = TwoCopyModel(theta=fit.model.theta[:, vis], pi=fit.model.pi, error=fit.model.error)
        post, _ = two_copy_posterior(draws[vis].T, vis_mod)
        mu_h = float(fit.model.mu()[1, j])
        denom_bg = max(0.05, 1.0 - fit.pi_full)
        bg0 = np.clip((background[j] - fit.pi_full * mu_h) / denom_bg, ERROR_RATE, 1.0 - ERROR_RATE)
        p_hat = two_copy_hidden_probs(post, bg0[:, None], fit.model.theta[1:, [j]], error=fit.model.error)[:, 0]

        ll_pat = log_score(y, p_hat)
        ll_bg = log_score(y, background[j])
        ll_s = log_score(y, fit.singles[j].predict(draws, background[j]))

        d_bg = np.where(ok, ll_pat - ll_bg, 0.0)
        d_s = np.where(ok, ll_pat - ll_s, 0.0)
        vs_bg += d_bg
        vs_single += d_s
        cut_gains_bg.append(float(d_bg.sum()))

        # Conditional enrichment of y==1 among carriers predicted strictly from `vis`
        carrier = (draws[vis] == 1).any(axis=0) & ((1.0 - post[:, 0, 0]) >= fit.taus[j]) & ok
        hits_j = int((carrier & (y == 1)).sum())
        min_hits = min(min_hits, hits_j)
        if int(ok.sum()) >= 20 and int(carrier.sum()) >= 3 and int((y[ok] == 1).sum()) >= 3:
            p_j, _ = conditional(carrier[ok], y[ok] == 1, strata[ok])
        else:
            p_j = 1.0
        max_cond_p = max(max_cond_p, p_j)

    g_bg = paired_gain(vs_bg, strata)
    g_single = paired_gain(vs_single, strata)
    n_strata = int(len(np.unique(strata[seen_person]))) if seen_person.any() else 0
    all_cuts_pos = all(g > 0.0 for g in cut_gains_bg)
    sufficient = (min_hits >= 5) and (int(pos_person.sum()) >= 10) and (n_strata >= 20)
    # Two-tier p-value: (1) core beats M0 & conditional enrichment; (2) full multi-marker lift over best single SNP
    p_vs_bg = max(g_bg["p"], max_cond_p) if (sufficient and all_cuts_pos) else 1.0
    p_full = max(p_vs_bg, g_single["p"]) if (sufficient and all_cuts_pos) else 1.0
    return {
        "calls": calls,
        "people": int(seen_person.sum()),
        "positives": int(pos_person.sum()),
        "missing": missing,
        "no_visible": invisible,
        "strata": n_strata,
        "min_cut_hits": 0 if min_hits == 10**9 else int(min_hits),
        "all_cuts_pos": all_cuts_pos,
        "max_cond_p": float(max_cond_p),
        "vs_background": g_bg,
        "vs_single": g_single,
        "sufficient": sufficient,
        "p_vs_bg": float(p_vs_bg),
        "p": float(p_full),
    }


def fit_nested_transfer(
    oc_tr: np.ndarray,
    od_tr: np.ndarray,
    bgc_tr: np.ndarray,
    p_ref_core_full: np.ndarray,
    keep_core_idx: list[int],
) -> NestedTransferFit:
    """Fit frozen historical Tier 2A core + asymmetric extension parameters on training half."""
    full_core = _fit_k1_core(oc_tr, p_ref_core_full)
    idx = np.asarray(keep_core_idx, dtype=np.int64)
    sub_core = TwoCopyModel(theta=full_core.theta[:, idx].copy(), pi=full_core.pi.copy(), error=full_core.error)
    tr_s = oc_tr[idx]

    # Estimate extension emission phi_d on training core carriers using the projected core
    post_tr, _ = two_copy_posterior(tr_s.T, sub_core)
    has_c_tr = (tr_s >= 0).any(axis=0)
    val_fwd = has_c_tr & (od_tr >= 0)
    if val_fwd.any():
        c_marg = 0.5 * (post_tr[val_fwd, 0, 1] + post_tr[val_fwd, 1, 0]) + post_tr[val_fwd, 1, 1]
        y_d = (od_tr[val_fwd] == 1).astype(np.float64)
        w = np.clip(c_marg, 0.0, 1.0)
        # Shrunk carrier rate for D
        phi_d = float(np.clip((float(w @ y_d) + 0.4) / (float(w.sum()) + 1.0), 0.05, 0.99))
    else:
        phi_d = 0.40

    tau_c = _calibrate_tau(1.0 - post_tr[:, 0, 0], (tr_s == 1).any(axis=0), od_tr)

    # Reverse conditional rates P(core_j = 1 | D = 1) fitted strictly on training half
    rev_rates: list[float] = []
    for j in range(len(keep_core_idx)):
        m1 = (od_tr == 1) & (tr_s[j] >= 0)
        if m1.any():
            r1 = (float((tr_s[j, m1] == 1).sum()) + float(bgc_tr[j, m1].mean())) / (float(m1.sum()) + 1.0)
        else:
            r1 = float(np.clip(p_ref_core_full[keep_core_idx[j]], 0.01, 0.99))
        rev_rates.append(float(np.clip(r1, ERROR_RATE, 1.0 - ERROR_RATE)))

    return NestedTransferFit(
        core_model=sub_core,
        phi_d=phi_d,
        tau_c=tau_c,
        rev_rates=tuple(rev_rates),
        pi_core=float(full_core.pi[1]),
    )


def score_nested_transfer(
    oc: np.ndarray,
    od: np.ndarray,
    bgc: np.ndarray,
    bgd: np.ndarray,
    fit: NestedTransferFit,
    strata: np.ndarray,
) -> dict:
    """Evaluate frozen Tier 2A nested/flank extension on external draws.

    Tests forward (C -> D), reverse (D -> C), chromosome-level containment q_hat(C | D),
    and reports core-carrier counts lacking D (identifying Tier 2A -> Tier 2B rival candidates).
    """
    m_c, n = oc.shape
    has_c = (oc >= 0).any(axis=0)
    val = has_c & (od >= 0)
    post, _ = two_copy_posterior(oc.T, fit.core_model)
    p_carrier = np.where(has_c, 1.0 - post[:, 0, 0], np.nan)

    # Forward prediction C -> D (subtract carrier mass from marginal M0 background, matching lineage_families)
    mu_hd = ERROR_RATE + (1.0 - 2.0 * ERROR_RATE) * fit.phi_d
    bgd0 = np.clip((bgd - fit.pi_core * mu_hd) / max(0.05, 1.0 - fit.pi_core), ERROR_RATE, 1.0 - ERROR_RATE)
    p_d = two_copy_hidden_probs(post, bgd0[:, None], np.array([[fit.phi_d]]), error=fit.core_model.error)[:, 0]
    delta_fwd = np.where(val, log_score(od, p_d) - log_score(od, bgd), 0.0)
    g_fwd = paired_gain(delta_fwd, strata)

    core_hit = (oc == 1).any(axis=0) & (p_carrier >= fit.tau_c) & val
    d_hit = (od == 1) & val
    hits = int((core_hit & d_hit).sum())
    core_without_d = int((core_hit & (od == 0)).sum())
    d_without_core = int((~core_hit & d_hit).sum())

    if int(val.sum()) >= 20 and int(core_hit.sum()) >= 3 and int(d_hit.sum()) >= 3:
        p_cond, _ = conditional(core_hit[val], d_hit[val], strata[val])
    else:
        p_cond = 1.0

    # Reverse prediction D -> C
    delta_rev = np.zeros(n, dtype=np.float64)
    q_list: list[float] = []
    for j in range(m_c):
        jt = val & (oc[j] >= 0)
        if not jt.any():
            continue
        p_rev = np.where(od == 1, fit.rev_rates[j], bgc[j])
        delta_rev += np.where(jt, log_score(oc[j], p_rev) - log_score(oc[j], bgc[j]), 0.0)
        d1_j = jt & (od == 1)
        if d1_j.any():
            r_d1 = float((oc[j, d1_j] == 1).mean())
            r_bg = float(bgc[j, d1_j].mean())
            q_list.append(float(np.clip((2.0 * r_d1 - r_bg) / (1.0 - 2.0 * ERROR_RATE), 0.0, 1.0)))
    g_rev = paired_gain(delta_rev, strata)
    chrom_cont = float(np.mean(q_list)) if q_list else 0.0

    n_strata = int(len(np.unique(strata[val]))) if val.any() else 0
    sufficient = (hits >= 5) and (n_strata >= 20)
    # Require both forward and reverse lift, conditional enrichment, and containment >= 0.50
    p_all = max(g_fwd["p"], g_rev["p"], p_cond) if (sufficient and chrom_cont >= 0.50) else 1.0
    unexplained_core_frac = core_without_d / max(hits + core_without_d, 1)
    return {
        "scored_people": int(val.sum()),
        "strata": n_strata,
        "hits": hits,
        "core_without_d": core_without_d,
        "d_without_core": d_without_core,
        "unexplained_core_frac": round(float(unexplained_core_frac), 6),
        "chrom_containment": round(float(chrom_cont), 6),
        "fwd_vs_bg": g_fwd,
        "rev_vs_bg": g_rev,
        "p_cond": float(p_cond),
        "sufficient": sufficient,
        "p": float(p_all),
        "rival_branch_candidate": bool(sufficient and p_all <= 1e-3 and core_without_d >= 50 and unexplained_core_frac >= 0.30),
    }
