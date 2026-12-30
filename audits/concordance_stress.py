"""Paired synthetic histories using the design in CONCORDANCE_STRESS_DESIGN.md."""
from __future__ import annotations

import argparse
from hashlib import sha256
from pathlib import Path
import time

import numpy as np

from pattern_atlas.models.quartets import measure, permute_features, preferred_gain, sign_reference, site_means
from pattern_atlas.models.sampling import deterministic_seed
from pattern_atlas.research import simulation
from pattern_atlas.research.simulation import (
    CASES, CORE, DAUGHTERS, MODES, emissions, latent, mapped_history, scaled, seeded,
)

LEVELS = ("carriers", "complete", "sparse", "dated", "biased", "same")
DESIGN = Path(__file__).with_name("CONCORDANCE_STRESS_DESIGN.md")
DESIGN_HASH = sha256(DESIGN.read_bytes()).hexdigest()


def winner(x):
    v = measure(x[None], min_rows=80, min_effective=8, gap=.02)
    if v.complete[0] < 80:
        return -3
    return int(v.winner[0]) if v.variable[0] else -2


def gains(x, pick, sites):
    prod = preferred_gain(x[None], np.array([pick]))[0]
    ok = np.isfinite(prod)
    return site_means(np.where(ok, prod, 0.), ok.astype(int), sites)


def shuffle_indices(strata, seed):
    # Reuse the same exchanges across methods, including missing measurements.
    indices = np.broadcast_to(np.arange(len(strata)), (16*4, len(strata)))
    return permute_features(indices, strata, seed=seed).reshape(16, 4, len(strata))


def quartet(early, late, sites, orders, seed):
    """Target supplied separately from the blind search. Shuffle and nominate anew."""
    d, e = winner(early), winner(late)
    fixed = gains(late, 0, sites)
    result = dict(early=d, late=e, sites=len(fixed), fixed=round(float(fixed.mean()), 8) if len(fixed) else None,
                  chosen=None, shuffled=None, p=None, transfer=False)
    if d >= 0 and e >= -1:
        effects = fixed if d == 0 else gains(late, d, sites)
        result["chosen"] = round(float(effects.mean()), 8)
        if len(effects) >= 30:
            result["p"] = sign_reference(effects, seed=seed, draws=9999)
    def shuffled(x, order):
        values = x[np.arange(4)[None, :, None], order]
        return values, measure(values, min_rows=80, min_effective=8, gap=.02)

    _, a = shuffled(early, orders[0])
    ctrl, b = shuffled(late, orders[1])
    kept = (a.winner >= 0) & (b.complete >= 80) & b.variable
    result["controls"] = int(kept.sum())
    if kept.any():
        products = preferred_gain(ctrl[kept], a.winner[kept])
        control = site_means(np.nansum(products, axis=0), np.isfinite(products).sum(axis=0), sites)
        result["shuffled"] = round(float(control.mean()), 8)
    if result["shuffled"] is not None and result["p"] is not None:
        result["transfer"] = (result["p"] <= .01 and result["chosen"] > max(0., result["shuffled"]))
    return result


def validate_graph(catalog, names, groups, events):
    simulation.validate_graph(catalog, names, groups, events, DESIGN.name, DESIGN_HASH)


def trial_features(cohort, bank, seed, period, keep, panel, perm, designs_by_mode, catalog):
    from pattern_atlas.models.association_graph import reconstruct

    ids = np.arange(12)
    target = perm[:4]
    names = [w["name"] for w in bank]
    chroms = np.array([w["chrom"] for w in bank])
    fit = cohort.train
    early, late = np.flatnonzero(keep & (period < 3)), np.flatnonzero(keep & (period >= 3))
    discovery = early[fit[early]]
    later = late[~fit[late]]
    sites = cohort.site[later]
    strata = [period[rows]*100 + cohort.strata[rows] for rows in (discovery, later)]
    seeds = [deterministic_seed(f"paired-stress|{seed}|{k}") for k in range(3)]
    orders = [shuffle_indices(s, k) for s, k in zip(strata, seeds[1:], strict=True)]
    epochs = [np.flatnonzero(keep & (period == t)) for t in range(5)]
    parity = []
    for rows in (early[~fit[early]], later):
        x = panel[0][np.ix_(rows, target)]
        valid = np.isfinite(x).all(axis=1)
        parity.append(round(float(np.prod(1-2*x[valid], axis=1).mean()), 7) if valid.any() else None)
    results = {}
    for mode in MODES:
        design = designs_by_mode[mode]
        def transform(rows, features):
            return scaled(panel, fit, chroms, design, mode, rows, features)

        x = transform(discovery, target)
        y = transform(late, target)[:, ~fit[late]]
        q = quartet(x, y, sites, orders, seeds[0])
        blocks = []
        for rows in epochs:
            z = transform(rows, ids).T.astype(float)
            blocks.append((z[fit[rows]], z[~fit[rows]]))
        groups, events = reconstruct(blocks)
        validate_graph(catalog, names, groups, events)
        results[mode] = dict(q=q, groups=groups, events=events)
    return dict(parity=parity, sizes=[[int(fit[r].sum()), int((~fit[r]).sum())] for r in epochs],
                results=results)


def simulate(item):
    """Pair every method, observation regime and historical intervention by seed."""
    stage, replicate = item
    seed = f"{stage}|{replicate}"
    bank_id = 0 if stage == "calibration" else 1 + replicate % 4
    cohort, banks, catalog = STATE
    bank, mask, projections = banks[bank_id]
    perm, h, stable, replacement, biased, u, calls, panels = simulation.paired_draws(cohort, bank, mask, seed)
    inverse = np.argsort(perm)
    n = len(h)
    output = []
    for case in CASES:
        classes = stable if case in ("population", "stable") else replacement
        latent_order = latent(case, h, classes, u)
        status = latent_order[:, inverse].astype(np.int8)
        cov, obs = simulation.observe(cohort, classes, projections, status, calls, panels)
        levels = {}
        for level in LEVELS:
            period = h if level in ("carriers", "complete", "sparse") else cohort.horizon
            keep = biased.copy() if level == "biased" else np.ones(n, bool)
            if case == "refuge":
                keep &= (h != 2) & (period != 2)
            panel = obs.get(level, obs["sparse"])
            levels[level] = trial_features(cohort, bank, seed, period, keep, panel, perm, cov, catalog)
        groups, events = mapped_history(case, perm)
        output.append(dict(case=case, replicate=replicate, bank=bank_id, assignment=perm.tolist(),
                           truth=dict(groups=groups, events=events), levels=levels,
                           changed_horizon=int((h != cohort.horizon).sum()),
                           changed_period=int(((h < 3) != (cohort.horizon < 3)).sum()),
                           source=[round(float(classes[h == t].mean() / 2), 5) for t in range(5)]))
    return output


def run(args):
    global STATE
    t0 = time.monotonic()
    args.out_dir.mkdir(parents=True, exist_ok=False)
    STATE, info = simulation.prepare(args, DESIGN_HASH)
    n = 16 if args.stage == "calibration" else 128
    simulation.write_trials(args, info, t0, n, simulate, CASES, levels=LEVELS, modes=MODES)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("store", "panel-dir", "release-dir", "out-dir"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--stage", choices=("calibration", "evaluation"), required=True)
    run(parser.parse_args())
