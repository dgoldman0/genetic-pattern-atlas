"""Calibrate competing local configurations with date- and mask-matched simulations."""
from __future__ import annotations

from collections import Counter
import numpy as np

from .short_ld import ERROR_RATE
from .sampling import deterministic_seed


def simulate(rng, model, years, groups, missing, mode, *, span_cm, positions, change=None):
    """Generate independent chromosomes, draw one allele at each observed position."""
    n, m = len(years), len(positions)
    family = rng.random((2, n)) < .30
    if mode == "change":
        t, a, b = change
        types = np.broadcast_to(np.where(years < t, a, b), (2, n))
    else:
        rate = .5 if mode != "turnover" else rng.uniform(.05, .95, int(groups.max())+1)[groups]
        types = 1+(rng.random((2, n)) < rate).astype(int)
    copy = rng.integers(2, size=(n, m))
    who = np.arange(n)[:, None]
    signal = family[copy, who]
    if mode == "breakup":
        # One effective breakpoint with map-based survival of the intact span.
        elapsed = np.maximum(0., years+8000.)/28.
        broken = rng.random((2, n)) < -np.expm1(-elapsed * span_cm / 100.)
        cuts = rng.uniform(min(positions), max(positions), size=(2, n))
        right = rng.integers(2, size=(2, n)).astype(bool)
        replaced = (np.asarray(positions)[None, :] > cuts[copy, who]) == right[copy, who]
        signal &= ~(broken[copy, who] & replaced)
    base = rng.random((n, m)) < model.bg
    template = model.states[types[copy, who], np.arange(m)]
    draws = np.where(signal, template, base).astype(np.int8)
    draws ^= (rng.random(draws.shape) < ERROR_RATE).astype(np.int8)
    draws = draws.T.copy()
    draws[missing] = -1
    return draws


def calibrate(seed, scan, model, years, groups, positions, span, missing, eligible):
    def trial(rng, mode, change=None):
        draws = simulate(rng, model, years, groups, missing, mode, span_cm=span,
                         positions=positions, change=change)
        score, _ = model.scores(draws, eligible)
        return scan.evaluate(score)[:2]

    def generator(label):
        return np.random.default_rng(deterministic_seed(f"{seed}|{label}"))

    rng = generator("calibration")
    maxima = sorted(trial(rng, ("stable", "turnover")[i % 2])[0] for i in range(99))
    cutoff = maxima[-5]
    negative = {}
    for mode in ("stable", "turnover", "breakup"):
        rng = generator(mode)
        stats = [trial(rng, mode)[0] for _ in range(60)]
        negative[mode] = dict(n=len(stats), above=sum(v > cutoff for v in stats), maximum=max(stats))

    changes = [("formation", 0, 1), ("successive", 4, 1 if model.states[4, model.core] else 2),
               ("fragmentation", 2, 0), ("reassembly", 1, 3), ("exchange", 1, 2)]
    recovery = {}
    for scale in (2000, 1000, 500, 250):
        possible = [int(j) for j in scan.valid if scan.headers[j]["width"] == scale]
        if not possible:
            continue
        rng = generator(f"planted|{scale}")
        cases = []
        for i in range(24):
            kind, a, b = changes[i % len(changes)]
            boundary = scan.headers[int(rng.choice(possible))]["year"]
            value, top = trial(rng, "change", (boundary, a, b))
            expected = next(e for e, edge in enumerate(scan.edges) if edge[a] == -1 and edge[b] == 1)
            case = dict(kind=kind, boundary=boundary, truth=scan.edge_names[expected], statistic=value)
            if top is None or value <= cutoff:
                case["result"] = "abstain"
            else:
                j, k = top
                err = scan.headers[j]["year"]-boundary
                case.update(chosen=scan.edge_names[k], error=err, width=scan.headers[j]["width"])
                if k == expected:
                    case["result"] = "correct" if abs(err) <= scale else "mistimed"
                else:
                    case["result"] = "reversed" if k == (expected ^ 1) else "other"
            cases.append(case)
        tally = Counter(c["result"] for c in cases)
        recovery[str(scale)] = dict(n=len(cases), outcomes=dict(tally), cases=cases,
                                    powered=tally["correct"] >= 20 and tally["other"]+tally["reversed"] <= 1)
    return dict(cutoff=cutoff, calibration=maxima, negative=negative, recovery=recovery)
