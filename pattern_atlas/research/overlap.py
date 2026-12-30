"""Fixed controls, calibration and decision for the within-period overlap experiment."""
from __future__ import annotations

import math
import random
from statistics import mean

CONTROLS = ("replacement", "quartet", "quartet_pair", "pairs", "disjoint", "whole", "diffuse", "succession")
DIRECTIONS = ("branching", "fusion")
ALTERNATIVES = tuple(f"{k}_{s}" for k in DIRECTIONS for s in ("uneven", "equal"))
EVALUATION = (*CONTROLS, "graded", *DIRECTIONS, *ALTERNATIVES)
SEPARATION = (*EVALUATION, "intermediate")
COUNTS = {"calibration": 128, "evaluation": 256, "separation": 256}
CALIBRATION_SHA256 = "902f4e364968a61863c2b4847fd1815cf0fbad8240202d304a783a40d7121f16"


def levels(case, stage="evaluation"):
    if stage == "separation":
        return ("dated",)
    return ("carriers", "complete", "sparse", "dated", "biased") if case in DIRECTIONS else ("dated",)


def cutoff(maxima):
    """One common threshold. Zero denotes no positively supported nomination."""
    if set(maxima) != set(CONTROLS) or any(len(x) != COUNTS["calibration"] for x in maxima.values()):
        raise ValueError("Incomplete control calibration")
    second = {k: sorted(v)[-2] for k, v in maxima.items()}
    return max(2., *second.values()), second


def interval(k, n):
    z = 1.959963984540054
    p = k/n
    half = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n))
    return [round((p+z*z/(2*n)+d)/(1+z*z/n), 6) for d in (-half, half)]


def decision(pairs, errors):
    """Take two paired differences per independent world and resample worlds."""
    n = len(pairs)
    if n != COUNTS["evaluation"] or set(errors) != {*CONTROLS, *DIRECTIONS, "graded"}:
        raise ValueError("Incomplete evaluation")
    delta = [(a+b)/2 for a, b in pairs]
    rng = random.Random(238765)
    boot = sorted(sum(rng.choices(delta, k=n))/n for _ in range(9999))
    lo, hi = boot[249], boot[-250]
    failed = sorted(k for k, v in errors.items() if v > .05*n)
    gain = mean(delta)
    result = "insufficient_gain"
    if gain >= .10 and lo > 0:
        result = "passes" if not failed else "restricted" if failed == ["graded"] else "unsafe"
    return dict(n=n, gain=gain, interval=[lo, hi], wrong_histories=errors,
                wrong_intervals={k: interval(v, n) for k, v in errors.items()},
                failed=failed, decision=result)


def separation_decision(differences, errors, recoveries):
    n = len(differences)
    if (n != COUNTS["separation"] or set(errors) != {*CONTROLS, *DIRECTIONS, "graded"}
            or set(recoveries) != set(DIRECTIONS)):
        raise ValueError("Incomplete separation evaluation")
    rng = random.Random(238766)
    boot = sorted(sum(rng.choices(differences, k=n))/n for _ in range(9999))
    failed = sorted(k for k, v in errors.items() if v > .05*n)
    missed = sorted(k for k, v in recoveries.items() if v < .20*n)
    gain = mean(differences)
    passed = gain >= .10 and boot[249] > 0 and not failed and not missed
    return dict(n=n, reduction=gain, interval=[boot[249], boot[-250]], wrong_histories=errors,
                wrong_intervals={k: interval(v, n) for k,v in errors.items()},
                failed=failed, below_recovery=missed, decision="passes" if passed else "withhold")
