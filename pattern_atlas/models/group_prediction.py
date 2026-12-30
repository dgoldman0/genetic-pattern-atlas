"""Compare constant and period-specific slopes on disjoint families.

Each block contains aligned predictors, targets and a training indicator.
Targets stay separate. Each comparison uses identical rows for all forecasts.
"""
from __future__ import annotations

import numpy as np


def member_mean(values):
    """Mean across all required members. Keep any missing predictor unobserved."""
    values = np.asarray(values, dtype=float)
    if values.ndim != 2 or not values.shape[1]:
        raise ValueError("Expected a nonempty set of group members")
    return values.mean(axis=1)


def prediction_gains(losses):
    """Percentage reductions in total squared error, undefined at zero reference error."""
    baseline, constant, varying = losses
    return {
        "constant": 100 * (1 - constant/baseline) if baseline > 0 else None,
        "varying": 100 * (1 - varying/baseline) if baseline > 0 else None,
        "over_constant": 100 * (1 - varying/constant) if constant > 0 else None,
    }


def compare_slopes(blocks, *, minimum, min_variance):
    """Fit by discovery covariance, with a separate intercept per period and target."""
    if minimum < 2 or min_variance < 0 or not blocks:
        raise ValueError("Invalid prediction design")
    width = blocks[0][1].shape[1]
    cells, retained = [], []
    totals = np.zeros((width, 2))
    periods = np.zeros(width, dtype=int)
    for t, (x, y, train) in enumerate(blocks):
        if (x.shape != (len(y),) or y.shape != (len(x), width) or not width
                or train.shape != x.shape or train.dtype != np.bool_):
            raise ValueError("Predictor, target or role mismatch")
        for j in range(width):
            usable = np.isfinite(x) & np.isfinite(y[:, j])
            fit, test = usable & train, usable & ~train
            n, m = int(fit.sum()), int(test.sum())
            cell = dict(period=t, target=j, discovery=n, replication=m)
            cells.append(cell)
            if min(n, m) < minimum:
                cell["status"] = "insufficient"
                continue
            xf = x[fit].astype(float)
            yf = y[fit, j].astype(float)
            a, b = xf.mean(), yf.mean()
            xf -= a
            yf -= b
            xx, xy = xf @ xf, xf @ yf
            if min(xx, yf @ yf) <= n * min_variance:
                cell["status"] = "constant"
                continue
            totals[j] += xx, xy
            periods[j] += 1
            cell.update(status="tested", slope=float(xy / xx))
            retained.append((cell, x[test] - a, y[test, j] - b))

    for cell, x, y in retained:
        j = cell["target"]
        xx, xy = totals[j]
        cell["pooled_slope"] = float(xy / xx)
        cell["multiple_periods"] = bool(periods[j] > 1)
        cell["losses"] = [float(residual @ residual) for residual in
                          (y, y - x * cell["pooled_slope"], y - x * cell["slope"])]
    return cells


def summarize_cells(cells):
    valid = [c for c in cells if c["status"] == "tested"]
    joint = any(c["multiple_periods"] for c in valid)
    losses = [sum(c["losses"][i] for c in valid) for i in range(3)]
    gains = prediction_gains(losses)
    if not joint:
        gains["over_constant"] = None
    return dict(tested=len(valid), attempted=len(cells), predictions=sum(c["replication"] for c in valid),
                losses=losses, gains=gains)
