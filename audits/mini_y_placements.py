"""Recount Study 90's 2% donor-only masks, adding its three-position subset."""
from collections import defaultdict
import argparse
import csv
from hashlib import sha256
import json
from math import log, fsum
from pathlib import Path

import numpy as np

PINS = {
    "donors": "c9e0688703220df929138242e9a364402f7ab141cf8e754b28a1ca8f9b4a9fd3",
    "events": "4649db21217a0713e2a22d15372d9d1da68da84aadd650a7b84f499c9874516f",
    "placements": "b181d3631a861c960fbf37acac384493ef76aa2b8c72c0b0c24e2cee38e9442c",
    "chromosomes": "1ebf00033efaed39a218495c8b5135614f50d79ca29d426d3287c6c4929dddfe",
}


def read(folder, name):
    path = folder/(name+".tsv")
    if sha256(path.read_bytes()).hexdigest() != PINS[name]:
        raise ValueError(name)
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def credit(value):
    return .5 if abs(value) <= 1e-10 else float(value > 0)


def score(folder):
    roster = read(folder, "donors")
    index = {r["row"]: i for i, r in enumerate(roster)}
    fixed = {(r["panel"], r["row"]): r for r in read(folder, "placements") if r["fraction"] == "0.02"}
    axes = {}
    for r in read(folder, "chromosomes"):
        c = int(r["chrom"])
        u = np.random.default_rng([9001, c]).random((len(roster), 128))
        if sha256(u.astype("<f8").tobytes()).hexdigest() != r["starts_sha256"]:
            raise ValueError("Different fragment positions")
        axes[c] = (float(r["start_cm"]), float(r["end_cm"]), u)
    events = sorted(read(folder, "events"), key=lambda r: r["state"])
    result = {}
    for name in ("regional", "three_positions", "all_clusters"):
        cases = defaultdict(dict)
        for r in events:
            if name == "regional" and r["regional"] != "1":
                continue
            if name == "three_positions" and int(r["positions"]) < 3:
                continue
            v = 0. if r["score"] == "NA" else float(r["score"])
            if not log(1.1) <= abs(v) < log(3):
                continue
            c, i = int(r["chrom"]), index[r["row"]]
            lo, hi, u = axes[c]
            start = u[i]
            a, b = [(float(r[k])-lo)/(hi-lo) for k in ("lo", "hi")]
            for j in np.flatnonzero(((a >= start) & (b <= start+.04)) | (b <= start-.96)):
                d = cases[i, j]
                if abs(v) > abs(d.get(c, 0)):
                    d[c] = v*int(roster[i]["side"])
        rows = defaultdict(list)
        for (i, _), d in cases.items():
            if len(d) >= 3:
                values = [d[c] for c in sorted(d)]
                rows[i].append([credit(fsum(values)), credit(max(values, key=abs))])
        sites = defaultdict(list)
        for i, r in enumerate(roster):
            if name != "three_positions":
                original = fixed[name, r["row"]]
                if (int(original["weak_three_plus"]) != len(rows.get(i, [])) or
                        (i in rows and list(np.sum(rows[i], axis=0)) !=
                         [float(original[k]) for k in ("pooled3", "best3")])):
                    raise ValueError("Placement check failed")
            if i in rows:
                sites[r["pair"], r["side"], r["site"]].append(np.mean(rows[i], axis=0))
        grouped = defaultdict(list)
        for (p, side, _), v in sites.items():
            grouped[p, side].append(np.mean(v, axis=0))
        pairs = sorted(p for p, side in grouped if side == "1" and (p, "-1") in grouped)
        counts = dict(placements=sum(map(len, rows.values())), donors=len(rows), contrasts=len(pairs),
                      included=sum(roster[i]["pair"] in pairs for i in rows), trials=len(roster)*128)
        if pairs:
            groups = [np.array(grouped[p, s]) for p in pairs for s in ("1", "-1")]
            pooled, best = np.mean([v.mean(0) for v in groups], axis=0)
            rng = np.random.default_rng([90, 3])
            boot = np.mean([v[rng.integers(len(v), size=(9999, len(v)))].mean(1) for v in groups], axis=0)
            counts.update(pooled=float(pooled), strongest=float(best), gain=float(pooled-best),
                          site_interval=np.quantile(boot[:, 0]-boot[:, 1], [.025, .975]).tolist(),
                          sites=[len(v) for v in groups])
        result[name] = counts
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prior", type=Path)
    args = parser.parse_args()
    print(json.dumps(score(args.prior), sort_keys=True, indent=2))
