"""Bind the preselected families to public assays and build disjoint reference pools."""
from collections import defaultdict
import json
from pathlib import Path

import numpy as np

from records import ROOT, checked, digest, require, rows

PLAN = "f69f29fe843409327edd8d5f979dc51cee4314feebdfcffc8cb5bb0c7bb38240"
INPUTS = "97fd2c72723b86fe412eac25756b8f02d9afcb2d01c4559568b561bdbae81c7d"


def bind(plan, roster):
    index = {(r["genetic_id"], r["master_id"]): i for i, r in enumerate(roster)}
    require(len(index) == len({r["master_id"] for r in roster}) == len(roster), "Duplicate assay")
    excluded = set(plan["excluded"])
    matched = []
    for r in plan["cases"]:
        order = [index[tuple(uid)] for uid in r["ids"]]
        require(len(set(order)) == 4, "Duplicated family member")
        require(all(roster[i]["master_id"] in excluded and roster[i]["role"] == "PRIMARY"
                    for i in order), "Reference overlap or assay mismatch")
        if all(roster[i]["owning_panel"] == r["cohort"] for i in order):
            matched.append(dict(r, order=order))

    donors = {i for r in matched for i in r["order"][1:]}
    cases = [r for r in matched if r["order"][0] not in donors]
    children = {r["order"][0] for r in cases}
    require(len(children) == len(cases) and not children & donors, "Child reuse")
    pools = defaultdict(list)
    for i, r in enumerate(roster):
        if r["role"] == "PRIMARY" and r["master_id"] not in excluded:
            pools[r["owning_panel"]].append(i)
    for field in ("family", "group"):
        labels = sorted({r[field] for r in cases})
        for r in cases:
            r[field] = labels.index(r[field])
    census = dict(preliminary=len(plan["cases"]), wrong_cohort=len(plan["cases"])-len(matched),
                  reused=len(matched)-len(cases), children=len(cases),
                  parents=len({r["order"][1] for r in cases}),
                  families=len({r["family"] for r in cases}), groups=len({r["group"] for r in cases}),
                  excluded=len(excluded))
    return cases, pools, census


def coordinates(path):
    """Use the packed column order and the GRCh37 genetic map in Morgans."""
    maps = defaultdict(list)
    with path.open() as stream:
        for j, line in enumerate(stream):
            _, chrom, g, pos, a, b = line.split()
            c, bp = int(chrom), int(pos)
            if not 1 <= c <= 22 or (c == 6 and 25_000_000 <= bp <= 35_000_000):
                continue
            if c == 8 and 7_000_000 <= bp <= 13_000_000:
                continue
            if "".join(sorted((a, b))) in ("AC", "AT", "CG", "GT"):
                maps[c].append((float(g)*100, j))
    return {k: np.asarray(v).T for k, v in maps.items()}, j+1


def load(plan_path, folder):
    plan = json.loads(checked(plan_path.read_bytes(), PLAN, "nominations"))
    source = ROOT.parent / "calibration" / "inputs.tsv"
    pins = rows(checked(source.read_bytes(), INPUTS, source.name))
    required = {Path(r["file"]).name: r for r in pins if r["file"].startswith("target_32panel_dated/")}
    require(set(required) == {"markers.snp", "panel.tsv", "panel.npz"}, "Public bundle")
    for name, r in required.items():
        path = folder / name
        require(path.stat().st_size == int(r["bytes"]) and digest(path) == r["sha256"], name)
    roster = rows((folder / "panel.tsv").read_bytes())
    cases, pools, census = bind(plan, roster)
    require(tuple(census.values()) == (131, 1, 47, 83, 61, 36, 18, 659), "Roster changed")
    coords, total = coordinates(folder / "markers.snp")
    with np.load(folder / "panel.npz") as z:
        require([r["genetic_id"] for r in roster] == z["genetic_id"].tolist(), "Assay order")
        require(str(z["snp_sha256"]) == required["markers.snp"]["sha256"], "Marker order")
        packed = z["packed_mat"]
    require(packed.shape == (11503, (total+3)//4), "Panel dimensions")
    return cases, (pools, coords, packed), census


def unpack(packed, people, cols):
    return (packed[np.asarray(people)[:, None], cols//4] >> (6 - 2*(cols % 4)) & 3).astype("i1")


def region(case, pools, coords, packed):
    """Restrict on reference support alone before looking at the family observations."""
    mid = float(case["midpoint"])
    cm, idx = coords[case["chrom"]]
    block = np.searchsorted(mid + np.arange(-12, 13), cm, side="right") - 1
    take = (block >= 0) & (block < 24)
    block, cols = block[take], idx[take].astype(int)
    ref = pools[case["cohort"]]
    require(len(ref) >= 10, "Insufficient background panel")
    surrounding = unpack(packed, ref, cols)
    count = (surrounding != 3).sum(axis=0)
    f = (.5 + np.where(surrounding == 3, 0, surrounding).sum(axis=0)/2)/(count+1)
    good = (count >= 10) & (f >= .05) & (f <= .95)
    calls = unpack(packed, case["order"], cols)
    central = (block >= 8) & (block < 16)
    child, parent, a, b = calls != 3
    gap = child & ~parent & central
    covered = gap & (a | b)
    info = dict(reference=len(ref), gaps=int(gap.sum()), uncovered=int((gap & ~a & ~b).sum()),
                covered=int(covered.sum()), low_count=int((covered & (count < 10)).sum()),
                rare=int((covered & (count >= 10) & ~good).sum()),
                unique_a=int((gap & a & ~b).sum()), unique_b=int((gap & b & ~a).sum()))
    return info, block[good], f[good], calls[:, good]
