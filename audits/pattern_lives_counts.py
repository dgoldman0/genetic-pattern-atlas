"""Descriptive counts at both members of every pair in the fixed biographies."""
import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import time

import numpy as np

from pattern_atlas import canonical_json
from pattern_atlas.research.evolution import build_evolution_state
from pattern_atlas.research.inputs import load_catalog
from pattern_atlas.research.patterns import index_patterns

OBSERVATIONS = "4182debe40299f60bfd9fefb5e2873b8996613272ca6847e7bc8e4c9920d02e6"


def count(observed, flags, minor, sites):
    if not (np.all(minor <= flags) and np.all(flags <= observed)):
        raise ValueError("Unexpected support without observations")
    out = []
    for i,j in combinations(range(flags.shape[1]),2):
        common = flags[:,i] & flags[:,j]
        out.append([int((observed[:,i] & observed[:,j]).sum()), int(common.sum()),
                    int((minor[:,i] & minor[:,j]).sum()), len(set(sites[common].tolist()))])
    return out


def run(args):
    start = time.monotonic()
    raw = args.observations.read_bytes()
    if sha256(raw).hexdigest()!=OBSERVATIONS:
        raise ValueError("Wrong observation record")
    lives = json.loads(raw)
    data = load_catalog(args.store,args.panel_dir,args.release_dir)
    st = build_evolution_state(data,index_patterns(data.store),workers=args.workers)
    col = {p.pattern_id:p.idx for p in st.patterns}
    sites = np.array([m.site_id for m in data.cohort.members])
    rows = data.cohort.fit_only
    observed, hit = st.o_mat[rows], st.direct_mat[rows]
    minor = np.zeros_like(hit)
    for name,meta in lives["members"].items():
        if meta["tier"] == "rare_pair":
            minor[:,col[name]] = (st.two_copy_specs[name]["draws"][rows]==1).sum(1)>=2
    out = {}
    for e in lives["lives"]:
        order = [col[k] for k in e["members"]]
        scope = np.ones(len(rows),bool) if e["scope"]=="Global" else st.region_id[rows]==0
        periods = []
        for t,p in enumerate(e["periods"]):
            use = scope & (st.horizon_id[rows]==t)
            ix = np.ix_(use,order)
            a,b,c = observed[ix],hit[ix],minor[ix]
            if (a.sum(0).tolist()!=p["member_measured"] or b.sum(0).tolist()!=p["member_hits"] or
                len(a)!=p["families"] or (a.sum(1)>=2).sum()!=p["measured"] or
                (b.sum(1)>=2).sum()!=p["hits"] or (b.sum(1)>=4).sum()!=p["four"] or
                (c.sum(1)>=2).sum()!=p["observed_minor"]):
                raise ValueError("Original totals failed to reproduce")
            periods.append(count(a,b,c,sites[rows[use]]))
        out[e["id"]] = periods
    design = Path(__file__).with_name("PATTERN_LIVES_COUNTS.md")
    payload = dict(observations=OBSERVATIONS, design=sha256(design.read_bytes()).hexdigest(), pairs=out)
    with args.output.open("xb") as f, gzip.GzipFile(filename="",fileobj=f,mode="wb",mtime=0) as gz:
        gz.write((canonical_json(payload)+"\n").encode())
    print(f"Verified all marginals and counted every pair in {time.monotonic()-start:.1f} seconds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("store","panel-dir","release-dir","observations","output"):
        parser.add_argument("--"+option,type=Path,required=True)
    parser.add_argument("--workers",type=int,default=1)
    run(parser.parse_args())
