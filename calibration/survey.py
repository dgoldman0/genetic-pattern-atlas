"""Matched known-sharing searches, reusing the original atlas inference unchanged."""
import argparse
import csv
import gzip
import io
import itertools
import multiprocessing as mp
from pathlib import Path

import numpy as np

from panels import FIT, TEST, POPS, ROOT, PILOT, check, digest, write, read_rows
import model
import search

PROFILES = ("empirical", "fixed25", "fixed55", "edge")
PCT = (10, 20, 30, 65)
K = (3, 5, 10)
CORE = ("seed", "pooled", "joint", "rewired")
CHROM = tuple(range(1,23))
PILOT_FILES = ("prepare.py", "model.py", "search.py", "metrics.py")


def inputs(panel):
    expected = {line.split()[1]:line.split()[0] for line in
                (PILOT / "checksums.sha256").read_text().splitlines()}
    for name in PILOT_FILES:
        check(digest(PILOT / name) == expected[name], name)
    check(digest(ROOT/"inputs.tsv") == "97fd2c72723b86fe412eac25756b8f02d9afcb2d01c4559568b561bdbae81c7d",
          "public manifests")
    runtime, = read_rows(panel/"runtime.tsv")
    check(runtime["code"] == digest(ROOT/"panels.py"), "panel code")
    return {r["file"]:r["sha256"] for r in read_rows(panel/"arrays.tsv")}


def load(panel, expected, file):
    path = panel / file
    check(digest(path) == expected[file], file)
    with np.load(path) as z:
        return {k:z[k] for k in z.files}


def table(path, stream):
    """Write in deterministic gzip order regardless of scheduling."""
    with path.open("xb") as raw, gzip.GzipFile(fileobj=raw,mode="wb",filename="",
                                             mtime=0,compresslevel=6) as zipped:
        with io.TextIOWrapper(zipped, encoding="ascii",newline="") as f:
            for i, row in enumerate(stream):
                if i == 0:
                    w = csv.DictWriter(f, list(row), delimiter="\t", lineterminator="\n")
                    w.writeheader()
                w.writerow(row)


def observations(rng, data, masks, mask_pool, k, rep, test, tool):
    """Make all paired views from one draw of the hidden histories."""
    bp, block, tv, q, hap, sites = data
    scenario = search.SCENARIOS[rep]
    n, m = 2*(k-2), len(bp)
    ids = rng.choice(hap.shape[1],2+2*n+20,replace=False)
    h = hap[:,ids].transpose(1,0,2)
    switch = rng.integers(2,size=len(h)).astype(bool)
    h[switch] = h[switch,:,::-1]
    a, b = h[0].T
    if scenario != "broken":
        h[1,:,0] = a
    lo, hi = rng.integers(4), rng.integers(4,8)
    visible = (block != lo) & (block != hi)
    neighbors = h[2:2+n].copy()
    neighbors[:k-2,:,0] = a
    for j in range(k-2,n):
        role = rng.integers(4)
        if role == 0:
            neighbors[j,:,0] = b
        if role in (1,2):
            part = (block < 4) if role == 1 else (block >= 4)
            neighbors[j,part,0] = a[part]
    rng.shuffle(neighbors)
    cand = h[-20:].copy()
    cand[0,:,0] = b
    left = rng.integers(2)
    half = block < 4 if left else block >= 4
    cand[1,half,0] = a[half]
    labels = np.full(20,"background",dtype="U10")
    labels[:2] = ["opposite", "partial"]
    if scenario != "absent":
        cand[2,:,0] = a
        labels[2] = "true" if scenario=="full" else "one_anchor"
    order = rng.permutation(20)
    selected = rng.choice(mask_pool,n+20,replace=False)
    keep = ((masks[selected[:,None],sites//8] >> (7-sites%8).astype(np.uint8)) & 1).astype(bool)
    avail = rng.random(keep.shape)
    source = np.concatenate((neighbors,h[2+n:2+2*n],cand))
    draw = rng.random(source.shape[:2]) < .5
    noise = rng.random(draw.shape)
    dmask, derr = rng.random((2,m)), rng.random((2,m,2))
    for profile in PROFILES if test else PROFILES[:3]:
        if profile == "edge":
            # The missing terminal block may itself be withheld.
            extend = block != (7 if left else 0)
            source[-19,extend,0] = a[extend]
        error = .01 if profile == "fixed55" else .02
        use = keep if profile in ("edge","empirical") else avail < (.55 if error==.01 else .25)
        single = np.where(draw,source[:,:,0],source[:,:,1]) ^ (noise < error)
        seen = np.where(np.vstack((use[:n],use)),single,-1).astype(np.int8)
        targets = seen[-20:][order]
        targets[:,~visible] = -1
        dip = (h[:2] ^ (derr < error)).sum(axis=2,dtype=np.int16)
        for pct in PCT:
            args = dict(tool=tool,dip=np.where(dmask < pct/100,dip,-1),sparse=seen[:n],
                        shuffled=seen[n:2*n],target=targets,q=q,error=error,bp=bp,tv=tv,
                        block=block,visible=visible)
            yield profile, pct, lo, hi, search.Search(args,a,labels[order],scenario)


def outcome(s):
    obs = s.args
    if not obs["bp"].size:
        row = {}
        for m in model.SEARCH:
            row[m+"_score"], row[m+"_label"] = ".", "abstain"
        for key in ("loss", "gap"):
            row[key+"_sites"] = 0
            for m in CORE:
                row[m+"_"+key] = "."
        return row
    pred, ranks = model.compare(**obs)
    row = {}
    for m in model.SEARCH:
        i = search.top(ranks[m])
        row[m+"_score"] = format(ranks[m][i],".12g") if i >= 0 else "."
        row[m+"_label"] = s.labels[i] if i >= 0 else "abstain"
    held = ~obs["visible"]
    for key, use in (("loss",held),("gap",held & (obs["dip"]<0).all(axis=0))):
        n = int(use.sum())
        row[key+"_sites"] = n
        for m in CORE:
            val = "."
            if n and s.scenario == "full":
                d = pred[m][use]-s.truth[use]
                val = format(d @ d / n, ".12g")
            row[m+"_"+key] = val
    return row


def starts(panel, chrom):
    return [int(r["start"]) for r in read_rows(panel/"windows.tsv")
            if int(r["chrom"]) == chrom and r["pop"] == FIT[0]]


def gen(panel, test, c, tool, expected):
    meta = load(panel,expected,f"mask{c}.npz")
    pool = np.flatnonzero(~meta["fit"] if test else meta["fit"])
    for pop in TEST if test else FIT:
        p = load(panel,expected,f"{pop}{c}.npz")
        bp, cm, ac = p["bp"],p["cm"],p["ac"]
        for start in starts(panel,c):
            ix = slice(*np.searchsorted(cm,[start,start+8]))
            data = (bp[ix],(cm[ix]-start).astype(int),p["tv"][ix],(ac[ix]+.5)/81,
                    p["hap"][ix],p["idx"][ix])
            for k, rep in itertools.product(K,range(4)):
                rng = np.random.default_rng([66021,c,start,POPS.index(pop),k,rep])
                views = observations(rng,data,meta["mask"],pool,k,rep,test,tool)
                for profile,pct,lo,hi,s in views:
                    yield dict(chrom=c,start=start,pop=pop,k=k,rep=rep,profile=profile,pct=pct,
                               left=lo,right=hi,scenario=s.scenario,**outcome(s))


def chromosome(task):
    panel, tools, out, c, test, expected = task
    path = out / f"chr{c}.tsv.gz"
    table(path,gen(panel,test,c,model.scanner(tools),expected))
    return dict(chrom=c,file=path.name,bytes=path.stat().st_size,sha256=digest(path))


def manifest(folder):
    listing = list(read_rows(folder/"archives.tsv"))
    check([int(r["chrom"]) for r in listing] == list(CHROM), "missing chromosome")
    for c, r in zip(CHROM,listing):
        check(r["file"] == f"chr{c}.tsv.gz" and digest(folder/r["file"]) == r["sha256"], c)


def run(panel, tools, out, workers, fit):
    test = fit is not None
    if test:
        from cutoffs import check_freeze
        check_freeze(fit,panel)
    expected = inputs(panel)
    model.scanner(tools)
    out.mkdir(parents=True,exist_ok=False)
    jobs = [(panel,tools,out,c,test,expected) for c in CHROM]
    with mp.get_context("spawn").Pool(workers) as pool:
        results = []
        for r in pool.imap_unordered(chromosome,jobs):
            results.append(r)
            print("complete", r["file"], len(results), flush=True)
    write(out/"archives.tsv",sorted(results,key=lambda r:r["chrom"]))
    if test:
        check_freeze(fit,panel)
        write(out/"binding.tsv",[dict(freeze=digest(fit/"freeze.tsv"),test=digest(out/"archives.tsv"))])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for arg in ("panel","tools","out"):
        ap.add_argument(arg,type=Path)
    ap.add_argument("--workers",type=int,choices=range(1,17),default=10)
    ap.add_argument("--fit",type=Path)
    a = ap.parse_args()
    run(a.panel,a.tools,a.out,a.workers,a.fit)
