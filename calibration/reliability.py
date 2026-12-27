"""Descriptive, post-test checks of allele confidence and uneven observation masks."""
from collections import defaultdict
from itertools import product
import argparse
import multiprocessing as mp
from pathlib import Path

import numpy as np

import survey as s
import cutoffs as c
import transmission as t
from panels import TEST, POPS, check, read_rows, write
from evaluate import f

METHODS = t.METHODS


def record(hist, source, method, truth, prediction, saved):
    if not len(truth):
        check(saved==".","empty loss")
        return
    d = prediction-truth
    check(abs(float(saved)-d@d/len(d)) < 1e-11, "archived loss")
    p = np.maximum(prediction,1-prediction)
    correct = np.where(p==.5,.5,(prediction>.5)==truth)
    group = np.searchsorted(np.arange(55,100,5)/100,p,side="right")
    bins = zip(np.bincount(group,minlength=10), np.bincount(group,weights=p,minlength=10),
               np.bincount(group,weights=correct,minlength=10))
    for i,counts in enumerate(bins):
        hist[source,method,50+i*5] += counts


def simulate(task):
    panel,test,fit,chrom = task
    expected = s.inputs(panel)
    cuts = c.limits(fit)
    masks = s.load(panel,expected,f"mask{chrom}.npz")
    pool = np.flatnonzero(~masks["fit"])
    rows = {(r["pop"],int(r["start"]),int(r["k"]),int(r["rep"]),int(r["pct"])):r
            for r in read_rows(test/f"chr{chrom}.tsv.gz")
            if r["profile"]=="empirical" and r["scenario"]=="full" and
            r["k"]!="3" and r["pct"]!="65"}
    hist = defaultdict(lambda:np.zeros(3))
    strata = defaultdict(lambda:np.zeros(5,dtype=np.int64))
    for pop in TEST:
        p = s.load(panel,expected,f"{pop}{chrom}.npz")
        for start in s.starts(panel,chrom):
            ix = slice(*np.searchsorted(p["cm"],[start,start+8]))
            block = (p["cm"][ix]-start).astype(int)
            q = (p["ac"][ix]+.5)/81
            data = p["bp"][ix],block,p["tv"][ix],q,p["hap"][ix],p["idx"][ix]
            for k,rep in product((5,10),(0,2)):
                rng = np.random.default_rng([66021,chrom,start,POPS.index(pop),k,rep])
                for profile,pct,_,_,obj in s.observations(rng,data,masks["mask"],pool,k,rep,True,None):
                    if pct==65:
                        break
                    row = rows.pop((pop,start,k,rep,pct))
                    args = obj.args
                    visible = args["visible"]
                    target, = np.flatnonzero(obj.labels=="true")
                    n = int(visible.sum())
                    covered = int((args["target"][target]>=0).sum())
                    band = "unobserved_grid" if not n else ("under10","10to30","30to65","65plus")[
                        np.searchsorted([.10,.30,.65],covered/n,side="right")]
                    base,_ = s.model.anchors(args["dip"],q,.02)
                    joint,pooled = s.model.update(args["sparse"],base,q,.02,block,visible)
                    for m,state in zip(METHODS,(base,pooled,joint)):
                        first = int(row[m+"_label"]=="true")
                        call = first and float(row[m+"_score"])>=cuts[profile,k,pct,m,chrom,"margin"]
                        strata[band,m] += [1,n,covered,first,int(call)]
                        pred = s.model.copies(state)[0]
                        for key,mask in (("loss",~visible),("gap",~visible&(args["dip"]<0).all(axis=0))):
                            check(int(mask.sum())==int(row[key+"_sites"]),"reserved blocks")
                            record(hist,key,m,obj.truth[mask],pred[mask],row[m+"_"+key])
    check(not rows,"unreplayed trials")
    return dict(hist),dict(strata)


def relatives(panel,family,hist):
    expected = s.inputs(panel)
    rows = {(r["source"],int(r["family"]),int(r["chrom"]),int(r["start"]),
             int(r["parent"]),int(r["child"])):r for r in read_rows(family/"transmissions.tsv")
            if r["subset"]=="all"}
    for src,i,chrom,name in t.cases():
        z = s.load(panel,expected,name)
        cm = z["cm"]
        for start in range(int(np.ceil(cm.min())),int(cm.max())-7,8):
            ix = slice(*np.searchsorted(cm,[start,start+8]))
            g,q = z["g"][ix],z["q"][ix]
            block = (cm[ix]-start).astype(int)
            for arm,child in product((0,1),(2,3)):
                r = rows.pop((src,i,chrom,start,arm,child))
                rng = np.random.default_rng([66023,("direct","imputed","modern").index(src),
                                              i,chrom,start,arm,child])
                held = (block==rng.integers(4)) | (block==rng.integers(4,8))
                if not len(g):
                    check(r["checked"]=="0","empty family interval")
                    continue
                pred = t.predict(g,arm,child,q,block,held,rng)
                truth,_ = t.transmitted(g[:,child],g[:,1-arm])
                ok = held & (truth>=0) & (g[:,arm]==1)
                check(int(r["checked"])==ok.sum(),"family checks")
                for m in METHODS:
                    record(hist,src,m,truth[ok],pred[m][ok],r[m])
    check(not rows,"unreplayed families")


def run(panel,fit,test,family,out,workers):
    c.check_freeze(fit,panel)
    s.manifest(test)
    hist = defaultdict(lambda:np.zeros(3))
    strata = defaultdict(lambda:np.zeros(5,dtype=np.int64))
    with mp.get_context("spawn").Pool(workers) as pool:
        for h,b in pool.imap(simulate,[(panel,test,fit,k) for k in s.CHROM]):
            for key,v in h.items():
                hist[key] += v
            for key,v in b.items():
                strata[key] += v
    relatives(panel,family,hist)
    out.mkdir(parents=True,exist_ok=False)
    values = []
    for (src,m,lo),(n,stated,correct) in sorted(hist.items()):
        values.append(dict(source=src,method=m,start_pct=lo,sites=int(n),correct=correct,
                           probability=f(stated,n),observed=f(correct,n),gap=f(stated-correct,n)))
    write(out/"confidence.tsv",values)
    write(out/"coverage.tsv",[dict(band=band,method=m,targets=n,visible=total,observed=obs,
          first=first,correct=hits,recovery=f(hits,n)) for (band,m),(n,total,obs,first,hits)
          in sorted(strata.items())])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("panel","fit","test","family","out"):
        ap.add_argument(name,type=Path)
    ap.add_argument("--workers",type=int,choices=range(1,17),default=6)
    a = ap.parse_args()
    run(a.panel,a.fit,a.test,a.family,a.out,a.workers)
