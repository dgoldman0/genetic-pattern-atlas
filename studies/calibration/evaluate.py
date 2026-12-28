"""Summarize all methods at frozen cutoffs without optimizing any test threshold."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse

import numpy as np

import cutoffs
import survey as s
from panels import TEST, check, digest, read_rows, write

METHODS = s.model.SEARCH
LABELS = ("abstain","true","partial","opposite","background","one_anchor")
CONTRASTS = (("network","joint","seed"),("weighting","joint","pooled"),
             ("pooling","pooled","seed"),("links","joint","rewired"))
CORE = s.CORE


def f(a,b):
    return round(float(a)/float(b),8) if b else "."


def numeric(x):
    return float(x) if x != "." else np.nan


def arrays(test):
    dtype = [("chrom","i1"),("pop","i1"),("k","i1"),("pct","i1"),("rep","i1"),
             ("profile","i1"),("score","f8",len(METHODS)),("label","i1",len(METHODS)),
             ("sites","i4",2),("loss","f8",(2,len(CORE)))]
    def values():
        for r in cutoffs.read(test):
            yield (int(r["chrom"]),TEST.index(r["pop"]),int(r["k"]),int(r["pct"]),int(r["rep"]),
                   s.PROFILES.index(r["profile"]),[numeric(r[m+"_score"]) for m in METHODS],
                   [LABELS.index(r[m+"_label"]) for m in METHODS],
                   [int(r[key+"_sites"]) for key in ("loss","gap")],
                   [[numeric(r[m+"_"+key]) for m in CORE] for key in ("loss","gap")])
    return np.fromiter(values(),dtype=dtype)


def decisions(x, limits, rule):
    grid = np.full((4,11,66,23,len(METHODS)),np.inf)
    for profile,k,pct,c in product(range(4),s.K,s.PCT,s.CHROM):
        key = s.PROFILES[profile] if profile != 3 else "empirical"
        grid[profile,k,pct,c] = [limits[key,k,pct,m,c,rule] for m in METHODS]
    cuts = grid[x["profile"],x["k"],x["pct"],x["chrom"]]
    return np.where(x["score"] >= cuts,x["label"],0)


def strata(x):
    main = (x["k"] > 3) & (x["pct"] < 65)
    primary = main & (x["profile"] == 0)
    yield "primary","all",primary
    for i, profile in enumerate(s.PROFILES):
        match = x["profile"] == i
        yield "profile",profile,main & match
        for pct in s.PCT:
            yield "profile_pct",f"{profile}_{pct}",match & (x["k"]>3) & (x["pct"]==pct)
            for k in s.K:
                yield "cell",f"{profile}_{k}_{pct}",match & (x["k"]==k) & (x["pct"]==pct)
    for i,pop in enumerate(TEST):
        yield "pop",pop,primary & (x["pop"]==i)
    for c in s.CHROM:
        yield "chrom",c,primary & (x["chrom"]==c)
    for k in s.K:
        yield "size",k,(x["k"]==k) & (x["pct"] < 65) & (x["profile"]==0)


def summarize(tables, key, data, calls):
    pos = data["rep"] % 2 == 0
    n = int(pos.sum())
    check(n*2 == len(pos), "imbalanced groups")
    rare = key["rule"]=="rare"
    status = {}
    for j,m in enumerate(METHODS):
        v = calls[:,j]
        hist = np.bincount(v,minlength=len(LABELS))
        right = hist[1]
        made = len(pos)-hist[0]
        bad = made-right
        absent = np.count_nonzero((data["rep"]==1)&(v>0))
        broken = np.count_nonzero((data["rep"]==3)&(v>0))
        extra = 18*(absent+broken)
        top = (data["label"][:,j] == 1).sum()
        ok = (20*(bad+extra) <= made+extra) if rare else (20*bad <= made)
        status[m] = "unsupported" if made == 0 else "qualified" if ok else "over_limit"
        tables["performance"].append(dict(**key,method=m,targets=n,first=top,top_rate=f(top,n),
              correct=right,calls=made,wrong=bad,abstain=hist[0],recovery=f(right,n),
              false50=f(bad,made),false05=f(bad+extra,made+extra),status=status[m],
              wrong_full=bad-absent-broken,absent=absent,broken=broken,
              **dict(zip(LABELS[2:],hist[2:]))))
    for name,m,b in CONTRASTS:
        a = calls[:,METHODS.index(m)] == 1
        z = calls[:,METHODS.index(b)] == 1
        added, lost = int((a&~z).sum()),int((z&~a).sum())
        ok = (status[m],status[b])
        result = ("unsupported" if "unsupported" in ok else "over_limit" if "over_limit" in ok
                  else "met" if (added-lost)*10 >= n else "below_ten_points")
        summary = dict(**key,contrast=name,method=m,baseline=b,targets=n,gained=added,lost=lost,
                       net=added-lost,gain=f(added-lost,n),result=result)
        tables["paired"].append(summary)
        if key["rule"] == "margin" and key["group"]=="primary" and name in ("network","weighting"):
            tables["decision"].append(summary)
    if key["rule"]=="margin":
        for i, subset in enumerate(("loss","gap")):
            sites = data["sites"][pos,i]
            keep = sites>0
            values = data["loss"][pos,i][keep]
            check(np.isfinite(values).all(),"loss")
            means = values.mean(axis=0) if len(values) else np.zeros(len(CORE))
            tables["predictions"].append(dict(group=key["group"],level=key["level"],
                  subset=subset,targets=n,evaluable=keep.sum(),sites=sites.sum(),
                  **{m: f(val,1) if len(values) else "." for m,val in zip(CORE,means)},
                  reduction=f(means[1]-means[2],means[1])))


def uncertainty(x, calls):
    weights = np.random.default_rng(66022).multinomial(22,np.full(22,1/22),size=2000)
    def total(values):
        return weights @ np.bincount(x["chrom"]-1,weights=values,minlength=22)
    def ratio(a,b):
        return np.divide(a,b,out=np.full(len(b),np.nan),where=b>0)
    n = total(x["rep"]%2==0)
    series = {}
    for m in CORE:
        values = calls[:,METHODS.index(m)]
        right, made = total(values==1),total(values>0)
        series[m+"_recovery"] = right/n
        series[m+"_false50"] = ratio(made-right,made)
    for name,m,b in CONTRASTS:
        series[name+"_gain"] = series[m+"_recovery"] - series[b+"_recovery"]
    for i,kind in enumerate(("loss","gap")):
        values = np.nan_to_num(x["loss"][:,i])
        series[kind+"_reduction"] = 1-ratio(total(values[:,2]),total(values[:,1]))
    for metric,vals in series.items():
        valid = vals[np.isfinite(vals)]
        lo,hi = np.quantile(valid,[.025,.975]).round(8) if len(valid) else (".",".")
        yield dict(metric=metric,draws=len(valid),lo=lo,hi=hi)


def build(fit,test,out):
    s.manifest(fit)
    s.manifest(test)
    check(list(read_rows(test/"binding.tsv")) == [dict(freeze=digest(fit/"freeze.tsv"),
          test=digest(test/"archives.tsv"))],"wrong freeze")
    x = arrays(test)
    limits = cutoffs.limits(fit)
    tables = {k:[] for k in ("performance","paired","decision","predictions","uncertainty")}
    for rule in cutoffs.RULES:
        calls = decisions(x,limits,rule)
        for group,level,keep in strata(x):
            summarize(tables,dict(rule=rule,group=group,level=level),x[keep],calls[keep])
            if rule=="margin" and group=="primary":
                tables["uncertainty"].extend(uncertainty(x[keep],calls[keep]))
    out.mkdir(parents=True,exist_ok=False)
    for name,values in tables.items():
        write(out/(name+".tsv"),values)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fit","test","out"):
        parser.add_argument(name,type=Path)
    args = parser.parse_args()
    build(args.fit,args.test,args.out)
