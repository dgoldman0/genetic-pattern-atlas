"""Transfer the unchanged predictors to withheld family transmissions."""
from pathlib import Path
import argparse
from collections import Counter
from itertools import product
import numpy as np

import survey as s
import cutoffs
from panels import write, read_rows, digest, check
from evaluate import f

METHODS = ("seed","pooled","joint")


def transmitted(child, spouse):
    allele = child - spouse//2
    known = (child >= 0) & ((spouse == 0) | (spouse == 2))
    ok = known & ((allele==0) | (allele==1))
    return np.where(ok,allele,-1), known & ~ok


def draw(g,rng):
    return np.where(g==1,rng.integers(2,size=g.shape),g//2).astype(np.int8)


def predict(g, arm, child, q, block, held, rng):
    """Withhold the other parent entirely, and the starting child on reserved blocks."""
    dip = g[:,[arm,child]].T.copy()
    dip[1,held] = -1
    neighbor = draw(g[:,5-child],rng)[None,:]
    base,_ = s.model.anchors(dip,q,.02)
    joint,pooled = s.model.update(neighbor,base,q,.02,block,~held)
    return {name:s.model.copies(state)[0] for name,state in zip(METHODS,(base,pooled,joint))}


def family(key,g,q,tv,block,held,arm,child,rng):
    result = predict(g,arm,child,q,block,held,rng) if len(g) else {}
    truth,conflict = transmitted(g[:,child],g[:,1-arm])
    for subset,mask in (("all",held),("tv",held&tv)):
        eligible = mask & (g[:,arm]==1)
        use = eligible & (truth>=0)
        row = dict(**key,subset=subset,held=int(mask.sum()),heterozygous=int(eligible.sum()),
                   conflict=int((eligible&conflict).sum()),checked=int(use.sum()))
        for m in METHODS:
            row[m] = "."
            if use.any():
                error = result[m][use]-truth[use]
                row[m] = format((error @ error) / use.sum(),".12g")
        yield row


def lineage(g,arm,mid,block,held):
    first,err1 = transmitted(g[:,mid],g[:,1-arm])
    last,err2 = transmitted(g[:,5],g[:,4])
    parent = g[:,arm]
    incompatible = ((parent == 0)&(first == 1)) | ((parent == 2)&(first == 0))
    eligible = held & (g[:,mid]==1) & (parent>=0)
    miss = eligible & (err1 | err2 | incompatible)
    ok = eligible & ~miss & (first>=0) & (last>=0)
    n = int(ok.sum())
    left = int((ok & (block<4)).sum())
    agree = int((ok & (first == last)).sum())
    if miss.any():
        label = "conflict"
    elif n < 12 or min(left,n-left) < 2:
        label = "sparse"
    elif 20*agree >= 19*n:
        label = "supported"
    elif 20*agree <= n:
        label = "opposite"
    else:
        label = "mixed"
    return dict(support=label,left=left,right=n-left,agree=agree,conflict=int(miss.sum()))


def grandchild(key,g,q,peers,block,held,arm,mid,rng,limits):
    # The observed grandchild and the peers have identical sampling and error models.
    dip = g[:,[arm,mid]].T.copy()
    noise = rng.random((*dip.shape,2)) < .02
    h = np.stack((dip>0,dip==2),axis=-1)
    dip = np.where(rng.random(dip.shape) < .65,(h ^ noise).sum(axis=-1),-1)
    order = rng.permutation(20)
    candidate = np.column_stack((g[:,5],peers))[:,order]
    obs = draw(np.column_stack((g[:,5-mid],candidate)).T,rng)
    obs = np.where(rng.random(obs.shape)<.25,obs ^ (rng.random(obs.shape)<.02),-1)
    target = obs[1:]
    target[:,held] = -1
    base,gate = s.model.anchors(dip,q,.02)
    joint,pooled = s.model.update(obs[:1],base,q,.02,block,~held)
    a,b = zip(*(s.model.copies(w) for w in (base,pooled,joint)))
    ranks = s.model.scores(np.array(a),np.array(b),target,q,.02,block,~held)
    valid = gate[~held].sum() > 0
    checks = lineage(g,arm,mid,block,held)
    for m,values in zip(METHODS,ranks):
        i = s.search.top(values) if valid else -1
        cutoff = limits["fixed25",3,65,m,key["chrom"],"margin"]
        score = format(values[i],".12g") if i>=0 else "."
        first = int(i>=0 and order[i]==0)
        made = int(i>=0 and float(score)>=cutoff)
        yield dict(**key,**checks,method=m,score=score,first=first,call=made,grandchild=first*made)


def cases():
    for c in s.CHROM:
        yield "direct",0,c,f"direct{c}.npz"
    for c in (14,22):
        yield "imputed",0,c,f"imputed{c}.npz"
    for i,c in product(range(5),(20,21,22)):
        yield "modern",i,c,f"modern{i}_{c}.npz"


def run(panel, fit, out):
    cutoffs.check_freeze(fit,panel)
    expected = s.inputs(panel)
    limits = cutoffs.limits(fit)
    rows,extra = [],[]
    for source,i,c,name in cases():
        z = s.load(panel,expected,name)
        cm = z["cm"]
        check(np.all(np.diff(cm)>=0),"family marker order")
        for start in range(int(np.ceil(cm.min())),int(cm.max())-7,8):
            ix = slice(*np.searchsorted(cm,[start,start+8]))
            g,q,tv = z["g"][ix],z["q"][ix],z["tv"][ix]
            block = (cm[ix]-start).astype(int)
            for arm,child in product((0,1),(2,3)):
                seed = [66023,("direct","imputed","modern").index(source),i,c,start,arm,child]
                rng = np.random.default_rng(seed)
                left,right = int(rng.integers(4)),int(rng.integers(4,8))
                held = (block==left)|(block==right)
                key = dict(source=source,family=i,chrom=c,start=start,parent=arm,child=child,
                           hold_left=left,hold_right=right)
                rows.extend(family(key,g,q,tv,block,held,arm,child,rng))
                if source=="modern" and int(z["mid"])==child:
                    extra.extend(grandchild(key,g,q,z["peers"][ix],block,held,arm,child,rng,limits))
    out.mkdir(parents=True,exist_ok=False)
    write(out/"transmissions.tsv",rows)
    write(out/"descendants.tsv",extra)
    write(out/"binding.tsv",[dict(freeze=digest(fit/"freeze.tsv"),family=digest(out/"transmissions.tsv"),
                                   descendants=digest(out/"descendants.tsv"))])
    summaries(out,out)


def summaries(src,out):
    rows = list(read_rows(src/"transmissions.tsv"))
    totals = []
    for source,subset in product(("direct","imputed","modern"),("all","tv")):
        group = [r for r in rows if r["source"]==source and r["subset"]==subset]
        good = [r for r in group if int(r["checked"])]
        sums = {m:sum(float(r[m]) for r in good) for m in METHODS}
        totals.append(dict(source=source,subset=subset,windows=len(group),usable=len(good),
                           **{key:sum(int(r[key]) for r in group)
                              for key in ("held","heterozygous","conflict","checked")},
                           **{m:f(v,len(good)) for m,v in sums.items()},
                           reduction=f(sums["pooled"]-sums["joint"],sums["pooled"])))
    write(out/"prediction.tsv",totals)
    rows = list(read_rows(src/"descendants.tsv"))
    results = []
    for support,m in product(("supported","opposite","mixed","sparse","conflict"),METHODS):
        group = [r for r in rows if r["support"]==support and r["method"]==m]
        results.append(dict(support=support,method=m,windows=len(group),
                       **{k:sum(int(r[k]) for r in group) for k in ("first","call","grandchild")}))
    write(out/"ranking.tsv",results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel","fit","out"):
        parser.add_argument(name,type=Path)
    a = parser.parse_args()
    run(a.panel,a.fit,a.out)
