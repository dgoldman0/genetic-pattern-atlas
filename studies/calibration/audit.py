"""Offline census, independent cutoff calculation, paired counts and byte replay."""
from collections import Counter
from itertools import product, zip_longest
from pathlib import Path
import tempfile
import math

import numpy as np

import cutoffs as c
import evaluate
import survey as s
import transmission
from panels import PILOT, ROOT, FIT, TEST, digest, read_rows, check

E = ROOT / "evidence"
PANEL = E / "panel"
TRAIN = E / "fit_full"
TESTSET = E / "test"
FAMILY = E / "family"
FREEZE = "7519b62ac8c42a76c4252a63ff86b5dc72eca7cca0c6ed66569c8624c23532da"


def thresholds():
    """Count distinct scores ascending using reverse cumulative counts and Wilson endpoints."""
    frozen = list(read_rows(TRAIN/"cutoffs.tsv"))
    lookup = {(r["profile"],int(r["k"]),int(r["pct"]),r["method"],int(r["held"]),r["rule"]):
              (r["cutoff"],int(r["calls"]),int(r["errors"]),int(r["control_calls"])) for r in frozen}
    check(len(lookup)==len(frozen)==23760, "cutoff count")
    count = 0
    for key,group in c.split(c.read(TRAIN)).items():
        for m in s.model.SEARCH:
            rows = [r for r in group if r[m+"_label"]!="abstain"]
            chrom = np.array([int(r["chrom"]) for r in rows])
            score = np.array([float(r[m+"_score"]) for r in rows])
            wrong = np.array([int(r[m+"_label"]!="true") for r in rows])
            control = np.array([int(r["scenario"]!="full") for r in rows])
            for held in range(1,23):
                keep = chrom!=held
                levels, idx = np.unique(score[keep],return_inverse=True)
                def total(x):
                    return np.bincount(idx,weights=x[keep])[::-1].cumsum()[::-1]
                n, b, h = total(np.ones(len(rows))),total(wrong),total(control)
                p = b/n
                z = 1.644853627
                upper = (p+z*z/(2*n)+z*np.sqrt(p*(1-p)/n+z*z/(4*n*n)))/(1+z*z/n)
                pilot = ((b+1)/(n+1) <= .04)
                rare = (b-h+19*(h+1))/(n-h+19*(h+1)) <= .04
                for rule,ok in (("pilot",pilot),("margin",pilot & (upper<=.05)),("rare",rare)):
                    use = np.flatnonzero(ok & (n>=40))
                    stats = (".",0,0,0)
                    if len(use):
                        i = use[0]
                        stats = (format(levels[i],".12g"),n[i],b[i],h[i])
                    check(stats==lookup[(*key,m,held,rule)], (key,m,held,rule))
                    count += 1
    check(count==len(frozen), "unverified cutoff")
    print(count,"thresholds and calibration counts independently reproduced",flush=True)


def census(test):
    folder = TESTSET if test else TRAIN
    pops = TEST if test else FIT
    profiles = s.PROFILES if test else s.PROFILES[:3]
    counts = {m:Counter() for m in s.model.SEARCH}
    changes = Counter()
    limits = c.limits(TRAIN)
    windows = {(r["pop"],int(r["chrom"]),int(r["start"])):int(r["markers"])
               for r in read_rows(PANEL/"windows.tsv")}
    seen = 0
    for chrom in range(1,23):
        schedule = product(pops,s.starts(PANEL,chrom),(3,5,10),range(4),profiles,(10,20,30,65))
        for task,r in zip_longest(schedule,read_rows(folder/f"chr{chrom}.tsv.gz")):
            check(task is not None and r is not None,"incomplete schedule")
            pop, start, k, rep, profile, pct = task
            key = (r["pop"],int(r["start"]),int(r["k"]),int(r["rep"]),r["profile"],int(r["pct"]))
            check(task==key and int(r["chrom"])==chrom,"trial key")
            scenario = ("full","absent","full","broken")[rep]
            check(r["scenario"]==scenario,"wrong scenario")
            hold = int(r["left"]),int(r["right"]),int(r["loss_sites"])
            if profile=="empirical" and pct==10:
                initial = hold
            check(initial==hold and 0<=hold[0]<4<=hold[1]<8,"holdout change")
            n = windows[pop,chrom,start]
            check(0<=int(r["gap_sites"])<=hold[2]<=n,"sites")
            labels = {"abstain","partial","opposite","background"}
            if rep%2 == 0:
                labels.add("true")
            elif rep==3:
                labels.add("one_anchor")
            primary = test and profile=="empirical" and k>=5 and pct!=65
            called = set()
            for m in s.model.SEARCH:
                val, label = r[m+"_score"],r[m+"_label"]
                check(label in labels and (label=="abstain")== (val=="."),"invalid winner")
                if val!=".":
                    check(n>0 and math.isfinite(float(val)), "unsupported score")
                if primary:
                    counts[m]["first"] += int(label=="true")
                    if val!="." and float(val)>=limits[profile,k,pct,m,chrom,"margin"]:
                        counts[m]["calls"] += 1
                        counts[m][label] += 1
                        if label=="true":
                            called.add(m)
            if primary:
                for b in ("seed","pooled"):
                    changes[b,"won"] += int("joint" in called and b not in called)
                    changes[b,"lost"] += int("joint" not in called and b in called)
            for metric in ("loss","gap"):
                active = rep%2==0 and int(r[metric+"_sites"])>0
                for m in s.CORE:
                    val = r[m+"_"+metric]
                    check(0<=float(val)<=1 if active else val==".","invalid prediction result")
            seen += 1
    check(seen == 427*len(pops)*3*4*len(profiles)*4,"search count")
    print(folder.name,seen,"complete views",flush=True)
    if test:
        for r in read_rows(ROOT/"outputs/performance.tsv"):
            if r["rule"]=="margin" and r["group"]=="primary":
                t = counts[r["method"]]
                check(int(r["first"])==t["first"] and int(r["correct"])==t["true"]
                      and int(r["calls"])==t["calls"],"primary counts")
        for r in read_rows(ROOT/"outputs/decision.tsv"):
            b = r["baseline"]
            check(int(r["gained"])==changes[b,"won"] and int(r["lost"])==changes[b,"lost"],
                  "paired recount")


def families(tmp):
    check(list(read_rows(FAMILY/"binding.tsv"))==[dict(freeze=FREEZE,
          family=digest(FAMILY/"transmissions.tsv"),descendants=digest(FAMILY/"descendants.tsv"))],
          "family binding")
    transmission.summaries(FAMILY,tmp)
    for name in ("ranking.tsv","prediction.tsv"):
        check(digest(tmp/name)==digest(FAMILY/name),name)
    counts = Counter()
    seen = set()
    for r in read_rows(FAMILY/"transmissions.tsv"):
        key = tuple(r[k] for k in ("source","family","chrom","start","parent","child","subset"))
        check(key not in seen,"family duplicate")
        seen.add(key)
        counts[r["source"],r["subset"]] += 1
        check(int(r["checked"])+int(r["conflict"])<=int(r["heterozygous"])<=int(r["held"]),
              "transmission support")
        for m in transmission.METHODS:
            check(0<=float(r[m])<=1 if int(r["checked"]) else r[m]==".","transmission loss")
    check(counts==Counter({(key,s):n for key,n in
          (("direct",1708),("imputed",92),("modern",640)) for s in ("all","tv")}), "family census")
    limits = c.limits(TRAIN)
    totals = Counter()
    for r in read_rows(FAMILY/"descendants.tsv"):
        l,rt,a,bad = [int(r[k]) for k in ("left","right","agree","conflict")]
        n = l+rt
        label = "conflict" if bad else "sparse" if n<12 or min(l,rt)<2 else (
            "supported" if a/n>=.95 else "opposite" if a/n<=.05 else "mixed")
        check(label==r["support"], "transmission label")
        cutoff = limits["fixed25",3,65,r["method"],int(r["chrom"]),"margin"]
        call = int(r["score"]!="." and float(r["score"])>=cutoff)
        check(call==int(r["call"]) and int(r["grandchild"])==int(r["first"])*call,"grandchild")
        totals[r["method"]] += 1
    check(totals==Counter({m:192 for m in transmission.METHODS}),"extended pedigree tests")
    print("Verified all pedigree rows, labels and both summary tables.",flush=True)


def diagnostics():
    bins = list(read_rows(E/"diagnostics/confidence.tsv"))
    check(len(bins)==150,"confidence bin count")
    for r in bins:
        n,lo = int(r["sites"]),int(r["start_pct"])/100
        if n:
            check(lo<=float(r["probability"])<=lo+.05000001,"confidence band")
            check(round(float(r["correct"])/n,8)==float(r["observed"]),"observed fraction")
    sites = {r["source"]: int(r["checked"]) for r in read_rows(FAMILY/"prediction.tsv")
             if r["subset"]=="all"}
    sites.update({r["subset"]:int(r["sites"]) for r in read_rows(ROOT/"outputs/predictions.tsv")
                  if r["group"]=="primary"})
    for (source, n), m in product(sites.items(), transmission.METHODS):
        check(sum(int(r["sites"]) for r in bins if r["method"]==m and r["source"]==source)==n,
              "marker totals")
    strata = list(read_rows(E/"diagnostics/coverage.tsv"))
    for r in read_rows(ROOT/"outputs/performance.tsv"):
        if r["rule"]=="margin" and r["group"]=="primary" and r["method"] in transmission.METHODS:
            for key in ("targets","first","correct"):
                check(sum(int(z[key]) for z in strata if z["method"]==r["method"])==int(r[key]),
                      "observation band reconciliation")
    print("Probability and coverage bins agree with the primary and family summaries.")


def verify():
    for line in (ROOT/"checksums.sha256").read_text().splitlines():
        sha,name = line.split(maxsplit=1)
        check(digest(ROOT/name)==sha, name)
    s.inputs(PANEL)
    check(digest(TRAIN/"freeze.tsv")==FREEZE and
          c.seal(TRAIN,PANEL)==list(read_rows(TRAIN/"freeze.tsv")),"frozen calibration")
    check(digest(TESTSET/"archives.tsv") ==
          "5c3bff49062a5a686bb49c905e16cf6a2f28066cc7b65e8b8124d45fe4d3c02a","test inventory")
    for test in (False,True):
        census(test)
    thresholds()
    diagnostics()
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        families(tmp)
        out = tmp/"outputs"
        evaluate.build(TRAIN,TESTSET,out)
        check({p.name for p in out.iterdir()} == {p.name for p in (ROOT/"outputs").iterdir()},
              "output inventory")
        for p in out.iterdir():
            check(digest(p)==digest(ROOT/"outputs"/p.name),p.name)
    print("Reproduced all five simulation tables and checked both primary comparisons.")


if __name__ == "__main__":
    verify()
