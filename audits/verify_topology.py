"""Recount the compact topology evidence and the offline figure without genomes."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
import json
from math import comb
from pathlib import Path
from statistics import median

from pattern_atlas import canonical_json
from pattern_atlas.models import topology as top
from pattern_atlas.research import lives, topology as study

ROOT = Path(__file__).resolve().parent
FILES = {"collection":"70e0dfeadcb591bd307db6bd45d0017b752b3cc502fda84f384c8b3a67440809",
         "families":"e2dcca1ab717434566cba8d291d4aabd0fc8bf210423e1d17f77438a8e6f197b",
         "support":"73f17a9ae5b2a1007c09ff34045aae0613e0017376595e217d57adee56cb12ed"}


def require(condition, what):
    if not condition:
        raise ValueError(what)


def verify_collection(entries, result):
    require(len(result["controls"]) == 99, "Missing rearrangement")
    actual = result["actual"]
    for mode in ("static","strong","inclusive"):
        rows = [actual["static"]] if mode=="static" else actual[mode]["periods"]
        for t,row in enumerate(rows):
            members = {}
            for e in entries:
                p = e["periods"][t]
                if mode=="static":
                    members[e["id"]] = set(e["members"])
                elif p["active"] and (p["state"]=="strong" or (mode=="inclusive" and p["state"]=="weak")):
                    members[e["id"]] = {e["members"][i] for i in p["active"]}
            require(sorted(members)==row["vertices"], "Changed activity")
            counts = {s:len(set.intersection(*(members[i] for i in s)))
                      for n in range(1,5) for s in combinations(sorted(members),n)}
            for k,level in enumerate(row["levels"],1):
                faces = top.complex_at(counts,k)
                require(top.betti(faces)==level["betti"]==top.at_level(row["bars"],k),
                        "Wrong collection topology")
                require(list(map(len,top.strata(faces)))==level["faces"],"Wrong joint intersections")
                for key,val in top.skeleton(faces).items():
                    require(val==level[key],"Skeleton discrepancy")
        if mode!="static":
            for link in actual[mode]["boundaries"]:
                for m in link["levels"]:
                    for j in (0,1):
                        require(m["left"][j]==m["through"][j]+m["lost"][j] and
                                m["right"][j]==m["through"][j]+m["gained"][j],"Flow discrepancy")
                for name,values in link["totals"].items():
                    require(list(map(sum,zip(*(m[name] for m in link["levels"]))))==values,
                            "Transition total discrepancy")
    raw, adjusted = (result["graph"][m] for m in ("raw","adjusted"))
    require(raw["common"]["totals"][0]==adjusted["common"]["totals"][0], "Unequal common support")
    require(len(raw["controls"])==len(adjusted["controls"])==16, "Missing graph controls")


def verify_families(entries, record, extra, split):
    actual,controls = record["actual"],record["controls"]
    require(study.decision(actual,controls)==record["decision"], "Decision mismatch")
    require(len(extra["controls"])==(99 if split else 0),"Wrong opportunity controls")
    require(len(actual["details"])==5*len(entries), "Wrong number of pattern periods")
    totals = [[0]*3 for _ in range(4)]
    frames = []
    for t in range(5):
        counts = Counter()
        frames.append([])
        for i,e in enumerate(entries):
            r = actual["details"][t*len(entries)+i]
            require((r["pattern"],r["t"])==(e["id"],t), "Wrong period or definition")
            q = r["forms"]
            require(q["eligible"]==r["measurable"][3]==q["disconnected"]+sum(q["connected"].values())
                    and q["eligible"]+q["unsupported"]==comb(len(e["members"]),4),"Quartet support")
            counts.update(q["connected"])
            if split:
                faces = {tuple(f[:-1]):f[-1] for f in extra["actual"]["faces"][t][i]}
                require(json.loads(canonical_json(top.bars(faces))) == r["bars"], "Wrong joint faces")
                frames[-1].append(faces)
            for j,level in enumerate(r["levels"],1):
                b = level["betti"]
                require(top.at_level(r["bars"],j)==b,"Wrong family interval")
                require(all(0 <= x <= n for x,n in zip(level["surviving"],b[1:])), "Invalid bound")
                for d,n in enumerate(b):
                    totals[j-1][d] += n
                if split:
                    f = top.complex_at(faces,j)
                    require(b==top.betti(f) and list(map(len,top.strata(f)))==level["faces"],
                            "Wrong family ranks")
                    require(all(level[k]==v for k,v in top.skeleton(f).items()),"Wrong cut or bridge")
        require(counts == Counter(actual["shapes"][t]),"Wrong form totals")
    require(totals==actual["spectra"],"Family totals")
    require(sum(sum(c.values()) for c in actual["shapes"])==actual["connected"], "Connected total")
    for t,step in enumerate(extra["actual"]["boundaries"]):
        require(bool(step["repeated"][0])==bool(actual["boundaries"][t]["disjoint"]),
                "Shape repeat mismatch")
        if split:
            for k in range(1,5):
                pairs = (top.through(top.complex_at(x,k),top.complex_at(y,k))
                         for x,y in zip(frames[t],frames[t+1],strict=True))
                require(list(map(sum,zip(*pairs)))==step["through"][k-1],"Wrong through counts")
    for r in [extra["actual"],*extra["controls"]]:
        for n in range(5):
            require(r["repeated"][n] <= r["offered"][n] <= r["pairs"][n] and
                    r["repeated"][n] <= r["repeated_pairs"][n] <= r["pairs"][n],"Offer mismatch")


def labeled_form(faces, vertices, chroms, code, shared):
    """Place the chromosomes on the canonical drawing, resolving symmetries by position."""
    for order in permutations(vertices):
        states = [tuple(sorted(order[i] for i in part)) for part in top.PARTS]
        if sum(1 << j for j,f in enumerate(states) if f in faces)==code:
            yield (order.index(shared), [chroms[i] for i in order])


def connected_pairs(systems, trace):
    """Reconstruct the comparisons directly from the retained positive faces."""
    examples, partial = [], []
    for t, step in enumerate(trace["boundaries"]):
        pairs, repeats = [0]*5, [0]*5
        for system in systems:
            chroms = system["chroms"]
            forms, frames = [], []
            for j in (t, t+1):
                faces = {tuple(f[:-1]) for f in system["faces"][j]}
                frames.append(faces)
                active = sorted(v[0] for v in faces if len(v)==1)
                observed = top.quartets(faces, combinations(active, 4))
                # The retained data omit unavailable quartets. Establish that
                # none of the connected forms needs an exclusion in this replay.
                require(len(observed)==system["connected"][j], "Quartet availability mismatch")
                forms.append(observed)
            for a, first in forms[0].items():
                for b, second in forms[1].items():
                    overlap = len(set(a).intersection(b))
                    pairs[overlap] += 1
                    repeats[overlap] += first == second
                    if not overlap:
                        example = [dict(code=int(form.split("-")[-1]),
                                        chroms=sorted(chroms[i] for i in vertices))
                                   for vertices,form in ((a,first),(b,second))]
                        examples.append(dict(id=system["id"], t=t, forms=example))
                    if overlap==1 and first==second:
                        shared, = set(a).intersection(b)
                        code = int(first.split("-")[-1])
                        labels = [min(labeled_form(frame,q,chroms,code,shared))[1]
                                  for frame,q in zip(frames,(a,b))]
                        partial.append(dict(id=system["id"], t=t, code=code, shared=chroms[shared],
                                            labels=labels))
        require(pairs==step["pairs"] and repeats==step["repeated_pairs"], "Pair recount failed")
    return examples, sorted(partial, key=lambda row:row["code"])


def component_breakdown(data, systems, families, static):
    """Post hoc description of the two components at one shared constituent."""
    members = {e["id"]:e["members"] for e in data["lives"] if e["scope"]=="Global"}
    unseen = set(members)
    groups = []
    while unseen:
        ids = {min(unseen)}
        states = set()
        while ids & unseen:
            unseen -= ids
            states.update(*(members[i] for i in ids))
            ids.update(i for i in unseen if states.intersection(members[i]))
        common = set.intersection(*(set(members[i]) for i in ids))
        levels = top.common_counts({i:members[i] for i in ids})
        spectra = [top.betti(top.complex_at(levels,k)) for k in range(1,17)]
        result = dict(ids=sorted(ids), common=sorted(data["members"][m]["chrom"] for m in common),
                      types=Counter(data["members"][m]["tier"] for m in states), spectra=spectra)
        for variant in ("split","full"):
            rows = [r for r in families["Global/"+variant]["actual"]["details"] if r["pattern"] in ids]
            result[variant] = dict(eligible=sum(r["forms"]["eligible"] for r in rows),
                                   connected=sum(sum(r["forms"]["connected"].values()) for r in rows))
        distinct = {}
        for system in systems:
            if system["id"] not in ids:
                continue
            for t,frame in enumerate(system["faces"]):
                faces = {tuple(f[:-1]) for f in frame}
                active = sorted(v[0] for v in faces if len(v)==1)
                for q,shape in top.quartets(faces, combinations(active,4)).items():
                    key = frozenset(members[system["id"]][v] for v in q)
                    require(distinct.setdefault((t,key),shape)==shape, "Inconsistent shared quartet")
        away = [v for (t,key),v in distinct.items() if not common & key]
        result.update(distinct=len(distinct), quartets=len({k for t,k in distinct}),
                      forms=len(set(distinct.values())), away=len(away), away_forms=len(set(away)))
        groups.append(result)
    for k,level in enumerate(static["levels"]):
        require([sum(g["spectra"][k][j] for g in groups) for j in range(3)]==level["betti"],
                "Disjoint component totals")
    return sorted(groups,key=lambda group:len(group["ids"]))


def figure_data(data, collection, families, support):
    payload = dict(scales={}, systems=[], shapes=families["Global/split"]["actual"]["shapes"])
    scoped = collection["Global"]
    for mode in ("static","strong","inclusive"):
        item = scoped["actual"][mode]
        lines = [item] if mode=="static" else item["periods"]
        payload["scales"][mode] = [[dict(b=r["betti"], cuts=r["cuts"], branches=r["branches"],
                                          bridges=r["bridges"], size=r["faces"][0])
                                    for r in line["levels"]] for line in lines]
    payload["reference"] = []
    for j in range(16):
        loops = [c["static"][j][1] for c in scoped["controls"]]
        payload["reference"].append([min(loops),median(loops),max(loops)])
    for scope in lives.SCOPES:
        entries = [e for e in data["lives"] if e["scope"]==scope]
        f = families[scope+"/split"]["actual"]
        trace = support[scope+"/split"]["actual"]
        for i,e in enumerate(entries):
            rows = f["details"][i::len(entries)]
            payload["systems"].append(dict(id=e["id"],scope=scope,
                chroms=[data["members"][m]["chrom"] for m in e["members"]],
                faces=[x[i] for x in trace["faces"]],
                metrics=[[[l["betti"],l["cuts"],l["bridges"]] for l in r["levels"]] for r in rows],
                connected=[sum(r["forms"]["connected"].values()) for r in rows],
                observable=[r["forms"]["eligible"] for r in rows]))
        examples,partial = connected_pairs([s for s in payload["systems"] if s["scope"]==scope],trace)
        if scope=="Global":
            payload["examples"] = examples
            payload["partial"] = partial
    payload["groups"] = component_breakdown(data,payload["systems"],families,scoped["actual"]["static"])
    return canonical_json(payload)


def run(args):
    data,pins = study.inputs(args.archive,args.history)
    records = {}
    for name,digest in FILES.items():
        raw = (ROOT/("topology_"+name+".json")).read_bytes()
        require(sha256(raw).hexdigest()==digest, "Changed "+name)
        records[name] = json.loads(raw)
    require(records["collection"]["pins"]==records["families"]["pins"]==pins, "Changed pins")
    supp = records["support"]
    require(supp["primary"]==FILES["families"] and
            supp["design"]==sha256((ROOT/"TOPOLOGY_SUPPORT.md").read_bytes()).hexdigest(), "Supplement pins")
    collection = records["collection"]["scopes"]
    families = records["families"]["comparisons"]
    support = supp["comparisons"]
    for scope in lives.SCOPES:
        entries = [e for e in data["lives"] if e["scope"]==scope]
        verify_collection(entries,collection[scope])
        for setting in ("split","full","balanced"):
            key = scope+"/"+setting
            verify_families(entries,families[key],support[key],setting=="split")
    payload = figure_data(data,collection,families,support)
    if args.export:
        with args.export.open("x") as out:
            out.write(payload)
    else:
        html = (ROOT/"topology.html").read_text()
        require('<script type="application/json" id="data">'+payload+'</script>' in html, "Figure mismatch")
    print("Recounted collection profiles, 420 family snapshots, six decisions and 140 split-marker complexes.")


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive",type=Path,required=True)
    parser.add_argument("--history",type=Path,required=True)
    parser.add_argument("--export",type=Path)
    run(parser.parse_args())
