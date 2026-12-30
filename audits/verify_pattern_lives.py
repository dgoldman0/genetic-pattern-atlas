"""Recount the empirical biographies from the pinned graph and aggregate evidence."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import median

from pattern_atlas import canonical_json
from pattern_atlas.models import overlap
from pattern_atlas.research import lives
from pattern_atlas.research.history import REPORTS
from pattern_atlas.research.overlap import CALIBRATION_SHA256

ROOT = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(value, reason):
    if not value:
        raise ValueError(reason)


def check_events(groups, events):
    require(len(groups)==5, "Wrong period count")
    for kind,t,left,u,right in events:
        require(0 <= t < u < 5 and all(x in groups[t] for x in left)
                and all(x in groups[u] for x in right), "Unknown endpoints")
        expected = {"fusion":(2,1,1), "branching":(1,2,1), "continuation":(1,1,1), "reassembly":(1,1,2)}
        require((len(left),len(right),u-t)==expected.get(kind), "Wrong event")
        if kind in ("branching","fusion"):
            (whole,), (a,b) = (left,right) if kind=="branching" else (right,left)
            require(set(a)&set(b) and set(a)|set(b)==set(whole), "Bad partition")
        elif kind=="continuation":
            require(len(set(left[0])&set(right[0]))>=3, "Bad continuation")
        else:
            require(left==right and left[0] not in groups[t+1], "Missing intervening gap")


def check_search(row, n):
    all_pairs = set(combinations(range(n),2))
    for measured, passed, groups in zip(row["tested"],row["passed"],row["groups"],strict=True):
        a, b = set(map(tuple,measured)), set(map(tuple,passed))
        require(len(a)==len(measured) and len(b)==len(passed) and
                lives.shared_links(groups) <= b <= a <= all_pairs, "Inconsistent measurement counts")
        for g in groups:
            require(len(g)>=4 and g==sorted(set(g)), "Malformed group")
            for extra in set(range(n))-set(g):
                require(any(tuple(sorted((extra,j))) not in b for j in g), "Nonmaximal group")
    check_events(row["groups"], row["events"])
    for p, subset in zip(row["panels"],lives.panels(n),strict=True):
        require(list(subset)==p["index"] and len(p["checks"])==5, "Changed panel or period")
        confirmed = {}
        for t, r in enumerate(p["checks"]):
            c = r["choice"]
            require(0 <= r["eligible"] <= 41580, "Wrong search size")
            if c is not None:
                require(len(c)==len(set(c))==6 and set(c)<=set(range(12)) and r["eligible"], "Invalid choice")
            else:
                require(r["score"] is None, "Unnominated score")
            require(r["joint"] == (r["score"] is not None and r["score"]>4.772168), "Cutoff mismatch")
            require(not r["strict"] or r["joint"], "Unverified separation")
            if r["joint"]:
                groups = [list(q) for q in overlap.proposals(c)]
                require(all(g in p["groups"][t] for g in groups), "Missing proposal")
                if r["strict"]:
                    confirmed[t] = groups
        check_events(p["groups"],p["events"])
        supported = [e for e in p["events"] if (e[0]=="branching" and confirmed.get(e[3])==e[4])
                     or (e[0]=="fusion" and confirmed.get(e[1])==e[2])]
        require(supported==p["supported"], "Wrong supported events")


def verify_entry(entry, graph, data):
    members = entry["members"]
    source = graph[entry["key"]]
    require(entry["key"]==source["context"]+"/"+entry["id"] and source["evidence"]==entry["source"]
            and source["record"]==entry["record"],"Changed history")
    require(entry["scope"]==source["context"].split(":")[1].split("_")[0], "Geographic mismatch")
    chroms = [data["members"][m]["chrom"] for m in members]
    require(chroms==sorted(set(chroms)), "Repeated chromosome")
    for t,(obs,p) in enumerate(zip(entry["periods"],source["periods"],strict=True)):
        require(set(members[i] for i in obs["active"])==set(p["active_members"])
                and p["state"]==obs["state"] and p["measures"]==obs["strength"], "Wrong active membership")
        n = data["sizes"][entry["scope"]][t][1]
        require(n==obs["families"] and 0<=obs["observed_minor"]<=obs["hits"]<=obs["measured"]<=n
                and 0<=obs["four"]<=min(obs["hits"],obs["four_measured"]) and
                obs["four_measured"]<=obs["measured"], "Wrong family denominators")
        require(sum(q[1] for q in obs["regions"])==obs["hits"] and
                sum(q[2] for q in obs["regions"])==obs["measured"], "Geography mismatch")
        require(0<=obs["sites"]<=obs["hits"] and obs["largest_site"]<=obs["hits"] and
                obs["sites"]*obs["largest_site"]>=obs["hits"], "Site mismatch")
        require((len(obs["active"])<2 and obs["active_hits"] is None) or
                (len(obs["active"])>=2 and 0<=obs["active_hits"]<=obs["hits"]), "Empty set treated as absence")
        require(len(obs["member_hits"])==len(obs["member_measured"])==len(members)
                and all(0<=a<=b<=n for a,b in zip(obs["member_hits"],obs["member_measured"])), "Bad member count")
        require(len(obs["date_counts"])==20 and len(obs["shuffled"])==lives.SHUFFLES
                and all(0<=c<=n for c in obs["shuffled"]), "Wrong count of controls")
    totals = [sum(h) for h in zip(*(p["date_counts"] for p in entry["periods"]))]
    require(set(totals)=={sum(p["hits"] for p in entry["periods"])}, "Dating changed the total")


def summarize(entries, cells):
    rows = [cells[e["id"]] for e in entries]
    counts = sum((Counter(lives.describe(r)) for r in rows), Counter())
    counts = {k:counts[k] for k in lives.describe(rows[0])}
    identities = set()
    for entry, record in zip(entries,rows,strict=True):
        identities.update(lives.label_edges(record, entry["members"]))
    counts.update(distinct_links=len(identities), definitions=len(rows),
                  recurring=sum(bool(lives.repeated(r["passed"])) for r in rows),
                  testable=sum(bool(lives.repeated(r["tested"])) for r in rows),
                  with_group=sum(any(r["groups"]) for r in rows),
                  with_strict=sum(lives.describe(r)["strict"]>0 for r in rows))
    return counts


def bounds(values):
    return [min(values), median(values), max(values)]


def detail(row, controls):
    stats = lives.describe(row)
    stats["controls"] = {k:bounds([v[k] for v in controls]) for k in stats}
    stats["tested"] = [len(x) for x in row["tested"]]
    stats["passed"] = row["passed"]
    stats["repeated"] = lives.repeated(row["passed"])
    stats["observability"] = [[t for t,test in enumerate(row["tested"]) if list(pair) in test]
                              for pair in stats["repeated"]]
    stats["memberships"] = row["groups"]
    stats["transitions"] = row["events"]
    stats["checks"] = row["panels"]
    return stats


def recount(folder, history):
    require(digest(history/"graph.json")==lives.GRAPH, "Wrong graph")
    source = json.loads((history/"graph.json").read_bytes())
    reference = json.loads((ROOT/"concordance.json").read_bytes())["pins"]
    data = json.loads((folder/"observations.json").read_bytes())
    ledger = folder/"networks.jsonl.gz"
    require(digest(ledger)==data["ledger_sha256"], "Ledger digest mismatch")
    expected = {k:reference[k] for k in ("collection","panel_npz","panel_tsv","markers_snp",
                                        "merge_manifest","store_manifest")}
    require(data["pins"]==dict(**expected, **REPORTS, graph=lives.GRAPH,
                               calibration=CALIBRATION_SHA256,design=digest(ROOT/"PATTERN_LIVES_DESIGN.md")),
            "Wrong study inputs")
    for name, pin in REPORTS.items():
        require(digest(ROOT/name)==pin, "Changed source "+name)
    entries = data["lives"]
    graph = {t["context"]+"/"+t["pattern_id"]: t for t in source["timelines"] if t["context"].startswith("evolution:")}
    require(len(entries)==28 and {e["key"] for e in entries}==set(graph), "Incomplete set of biographies")
    require(len(data["members"])==132 and set(data["members"])=={k for e in entries for k in e["members"]},
            "Incomplete constituents")
    require(data["sizes"]["Global"]==[[1290,299],[1393,320],[1414,253],[2474,629],[1702,352]],
            "Wrong primary cohorts")
    for e in entries:
        require(set(e["members"])==set(source["patterns"][e["id"]]), "Definition mismatch")
        verify_entry(e,graph,data)
        e["composition"] = lives.active_membership(e["periods"])
        e["search"] = {}
    by_run = defaultdict(dict)
    with gzip.open(ledger,"rt") as stream:
        for scope in lives.SCOPES:
            for mode in lives.MODES:
                for r in range(lives.SHUFFLES+1):
                    for e in entries:
                        if e["scope"] != scope:
                            continue
                        row = json.loads(next(stream))
                        require((row["id"],row["mode"],row["control"])==(e["id"],mode,r),"Wrong trial order")
                        check_search(row,len(e["members"]))
                        by_run[mode,r][e["id"]] = row
        require(not stream.readline(),"Unexpected trials")
    result = {k:v for k,v in data.items() if k not in ("members","lives")}
    result.update(observations_sha256=digest(folder/"observations.json"),definitions=len(entries),
                  constituents=len(data["members"]),profiles=sum(len(x) for x in by_run.values()),
                  panels=sum(len(lives.panels(len(e["members"]))) for e in entries))
    result["searches"] = {}
    for mode in lives.MODES:
        summaries = [summarize(entries,by_run[mode,r]) for r in range(lives.SHUFFLES+1)]
        result["searches"][mode] = dict(actual=summaries[0], controls=summaries[1:])
        for e in entries:
            pid=e["id"]
            e["search"][mode] = detail(by_run[mode,0][pid], [lives.describe(by_run[mode,r][pid])
                                                           for r in range(1,lives.SHUFFLES+1)])
    for e in entries:
        for p in e["periods"]:
            p["dates"] = bounds(p.pop("date_counts"))
            p["null"] = bounds(p.pop("shuffled"))
    output = dict(lives=entries, members=data["members"], sizes=data["sizes"])
    result["biographies_sha256"] = sha256(canonical_json(output).encode()).hexdigest()
    return result,output


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--history",type=Path,required=True)
    parser.add_argument("--write",type=Path)
    parser.add_argument("--data",type=Path)
    args = parser.parse_args()
    result, output = recount(args.folder,args.history)
    raw = (canonical_json(result)+"\n").encode()
    if args.write:
        with args.write.open("xb") as f:
            f.write(raw)
    else:
        require(raw==(ROOT/"pattern_lives.json").read_bytes()==(args.folder/"summary.json").read_bytes(),
                "Changed summary")
        page = (ROOT/"pattern_lives.html").read_text()
        require(('<script id="evidence" type="application/json">'+canonical_json(output)+'</script>') in page,
                "Viewer data mismatch")
    if args.data:
        with args.data.open("x") as f:
            f.write(canonical_json(output))
    print(result["definitions"],"biographies,",result["profiles"],"searches,",sha256(raw).hexdigest())
