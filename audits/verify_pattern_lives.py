"""Recount the empirical biographies from the pinned graph and aggregate evidence."""
from __future__ import annotations

import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from statistics import median

from pattern_atlas import canonical_json
from pattern_atlas.research import lives
from pattern_atlas.research.history import REPORTS
from pattern_atlas.research.overlap import CALIBRATION_SHA256

ROOT = Path(__file__).resolve().parent


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def require(value, reason):
    if not value:
        raise ValueError(reason)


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


def cooccurrence(output, result, filename):
    """Keep the later pair-level description separate from the primary search."""
    design = digest(ROOT/"PATTERN_LIVES_COUNTS.md")
    lookup = lives.read_pairs(output["lives"], filename.read_bytes(), result["observations_sha256"], design)
    result["pair_counts"] = dict(design=design, sha256=digest(filename), modes={})
    for mode in lives.MODES:
        distinct = {}
        all_links = []
        for e in output["lives"]:
            cells = lookup[e["id"]]
            keys = list(combinations(range(len(e["members"])),2))
            measured = e["search"][mode]
            counts = []
            for pair in measured["repeated"]:
                ix = keys.index(pair)
                records = [x[ix] for x in cells]
                counts.append(records)
                passing = [t for t,edges in enumerate(measured["passed"]) if list(pair) in edges]
                key = (e["scope"],*(e["members"][i] for i in pair))
                evidence = tuple(records[t] for t in passing)
                require(distinct.setdefault(key,(passing,evidence))==(passing,evidence), "Unequal reused links")
                all_links.append(evidence)
            measured["families_by_link"] = counts
        def totals(links):
            hits = [sum(x[1]>0 for x in rows) for rows in links]
            return dict(n=len(hits), none=hits.count(0), once=hits.count(1), several=sum(n>=2 for n in hits),
                        observed_minor_several=sum(sum(x[2]>0 for x in rows)>=2 for rows in links))
        result["pair_counts"]["modes"][mode] = dict(occurrences=totals(all_links),
                                                    distinct=totals([row[1] for row in distinct.values()]))


def compare_support(entries, members, by_run):
    """Descriptive cross-tabulation after scoring. Count each pair once per scope."""
    modes = ("raw", "adjusted")
    eligible = {mode: {} for mode in modes}
    for entry in entries:
        for mode in modes:
            row = by_run[mode, 0][entry["id"]]
            repeated = set(lives.repeated(row["passed"]))
            for pair in lives.repeated(row["tested"]):
                key = (entry["scope"], *(entry["members"][i] for i in pair))
                result = pair in repeated
                require(eligible[mode].setdefault(key, result) == result, "Inconsistent shared pair")
    totals = {}
    for key in sorted(set(eligible["raw"]) | set(eligible["adjusted"])):
        kinds = sum(members[m]["tier"] == "rare_pair" for m in key[1:])
        states = ["recurred" if eligible[m].get(key) else
                  "below" if key in eligible[m] else "unsupported" for m in modes]
        column = "/".join(states)
        counts = totals.setdefault(column, [0, 0, 0])
        counts[kinds] += 1
    return totals


def recount(folder, history, *, compare=False):
    require(digest(history/"graph.json")==lives.GRAPH, "Wrong graph")
    source = json.loads((history/"graph.json").read_bytes())
    reference = json.loads((ROOT/"concordance.json").read_bytes())["pins"]
    data = json.loads((folder/"observations.json").read_bytes())
    ledger = folder/"networks.jsonl.gz"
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
        lives.verify_entry(e,graph,data)
        e["composition"] = lives.active_membership(e["periods"])
        e["search"] = {}
    by_run = lives.read_networks(data, ledger.read_bytes())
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
    result["primary_sha256"] = sha256((canonical_json(result)+"\n").encode()).hexdigest()
    cooccurrence(output,result,folder/"pairs.json.gz")
    result["biographies_sha256"] = sha256(canonical_json(output).encode()).hexdigest()
    if compare:
        print("Unadjusted/adjusted results by number of rare clusters (0, 1, 2)")
        print(canonical_json(compare_support(entries, data["members"], by_run)))
    return result,output


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder",type=Path)
    parser.add_argument("--history",type=Path,required=True)
    parser.add_argument("--write",type=Path)
    parser.add_argument("--data",type=Path)
    parser.add_argument("--compare", action="store_true", help="Also compare testability and recurrence by scope")
    args = parser.parse_args()
    result, output = recount(args.folder,args.history,compare=args.compare)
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
