"""Choose regions without reading the marker array or consulting retrieval performance."""
import argparse
from collections import defaultdict
from decimal import Decimal
import gzip
from itertools import combinations
import json
from pathlib import Path
from zipfile import ZipFile

from records import checked, require, rows, table

RELEASE = "81238c086aa9522981d22c516322e27394250057fdc1b8e86fb78487de1954c4"
GRAPH = "e803bdf9644274d16a109849260504f31a18c6b50e0cb38da8bd5a0b7d2cd1e9"
QUESTIONS = "d5467fcfa9972c92ffb8383a2d9482949565e9d429ab51dfa72b890bdb9a981a"
MAP = "grch37_1240k_std"


def key(item):
    return tuple(sorted((item["a"], item["b"])))


def read_sources(folder, bundle):
    manifest = checked((folder / "checksums.tsv").read_bytes(), RELEASE, "release")
    files = {r["file"]: r for r in rows(manifest)}

    def source(name):
        data = (folder / name).read_bytes()
        require(len(data) == int(files[name]["bytes"]), name)
        return checked(data, files[name]["sha256"], name)

    graph = checked(source("merged.jsonl"), GRAPH, "graph")
    people, links = {}, defaultdict(list)
    for line in graph.splitlines():
        item = json.loads(line)
        if item["kind"] == "person":
            people[item["id"]] = item
        if item["kind"] == "link" and item.get("map_id") == MAP:
            links[key(item)].append(item)

    with ZipFile(bundle) as z:
        raw = z.read("tracking/evidence/blind/ranks.tsv.gz")
    # The original question index is the position of the sorted standard-map pair.
    cohort = {}
    for row in rows(gzip.decompress(checked(raw, QUESTIONS, "blind questions"))):
        j = int(row["question"])
        require(cohort.setdefault(j, row["cohort"]) == row["cohort"], "Mixed cohorts")
    ordered = sorted(links)
    require(len(ordered) == 3636 and len(cohort) == 2653, "Question count")
    original = {ordered[j]: cohort[j] for j in cohort}

    context = "context/merged/"
    header, *records = map(json.loads, source(context + "regional_intervals.jsonl").splitlines())
    require(header["release"] == GRAPH and header["build"] == "GRCh37", "Registry mismatch")
    checked(source(context + "validation.jsonl"), header["validation_sha256"], "validation")
    require(len(records) == len({key(r) for r in records}) == 3369, "Candidate pairs")
    edges, owners = {}, {}
    for r in records:
        pair = key(r)
        if pair not in original:
            continue
        link, = links[pair]
        require(link["span"] == r["selected"]["span"] and link["ref"] == r["ref"]
                and r["map_id"] == MAP, "Selected interval mismatch")
        edges[pair] = r
        for person in pair:
            require(owners.setdefault(person, original[pair]) == original[pair], "Cohort change")
    require(len(edges) == 2578, "Missing pairs")
    relationships = rows(source(context + "relationships.tsv"))
    holds = {p[k] for p in map(json.loads, source(context + "pedigrees.jsonl").splitlines())
             if p.get("evidence") == "hold" for k in ("a", "b")}
    return people, edges, owners, relationships, holds


def groups(edges, size):
    """All pairs are sorted. Common outgoing neighbors extend a clique once."""
    later = defaultdict(set)
    for a, b in edges:
        later[a].add(b)

    def extend(group, remaining):
        if len(group) == size:
            yield group
        else:
            for u in sorted(remaining):
                yield from extend(group + (u,), remaining & later[u])

    yield from extend((), {v for pair in edges for v in pair})


def intervals(row, selected):
    if selected:
        c, _, _, left, right = row["selected"]["span"]
        yield c, Decimal(left), Decimal(right)
    else:
        for v in row["intervals"]:
            yield v["chrom"], Decimal(v["start_cm"]), Decimal(v["end_cm"])


def overlaps(edges, selected, size):
    spans = {}
    for pair, row in edges.items():
        spans[pair] = defaultdict(list)
        for c, left, right in intervals(row, selected):
            spans[pair][c].append((left, right))
    result = {}
    for group in groups(edges, size):
        pairs = combinations(group, 2)
        shared = list(intervals(edges[next(pairs)], selected))
        for pair in pairs:
            shared = [(c, max(a, u), min(b, v)) for c, a, b in shared
                      for u, v in spans[pair].get(c, ()) if min(b, v) - max(a, u) >= 8]
            if not shared:
                break
        if shared:
            result[group] = shared
    return result


def components(edges):
    graph = defaultdict(set)
    for a, b in edges:
        graph[a].add(b)
        graph[b].add(a)
    label = {}
    for v in sorted(graph):
        if v not in label:
            todo = [v]
            label[v] = v
            while todo:
                for u in graph[todo.pop()]:
                    if u not in label:
                        label[u] = v
                        todo.append(u)
    return label


def choose(people, edges, owners, relationships, holds):
    direct, parents, children = defaultdict(set), defaultdict(set), defaultdict(set)
    close = set()
    for r in relationships:
        a, b = key(r)
        if r["relationship"] in ("parent_child", "full_sibling"):
            direct[a].add(b)
            direct[b].add(a)
            close.add((a, b))
        if r["relationship"] == "parent_child" and r["parent"] != "unknown":
            p = r["parent"]
            require(p in (a, b), "Parent direction")
            child = b if p == a else a
            children[p].add(child)
            parents[child].add(p)

    family = components(close)
    cluster = components(close.union(edges))
    eligible = {u for u, r in people.items()
                if not r["reserved"] and u not in holds and r["review"] == "none"}
    inventory = []
    for size in (3, 4):
        for selected in (True, False):
            matches = overlaps(edges, selected, size)
            usable = {t: xs for t, xs in matches.items() if eligible.issuperset(t)}
            inventory.append(dict(people=size, source="selected" if selected else "expanded",
                                  groups_8cm=len(matches), eligible_8cm=len(usable),
                                  eligible_24cm=sum(any(b-a >= 24 for _, a, b in xs)
                                                    for xs in usable.values())))
            if size == 3 and not selected:
                triples = usable

    choices = defaultdict(list)
    for triple, spans in triples.items():
        for parent in triple:
            a, b = sorted(set(triple) - {parent})
            for child in children[parent] & eligible:
                if child in triple or len(parents[child].intersection(triple)) != 1:
                    continue
                other = parents[child] - {parent}
                if any({a, b} & direct[v] for v in other | {child}):
                    continue
                for chrom, left, right in spans:
                    if right-left >= 24:
                        choices[child].append((left-right, chrom, left, parent, a, b))

    cases = []
    for child, options in sorted(choices.items()):
        neg_width, chrom, start, parent, a, b = min(options)
        ids = [[u, people[u]["master_id"]] for u in (child, parent, a, b)]
        require(len({i[1] for i in ids}) == 4 and all(i[1] for i in ids), "Duplicate person")
        cases.append(dict(ids=ids, cohort=owners[parent], chrom=chrom,
                          midpoint=str(start-neg_width/2), family=family[child], group=cluster[child]))
    remove = {r["group"] for r in cases}
    excluded = sorted({people[u]["master_id"] for u, v in cluster.items() if v in remove})
    require(len(cases) == 131 and len(excluded) == 659, "Preliminary roster")
    return dict(release=RELEASE, questions=QUESTIONS, cases=cases, excluded=excluded), inventory


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("release", type=Path)
    cli.add_argument("bundle", type=Path)
    cli.add_argument("out", type=Path)
    args = cli.parse_args()
    plan, inventory = choose(*read_sources(args.release, args.bundle))
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "plan.json").write_text(json.dumps(plan, sort_keys=True) + "\n")
    (args.out / "intervals.tsv").write_bytes(table(inventory))


if __name__ == "__main__":
    main()
