"""Blind chromosome retrieval with the pinned Discovery locus inventory."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import json

from genetic_network.loci import Panel, report

PANEL = "e803bdf9644274d16a109849260504f31a18c6b50e0cb38da8bd5a0b7d2cd1e9"


def top_ten(scores, label):
    if label not in scores:
        return 0.
    threshold = scores[label]
    higher = sum(x > threshold for x in scores.values())
    ties = sum(x == threshold for x in scores.values())
    return max(0., min(1., (10-higher) / ties))


def retrieve(edges):
    """Discard the entire focal chromosome. No pairs from other map systems enter."""
    all_pairs = defaultdict(set)
    for chrom, a, b in edges:
        all_pairs[tuple(sorted((a, b)))].add(chrom)
    for chrom in sorted({c for c, _, _ in edges}):
        graph = defaultdict(dict)
        for (a, b), chroms in all_pairs.items():
            count = len(chroms - {chrom})
            if count:
                graph[a][b] = graph[b][a] = count
        for a, b in sorted((a, b) for c, a, b in edges if c == chrom):
            for x, y in ((a, b), (b, a)):
                direct = graph[x]
                paths = Counter(v for z in direct for v in graph[z] if v != x)
                scores = {v: (direct.get(v, 0), paths[v]) for v in direct.keys() | paths.keys()}
                # Remove x-y everywhere, including paths to competitors through y.
                hidden = Counter(v for z in direct if z != y for v in graph[z] if v != x)
                yield (x, y, bool(direct.get(y)), bool(paths[y]), top_ten(scores, y),
                       top_ten(hidden, y))


def run(path, output):
    if sha256(path.read_bytes()).hexdigest() != PANEL:
        raise ValueError("Expected the pinned public panel")
    tables = report(Panel.read(path), max_size=4)
    edges = defaultdict(set)
    loci = Counter()
    for row in tables["loci"][0]:
        if row["basis"] != "measured":
            continue
        source = row["source"]
        loci[source, row["size"]] += 1
        if row["size"] == 2:
            a, b, _ = json.loads(row["references"])[0]
            edges[source].add((row["chrom"], a, b))
    results = []
    for source, links in sorted(edges.items()):
        rows = list(retrieve(links))
        for subset in ("all", "recurring", "single"):
            keep = [r for r in rows if subset == "all" or r[2] == (subset == "recurring")]
            results.append(dict(map=source, subset=subset, pair_loci=loci[source, 2],
                triple_loci=loci[source, 3], quartet_loci=loci[source, 4],
                pairs=len({tuple(sorted(r[:2])) for r in keep}),
                directed=len(keep), direct=sum(r[2] for r in keep), common=sum(r[3] for r in keep),
                reachable=sum(r[2] or r[3] for r in keep),
                top_ten=round(sum(r[4] for r in keep), 6),
                indirect_only=round(sum(r[5] for r in keep), 6)))
    with output.open("x", newline="") as stream:
        w = csv.DictWriter(stream, list(results[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("panel", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.panel, args.output)
