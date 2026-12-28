"""Freeze sibling groups and disjoint reference and missingness pools using metadata only."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys

from genetic_network.identity import Registry

from evidence_io import ROOT, checked, pins, rows, sha, table


def components(edges):
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    labels = {}
    for root in sorted(adj):
        if root in labels:
            continue
        work = [root]
        labels[root] = root
        while work:
            for u in adj[work.pop()]:
                if u not in labels:
                    labels[u] = root
                    work.append(u)
    return labels


def select(release, raw):
    identity = Registry(release, collection=next(p['sha256'] for name, p in pins().items()
                                                 if name.endswith('/checksums.tsv')))
    people = identity.layer.panel.people
    manifest = {r['file']: r for r in rows((release / 'checksums.tsv').read_bytes())}

    def read(name):
        return checked((release / name).read_bytes(), manifest[name])

    kin = rows(read('context/merged/relationships.tsv'))
    header, *regions = map(json.loads, read('context/merged/regional_intervals.jsonl').splitlines())
    if header['release'] != identity.release:
        raise ValueError('Regional graph mismatch')
    roster = rows(checked(raw, pins()['merged_45panel/panel.tsv']))
    screened = identity.screen([(r['genetic_id'], r['master_id']) for r in roster])
    index = {roster[i]['genetic_id']: i for i in screened.indices if roster[i]['role'] == 'PRIMARY'}
    networks = {u: set(people[u]['source_networks']) for u in index if people[u]['review'] == 'none'}
    edges = {(r['a'], r['b']) for r in kin if r['relationship'] in ('parent_child', 'full_sibling')}
    edges.update((r['a'], r['b']) for r in regions if r['map_id'] == 'grch37_1240k_std')
    group = components(edges)
    sib = {tuple(sorted((r['a'], r['b']))) for r in kin if r['relationship'] == 'full_sibling'
           and r['a'] in networks and r['b'] in networks}
    families = defaultdict(list)
    for u, label in components(sib).items():
        families[label].append(u)
    selected = []
    for label in sorted(families):
        for triple in combinations(sorted(families[label]), 3):
            shared = set.intersection(*(networks[u] for u in triple))
            if shared and all(p in sib for p in combinations(triple, 2)):
                selected.append((triple, min(shared)))
                break
    selected_groups = sorted({group[t[0]] for t, _ in selected})
    cohorts = sorted({c for _, c in selected})
    outside = [u for u in sorted(networks) if group.get(u, u) not in selected_groups]
    reference = {c: sorted(index[u] for u in outside if c in networks[u]) for c in cohorts}
    ref_groups = {group.get(u, u) for u in outside if networks[u].intersection(cohorts)}
    masks = [u for u in outside if group.get(u, u) not in ref_groups]
    roles = [u for t, _ in selected for u in t]
    identity.require_roles([(u, identity.masters[u]) for u in roles])
    identity.check_splits(roles, [u for u in outside if networks[u].intersection(cohorts)], masks)
    cases = [dict(family=i, cohort=c, component=selected_groups.index(group[t[0]]),
                  order=[index[u] for u in t]) for i, (t, c) in enumerate(selected)]
    plan = dict(roster=sha(raw), release=identity.release, collection=identity.collection,
                cases=cases, refs=reference, masks=[index[u] for u in masks])
    census = dict(eligible=len(networks), sib_groups=len(families),
                  groups_of_three_or_more=sum(len(v) >= 3 for v in families.values()),
                  trios=len(cases), components=len(selected_groups), cohorts=len(cohorts),
                  outside=sum(c != 'carpathian_migration' for _, c in selected), masks=len(masks))
    return plan, census


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('release', type=Path)
    cli.add_argument('roster', help='panel.tsv or - for standard input')
    cli.add_argument('out', type=Path)
    args = cli.parse_args()
    raw = sys.stdin.buffer.read() if args.roster == '-' else Path(args.roster).read_bytes()
    plan, counts = select(args.release, raw)
    data = (json.dumps(plan, sort_keys=True) + '\n').encode()
    record = table([dict(counts, plan_bytes=len(data), plan_sha256=sha(data))])
    pin = ROOT / 'evidence/selection.tsv'
    if pin.exists() and record != pin.read_bytes():
        raise ValueError('Selection changed')
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / 'plan.json').write_bytes(data)
    (args.out / 'selection.tsv').write_bytes(record)
    print(record.decode(), end='')
