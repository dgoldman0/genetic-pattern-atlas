"""Select routes using only the pinned registry, intervals, and roster metadata."""
import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path

from sources import (COLLECTION, EVIDENCE, N_OUT, PINS, checked, dependencies,
                     plan_bytes, read, require, sha, write_tables)
from evidence_io import rows
from genetic_network.identity import Registry
from select_families import components


def key(*items):
    return sha('|'.join(map(str, items)).encode())


def windows(interval):
    """Half-open 8 cM intervals, on the 4 cM grid."""
    lo = 4*math.ceil(float(interval['start_cm'])/4)
    last = math.floor(float(interval['end_cm']))-8
    return [(int(interval['chrom']), x) for x in range(lo, last+1, 4)]


def allocate(options):
    """Choose four loci per arm, never reusing a chromosome. Break equal totals by coordinates."""
    empty = ((),)*len(options)
    best = {(0,)*len(options): (0, empty)}
    for chrom in sorted(set().union(*options)):
        previous = list(best.items())
        for sizes, (total, paths) in previous:
            for i, arm in enumerate(options):
                if sizes[i] == 4 or chrom not in arm:
                    continue
                choice = (chrom, *arm[chrom])
                count = total + len(choice[2])
                path = list(paths)
                path[i] += (choice,)
                new = tuple(map(len, path))
                if new not in best or (-count, tuple(path)) < (-best[new][0], best[new][1]):
                    best[new] = (count, tuple(path))
    return best.get((4,)*len(options))


class Cohort:
    def __init__(self, folder, path):
        self.identity = reg = Registry(folder, collection=COLLECTION)
        panel = reg.layer.panel
        require(panel.build == 'GRCh37', 'Genome build')
        pins = {r['file']: r for r in read(folder/'checksums.tsv')}

        def fetch(name):
            return checked((folder/name).read_bytes(), pins[name])

        self.roster = rows(checked(path.read_bytes(), PINS['merged_45panel/panel.tsv']))
        screened = reg.screen([(r['genetic_id'], r['master_id']) for r in self.roster])
        self.index = {r['genetic_id']: i for i in screened.indices for r in [self.roster[i]]
                      if r['role'] == 'PRIMARY' and panel.people[r['genetic_id']]['review'] == 'none'}
        self.membership = {u: set(panel.people[u]['source_networks']) for u in self.index}
        self.site = {u: self.roster[i]['site'].strip() for u, i in self.index.items()}
        self.parents, self.close = defaultdict(set), defaultdict(set)
        edges = {(link.a, link.b) for link in panel.links}
        for r in rows(fetch('context/merged/relationships.tsv')):
            require(r['release'] == reg.release, 'Wrong family graph')
            a, b = r['a'], r['b']
            if r['relationship'] not in ('parent_child', 'full_sibling'):
                continue
            edges.add((a, b))
            self.close[a].add(b)
            self.close[b].add(a)
            if r['relationship'] == 'parent_child' and r['parent'] != 'unknown':
                p = r['parent']
                require(p in (a, b), 'Parent endpoint')
                self.parents[b if p == a else a].add(p)
        self.graph = defaultdict(lambda: defaultdict(set))
        self.neighbors = defaultdict(set)
        self.linked = defaultdict(set)
        for link in panel.links:
            if panel.link_maps[link] == 'grch37_1240k_std':
                self.linked[link.a,link.b].add(link.span.chrom)
                self.linked[link.b,link.a].add(link.span.chrom)
        header, *regions = map(json.loads, fetch('context/merged/regional_intervals.jsonl').splitlines())
        require(header['release'] == reg.release, 'Wrong regional graph')
        for r in regions:
            require(r['map_id'] == 'grch37_1240k_std', 'Map')
            a, b = r['a'], r['b']
            edges.add((a, b))
            if a not in self.index or b not in self.index:
                continue
            for p, q in ((a,b), (b,a)):
                self.neighbors[p].add(q)
                if p in self.close:
                    for interval in r['intervals']:
                        for locus in windows(interval):
                            self.graph[p][locus].add(q)
        self.groups = components(edges)
        self.population = defaultdict(set)
        for x, nets in self.membership.items():
            for net in nets:
                self.population[net].add(x)
        self.census = dict(people=len(reg.masters), held=len(reg.held), retired=len(reg.dropped),
                           roster=len(self.roster), screened=len(screened.indices), eligible=len(self.index),
                           directed_children=sum(bool(self.parents[t]) for t in self.index),
                           two_parents=sum(len(self.parents[t]) == 2 for t in self.index))

    def group(self, u):
        return self.groups.get(u, u)

    def options(self, t, parent, network, extra=frozenset()):
        blocked = {t} | self.close[t] | self.parents[t] | extra
        for q in self.parents[t] - {parent}:
            blocked.update(self.close[q])
        result = {}
        for (chrom, pos), people in self.graph[parent].items():
            use = sorted((people - blocked) & self.population[network])[:4]
            if len(use) >= 2 and (chrom not in result or
                                  (-len(use), pos) < (-len(result[chrom][1]), result[chrom][0])):
                result[chrom] = (pos, tuple(use))
        return result

    def proposals(self):
        singles, doubles, grand, routes = {}, {}, {}, defaultdict(list)
        for t in sorted(self.index):
            for net in sorted(self.membership[t]):
                for via in sorted(self.parents[t] & self.population[net]):
                    for p in sorted(self.parents[via] & self.population[net]):
                        if p == t or p in self.close[t]:
                            continue
                        pair = allocate([self.options(t, p, net)])
                        if pair:
                            count, paths = pair
                            grand[t] = max(grand.get(t, ()), (count, len(self.population[net]),
                                                              net, p, via, paths))
                possible = []
                for p in sorted(self.parents[t] & self.population[net]):
                    opt = self.options(t, p, net)
                    if len(opt) < 4:
                        continue
                    possible.append(p)
                    routes[net, self.site[t]].append((t, p))
                    count, paths = allocate([opt])
                    singles[t] = max(singles.get(t, ()), (count, len(self.population[net]), net, p, paths))
                if len(possible) == 2:
                    a, b = possible
                    pair = allocate([self.options(t, p, net, self.neighbors[q])
                                     for p, q in [(a, b), (b, a)]])
                    if pair:
                        count, paths = pair
                        doubles[t] = max(doubles.get(t, ()), (count, len(self.population[net]),
                                                               net, a, b, paths))
        out = [(kind, net, (t,), tuple(middle), paths)
               for kind, choices in [('single', singles), ('grand', grand), ('both', doubles)]
               for t, (_, _, net, *middle, paths) in sorted(choices.items())]
        # One disjoint pair per child in this separate same-site task.
        paired = set()
        for (net, site), pool in sorted(routes.items()):
            if not site or site.lower() in ('.', '..', 'na', 'unknown'):
                continue
            for (t, a), (u, b) in combinations(sorted(pool, key=lambda z: key(net, *z)), 2):
                if t in paired or u in paired or len({t,a,u,b}) != 4:
                    continue
                if {u,b} & (self.close[t] | self.close[a]):
                    continue
                pair = allocate([self.options(x, p, net, self.neighbors[q] | {y, q} |
                                              self.parents[y] | self.close[y])
                                 for x, p, y, q in [(t,a,u,b), (u,b,t,a)]])
                if pair:
                    paired.update([t,u])
                    out.append(('paired', net, (t,u), (a,b), pair[1]))
        return out

    def build(self):
        raw = self.proposals()
        touched = {self.group(t) for _, _, ts, _, _ in raw for t in ts}
        outside = {u for u in self.index if self.group(u) not in touched}
        role = {u: int(key('pool', self.group(u)), 16) % 2 for u in outside}
        refs, search, sizes = {}, {}, []
        for net in sorted({z[1] for z in raw}):
            others = self.population[net] & outside
            ref = sorted(u for u in others if not role[u])
            candidates = sorted(others - set(ref))
            keep = len(ref) >= 40 and len(candidates) >= N_OUT
            if keep:
                refs[net] = ref
                search[net] = candidates
            sizes.append(dict(cohort=net, reference=len(ref), outside=len(candidates), admitted=int(keep),
                              **{k:sum(x[0]==k and x[1]==net for x in raw)
                                 for k in ('single','grand','paired','both')}))
        hist = set().union(*refs.values(), *search.values())
        occupied = {self.group(u) for u in hist}
        masks = [sorted(u for u in outside if self.group(u) not in occupied and role[u] == value)
                 for value in (0,1)]
        self.identity.check_splits([u for u in self.index if self.group(u) in touched],
                                   set().union(*refs.values()), set().union(*search.values()), *masks)
        cases = []
        group_edges = []
        for kind, net, children, parents, paths in raw:
            if net not in refs:
                continue
            people = set(children) | set(parents)
            chroms = set()
            loci = []
            arms = []
            for path in paths:
                donors = {x for _, _, who in path for x in who}
                arms.append(donors)
                require(not donors & people, 'Reused participant across roles or routes')
                people.update(donors)
                for chrom, pos, who in path:
                    require(chrom not in chroms and 1 <= chrom <= 22, 'Duplicate chromosome')
                    chroms.add(chrom)
                    loci.append([chrom, pos, [self.index[x] for x in who]])
            self.identity.require_roles([(u,self.identity.masters[u]) for u in sorted(people)])
            require(all(self.group(u) in touched for u in people), 'Unknown component')
            pool = sorted(search[net], key=lambda u: key(kind, *children, u))
            site = self.site[children[0]]
            peers = [u for u in pool if site and site.lower() not in ('.','..','na','unknown')
                     and self.site[u] == site][:N_OUT]
            chosen = pool[:N_OUT] + [u for u in peers if u not in pool[:N_OUT]]
            group_edges.append((self.group(children[0]),self.group(children[-1])))
            contacts = [[sum(bool(self.linked[t,u] - chroms) for u in arm)
                         for arm in arms] for t in children]
            cases.append(dict(kind=kind, cohort=net, loci=loci,
                              contacts=contacts,
                              targets=[self.index[t] for t in children],
                              hidden=[self.index[p] for p in parents],
                              search=[self.index[u] for u in chosen],
                              site=[chosen.index(u) for u in peers],
                              unlinked=int(all(not (self.neighbors[t] & (people-set(parents)-set(children)))
                                               for t in children)),
                              minus=int(any('minus' in self.roster[self.index[u]]['udg'] for u in people)),
                              distinct=len(people)-len(children)-len(parents)))
        stats = self.census.copy()
        for task in ('single','grand','paired','both'):
            sample = [(c,g) for c,g in zip(cases, group_edges) if c['kind']==task]
            labels = components([g for c,g in sample])
            groups = sorted(set(labels.values()))
            for case, (a, b) in sample:
                case['group'] = groups.index(labels[a])
            stats.update({task+'_offered':sum(z[0]==task for z in raw), task:len(sample),
                          task+'_groups':len(groups),
                          task+'_outside':sum(c['cohort']!='carpathian_migration' for c,_ in sample),
                          task+'_site':sum(bool(c['site']) for c,_ in sample)})
        plan = dict(collection=COLLECTION, graph=self.identity.release, cases=cases,
                    refs={net:[self.index[u] for u in us] for net,us in refs.items()},
                    masks=[[self.index[u] for u in mask] for mask in masks])
        data = plan_bytes(plan)
        stats.update(train_masks=len(masks[0]), test_masks=len(masks[1]),
                     bytes=len(data), sha256=sha(data))
        return data, dict(selection=[stats], pools=sizes)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('release','roster','output'):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    dependencies()
    data, tables = Cohort(args.release, args.roster).build()
    if (EVIDENCE/'selection.tsv').exists():
        write_tables(tables)
    write_tables(tables, args.output)
    (args.output/'plan.json').write_bytes(data)
    print(tables['selection'][0])
