"""Check the frozen design, summary counts and an independent scalar reconstruction."""
import argparse
from collections import Counter, defaultdict
from itertools import groupby
from math import exp, log
from pathlib import Path

from decision import decisions
from sources import (COLLECTION, EVIDENCE, N_OUT, N_TEST, N_TRAIN, PINS, ROOT, TEST,
                     TRAIN, checked, dependencies, digest, read, read_plan, require)
from study_io import load


def count(r,*keys):
    return sum(int(r[k]) for k in keys)


def compact():
    dependencies()
    for line in (ROOT/'checksums.sha256').read_text().splitlines():
        sha, path = line.split(maxsplit=1)
        require(digest(ROOT/path)==sha, path)
    tables = {p.stem:read(p) for p in EVIDENCE.glob('*.tsv')}
    sel, = tables['selection']
    n = count(sel,'single','grand','paired','both')
    files = {r['file']:int(r['rows']) for r in tables['archives']}
    require(files == {'cases.tsv.gz':n,'train.tsv.gz':len(TRAIN)*N_TRAIN*8*(N_OUT+3),
                      'test.tsv.gz':len(TEST)*N_TEST*8*(N_OUT+3),'historical.tsv.gz':54584},
            'Archive sizes')
    for kind in ('single','paired','grand','both'):
        require(sum(int(p[kind]) for p in tables['pools'] if p['admitted']=='1')==int(sel[kind]),
                'Cohort counts')
    for r in tables['retrieval']+tables['assignment']:
        n = int(r['cases'])
        if r['scope']=='all':
            require(r['cases']==sel[r['task']] and r['groups']==sel[r['task']+'_groups'], 'Plan')
        if 'mrr' in r:
            require(int(r['first'])<=int(r['supported'])<=n and 0<=float(r['mrr'])<=1, 'Ranks')
        else:
            require(count(r,'correct','reversed','tied','unsupported')==n, 'Assignments')
            if r['method']=='contacts':
                continue
            require(count(r,'own_only','other_only','neither','both')==2*n, 'Paired calls')
        require(int(r['site_absent'])<=int(r['site_n'])<=n and int(r['absent'])<=n, 'Outside counts')
    by_cell = defaultdict(list)
    for r in tables['simulation']:
        require(count(r,'neither','a_only','b_only','both')==int(r['trials']), 'Simulated calls')
        by_cell[r['condition'],r['method']].append(r)
    require(len(by_cell)==9*8, 'Missing simulation cells')
    for group in by_cell.values():
        total, = [r for r in group if r['population']=='all']
        subset = [r for r in group if r['population']!='all']
        require(len(subset)==4 and {r['population'] for r in subset}==set(TEST), 'Test populations')
        for col in list(total)[3:-1]:
            require(sum(int(r[col]) for r in subset)==int(total[col]), 'Population breakdown')
    for r in tables['discrimination']:
        require(count(r,'correct','reversed','tied','unsupported')==2*len(TEST)*N_TEST,
                'Distribution totals')
    require(decisions(tables)==tables['decisions'], 'Decision table')
    print('Verified multi-locus inputs, case counts, population totals and decisions.')
    return tables


def audit_plan(plan_path, release, roster_path):
    """Check selected paths directly against family rows and spans, independently of nomination."""
    from genetic_network.identity import Registry
    from evidence_io import rows
    identity = Registry(release, collection=COLLECTION)
    plan = read_plan(plan_path)
    roster = rows(checked(roster_path.read_bytes(), PINS['merged_45panel/panel.tsv']))
    ids = [r['genetic_id'] for r in roster]
    pins = {p['file']:p for p in read(release/'checksums.tsv')}
    def source(name):
        return checked((release/name).read_bytes(),pins[name])
    parents, close = set(),set()
    for r in rows(source('context/merged/relationships.tsv')):
        ab = {r['a'],r['b']}
        if r['relationship'] in ('parent_child','full_sibling'):
            close.add(frozenset(ab))
        if r['relationship']=='parent_child' and r['parent'] in ab:
            child, = ab - {r['parent']}
            parents.add((ids.index(child),ids.index(r['parent'])))
    import json
    edges = defaultdict(list)
    for line in source('context/merged/regional_intervals.jsonl').splitlines()[1:]:
        r = json.loads(line)
        edges[frozenset((r['a'],r['b']))].extend(r['intervals'])
    seen = set()
    for c in plan['cases']:
        t, h = c['targets'],c['hidden']
        require(not any((c['kind'],u) in seen for u in t), 'Repeated target')
        seen.update((c['kind'],u) for u in t)
        if c['kind']=='grand':
            paths = [(t[0],h[1]),(h[1],h[0])]
        else:
            paths = [(t[min(j,len(t)-1)],p) for j,p in enumerate(h)]
        require(set(paths)<=parents, 'Hidden pedigree')
        if c['kind']=='paired':
            require(roster[t[0]]['site'] and roster[t[0]]['site']==roster[t[1]]['site'], 'Site')
        loci = c['loci']
        require(len({z[0] for z in loci})==len(loci)==(8 if c['kind'] in ('paired','both') else 4),
                'Chromosome reuse')
        arms = defaultdict(set)
        for j,(chrom,start,donors) in enumerate(loci):
            parent = h[j//4]
            for u in donors:
                require(all(frozenset((ids[x],ids[u])) not in close for x in t), 'First degree')
                spans = edges[frozenset((ids[u],ids[parent]))]
                require(any(v['chrom']==chrom and float(v['start_cm'])<=start and
                            float(v['end_cm'])>=start+8 for v in spans), 'Unsupported window')
                arms[parent].add(u)
        roles = t+h+[u for arm in arms.values() for u in arm]+c['search']+plan['refs'][c['cohort']]
        identity.require_roles([(ids[u], roster[u]['master_id']) for u in roles])
    print('Checked each pedigree, candidate holdout and contributing interval against the release.')


def scalar(rows, a, b):
    """Polynomial coefficients count subsets by size without enumerating assignments."""
    if sum(int(r['supported']) for r in rows)<2:
        return None
    p = [1.,0.,0.,0.,0.]
    for row in rows:
        value = a+b*float(row['two'])
        ratio = exp(max(-8,min(8,value))) if int(row['supported']) else 1.
        for j in range(4,0,-1):
            p[j] += ratio*p[j-1]
    return log(sum(p[2:])/11) - log(.8+.05*p[1])


def recount(folder, tables):
    for r in tables['archives']:
        require([r]==read(folder/r['file'].split('.')[0]/'archives.tsv'), 'Archive index')
    def archived(name):
        return load(folder/name,name+'.tsv.gz')
    def cases(name):
        for case, records in groupby(archived(name),lambda r:r['case']):
            people = defaultdict(list)
            for r in records:
                people[int(r['row'])].append(r)
            yield case, people
    calibration, = [r for r in tables['calibration'] if r['local']=='two']
    a,b = map(float, (calibration['intercept'],calibration['slope']))
    cut, = [float(r['cutoff']) for r in tables['cutoffs'] if r['method']=='two']
    def arms(rows):
        return [scalar(rows[i:i+4],a,b) for i in range(0,len(rows),4)]
    def top(rows):
        values = arms(rows)
        return min(values) if None not in values else float('-inf')
    info = {r['case']:r for r in archived('cases')}
    total = defaultdict(Counter)
    for case,p in cases('historical'):
        kind = info[case]['kind']
        v = total[kind]
        v['cases']+=1
        if kind=='paired':
            # Read the children in reverse order, then restore their recorded identities.
            (u_a,u_b),(t_a,t_b) = arms(p[1]),arms(p[0])
            if None in (t_a,t_b,u_a,u_b):
                v['unsupported']+=1
            else:
                v['correct']+=int((t_a-t_b) > (u_a-u_b)+1e-10)
                v['reversed']+=int((t_a-t_b) < (u_a-u_b)-1e-10)
            v['absent']+=int(any(x is not None and x>cut for i in range(2,N_OUT+2) for x in arms(p[i])))
        else:
            rivals = [top(p[i]) for i in range(1,N_OUT+1)]
            v['first']+=int(top(p[0])>max(rivals) and sum(x>float('-inf') for x in rivals)>=N_OUT//2)
            v['nominated']+=int(top(p[0])>cut)
            v['absent']+=int(max(rivals)>cut)
    for r in tables['assignment']+tables['retrieval']:
        if r['method']=='two' and r['scope']=='all':
            require(all(int(r[k])==v for k,v in total[r['task']].items()), 'Historical totals')
    sims = Counter()
    for case,p in cases('test'):
        for name, bits in [('balanced','11001100'),('full','11111111'),('isolated','10001000'),
                           ('left','11110000'), ('right','00001111'), ('extra','11111000')]:
            sims[name] += int(top([p[int(flag)][i] for i,flag in enumerate(bits)])>cut)
    for r in tables['simulation']:
        if r['method']=='two' and r['population']=='all' and r['condition'] in sims:
            require(sims[r['condition']]==int(r['both']), 'Simulated intersection')
    print('Recounted two-copy assignments, first places, outside calls and simulated intersections.')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path)
    cli.add_argument('--inputs', nargs=3, type=Path, metavar=('PLAN','RELEASE','ROSTER'))
    args = cli.parse_args()
    records = compact()
    if args.archive:
        recount(args.archive,records)
    if args.inputs:
        audit_plan(*args.inputs)
