"""Exploratory description of the discovery graph, without replication observations."""
import argparse
from collections import Counter,defaultdict
import multiprocessing as mp
from pathlib import Path
import numpy as np
from measure import discovery, nominations, seal
from records_io import CONTROLS, METHODS, REPEATS, ROOT, ledger, require, table
from catalog import construct
from scan import counts, support, permute, strata

STATE = {}


def describe(candidates):
    branches = defaultdict(list)
    partners = Counter()
    for r in candidates:
        y = r['method'],r['y'],r['pos']
        branches[r['method'],r['x'],r['start']].append((y,r['group']))
        partners[y]+=1
    pairs = Counter()
    same = 0
    for rows in branches.values():
        if len(rows)==2:
            pairs[tuple(sorted(y for y,g in rows))]+=1
            same += rows[0][1]==rows[1][1]
    return dict(partners=len(partners),most=max(partners.values(),default=0),
                paired=sum(pairs.values()),same=same,
                shared_pairs=sum(n*(n-1)//2 for n in pairs.values()))


def shuffled(job):
    c,i = job
    rng = np.random.default_rng([93003,CONTROLS.index(c),i])
    order = permute(rng,STATE[c])
    proposals,_ = nominations(STATE['mat'],order)
    return dict(control=c,rep=i,**describe(proposals))


def diagnosis(mat,meta):
    rows = []
    for name in METHODS:
        matrix = mat['discovery'][name]
        y,n = counts(matrix,np.arange(len(meta['discovery'])))
        smallest,total = n.min(2),n.sum(2)
        any_y,other = y.sum(2),(n-y).sum(2)
        criteria = [smallest>=12-1e-8,total>=80-1e-8,any_y>=10-1e-8,other>=10-1e-8]
        for test,value,ok in zip(('smallest_cell','combined','presence','absence'),
                                 (smallest,total,any_y,other),criteria):
            rows.append(dict(method=name,criterion=test,n=value.size,pass_alone=int(ok.sum()),
                             pass_all=int(support(y,n).sum()),median=f'{np.median(value):.6f}',
                             maximum=f'{value.max():.6f}'))
    return rows


def review(args):
    mat,meta,stats,catalog = construct(args.panel,args.plan,False)
    frozen = discovery(mat,meta,stats,catalog)
    require(table(seal(frozen))==(ROOT/'seal.tsv').read_bytes(),'Discovery inputs changed')
    rows = diagnosis(mat,meta)
    STATE.update(mat=mat)
    for c in CONTROLS:
        STATE[c] = strata(meta['discovery'],c)
    jobs = [(c,i) for c in CONTROLS for i in range(REPEATS)]
    graph = [dict(control='actual',rep=-1,**describe(frozen['proposals']))]
    with mp.get_context('fork').Pool(args.workers) as workers:
        graph.extend(workers.map(shuffled,jobs))
    ledger(args.output,dict(support=rows,network=graph))
    print(table(rows).decode(),graph[0],flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('panel','plan','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--workers',type=int,default=4)
    review(parser.parse_args())
