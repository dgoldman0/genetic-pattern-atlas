"""Seal nominations on discovery sites, then test on separate sites and rerun all controls."""
import argparse
import multiprocessing as mp
from pathlib import Path

import numpy as np

from records_io import (CONTROLS, METHODS, REPEATS, digest, ledger, read, require,
                        sha, table)
from catalog import construct
from scan import select, confirm, strata, permute

STATE = {}


def nominations(mat,order):
    results,counts = [],[]
    for method in METHODS:
        rows,info = select(mat['discovery'][method],order,method)
        results.extend(rows)
        counts.append(info)
    return results,counts


def verify(mat,proposals,order):
    return [r for method in METHODS for r in confirm(mat['replication'][method],order,
            [p for p in proposals if p['method']==method])]


def discovery(mat,meta,stats,catalog):
    rows,counts = nominations(mat,np.arange(len(meta['discovery'])))
    require(rows,'No discovery comparison reached the support minimum')
    return dict(proposals=rows,inventory=counts,catalog=catalog,coverage=stats[:3])


def seal(tables):
    return [dict(file=k+'.tsv',bytes=len(table(v)),sha256=sha(table(v))) for k,v in tables.items()]


def lock(args):
    tables = discovery(*construct(args.panel,args.plan,False))
    args.output.mkdir(parents=True,exist_ok=False)
    for name,rows in tables.items():
        (args.output/(name+'.tsv')).write_bytes(table(rows))
    path = args.output/'seal.tsv'
    path.write_bytes(table(seal(tables)))
    print('Discovery seal',digest(path),flush=True)
    print(tables['inventory'],flush=True)


def control(task):
    c,i = task
    rng = np.random.default_rng([93003,CONTROLS.index(c),i])
    a,b = [permute(rng,STATE['groups'][r,c]) for r in ('discovery','replication')]
    mat = STATE['mat']
    rows,info = nominations(mat,a)
    scored = verify(mat,rows,b)
    top = lambda key:max([0.]+[float(r[key]) for r in scored])
    return dict(control=c,rep=i,discovery_moved=int((a!=np.arange(len(a))).sum()),
                replication_moved=int((b!=np.arange(len(b))).sum()),
                supported=sum(r['supported'] for r in info),selected=len(rows),
                tested=sum(r['valid'] for r in scored),joint=f"{top('joint'):.9f}",
                nonadditive=f"{top('nonadditive'):.9f}")


def check(args):
    frozen = args.frozen
    require(digest(frozen/'seal.tsv')==args.sha,'Wrong discovery seal')
    for pin in read(frozen/'seal.tsv'):
        require(digest(frozen/pin['file'])==pin['sha256'],'Changed discovery file')
    mat,meta,stats,catalog = construct(args.panel,args.plan,True)
    candidate = discovery(mat,meta,stats,catalog)
    require(sha(table(seal(candidate)))==args.sha,'Discovery changed during projection')
    proposals = read(frozen/'proposals.tsv')
    results = verify(mat,proposals,np.arange(len(meta['replication'])))
    groups = {(role,c):strata(values,c) for role,values in meta.items() for c in CONTROLS}
    shuffles = [dict(role=r,control=c,people=len(a),groups=len(set(a)),exchangeable=count)
                for (r,c),(a,_,count) in groups.items()]
    STATE.update(mat=mat,groups=groups)
    jobs = [(c,i) for c in CONTROLS for i in range(REPEATS)]
    with mp.get_context('fork').Pool(args.workers) as workers:
        nulls = workers.map(control,jobs)
    ledger(args.output,dict(results=results,nulls=nulls,catalog=catalog,coverage=stats,
                            inventory=candidate['inventory'],shuffles=shuffles))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['lock','test'])
    for name in ('panel','plan','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--frozen',type=Path)
    parser.add_argument('--sha')
    args = parser.parse_args()
    (lock if args.stage=='lock' else check)(args)
