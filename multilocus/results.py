"""Replay calibrated scores, searches, same-site assignments and fixed decisions."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from sources import (EVIDENCE, N_OUT, dependencies, read, require, write_tables)
from inference import calibrate, matrices, methods, ranking, scenarios, thresholds
from study_io import load


def fmt(x):
    return f'{x:.8f}'


def paired(deltas, groups):
    """Percentile interval conditional on the panels and the fitted calibration."""
    labels, index = np.unique(groups, return_inverse=True)
    if len(labels) < 2:
        return '.', '.'
    rng = np.random.default_rng(90902)
    sample = rng.integers(len(labels), size=(4000,len(labels)))
    totals = np.bincount(index, weights=deltas)[sample].sum(axis=1)
    n = np.bincount(index)[sample].sum(axis=1)
    return tuple(map(fmt, np.quantile(totals/n, [.025,.975])))


def performance(name, score, supported, threshold, meta):
    """One target versus cohort controls, plus a separate search at its named site."""
    joint = score.min(axis=1)
    valid = supported.all(axis=1)
    pool = np.arange(1,N_OUT+1)
    site = np.array([1+int(i) for i in meta['site'].split(',') if i], dtype=int)
    calls = (joint > threshold) & valid
    ok, first, rr, tie = ranking(joint, valid, 0, pool)
    same = joint[site][valid[site]]
    return dict(method=name, supported=ok, first=first, rr=rr, tied=tie,
                nominated=int(calls[0]), absent=int(calls[pool].any()),
                searched=int(valid[pool].sum()), empty=int(not valid[pool].any()),
                site_n=int(bool(len(same))), site_absent=int(calls[site].any()),
                site_ranked=int(valid[0] and len(same)>0),
                site_first=int(valid[0] and len(same)>0 and joint[0]>same.max()),
                recovered_weak=int(calls[0] and not meta['any_hard']))


def assignment(score, ok, cutoff=None):
    """Does the joint assignment beat exchanging the two children?"""
    use = ok[:2].all()
    delta = (score[0,0]+score[1,1])-(score[0,1]+score[1,0]) if use else 0.
    a = dict(correct=int(delta>1e-10), reversed=int(delta < -1e-10),
             tied=int(use and abs(delta)<=1e-10), unsupported=int(not use))
    if cutoff is not None:
        called = (score[:2] > cutoff) & ok[:2]
        own, other = np.diag(called), np.diag(called[:,::-1])
        a.update(own_only=int((own & ~other).sum()), other_only=int((~own & other).sum()),
                 neither=int((~own & ~other).sum()), both=int((own & other).sum()))
    return a


def contrasts(out, kind, scope, group, measures, endpoint):
    primary = np.array(measures['two'])
    for method, vector in measures.items():
        if method == 'two':
            continue
        diff = primary - np.array(vector)
        lo, hi = paired(diff,group)
        out.append(dict(task=kind,scope=scope,endpoint=endpoint,baseline=method,
                        cases=len(diff),groups=len(set(group)),better=int((diff>1e-10).sum()),
                        worse=int((diff < -1e-10).sum()),gain=fmt(diff.mean()),low=lo,high=hi))


def history(folder, coef, cut):
    info = {r['case']:r for r in load(folder/'cases','cases.tsv.gz')}
    collected = defaultdict(list)
    for case, data in matrices(folder,'historical',info):
        meta = info[case]
        kind = meta['kind']
        scores = {name:(s,ok) for name,s,ok in methods(data,coef)}
        output = {}
        if kind == 'paired':
            people = np.array(list(map(int,meta['contacts'].split(',')))).reshape(2,2)
            output['contacts'] = assignment(people,np.ones_like(people,bool))
            for name,(s,ok) in scores.items():
                if name != 'flat':
                    output[name] = assignment(s,ok,cut[name])
                    pool = np.arange(2,N_OUT+2)
                    site = np.array([2+int(i) for i in meta['site'].split(',') if i], dtype=int)
                    called = (s > cut[name]) & ok
                    output[name].update(absent=int(called[pool].any()), empty=int(not ok[pool].any()),
                                        site_n=int(ok[site].any()), site_absent=int(called[site].any()))
        else:
            meta['any_hard'] = bool(scores['hard'][0][0].sum())
            for name,(s,ok) in scores.items():
                output[name] = performance(name,s,ok,cut[name],meta)
        scopes = ['all']
        if meta['cohort'] != 'carpathian_migration':
            scopes.append('outside')
        if meta['unlinked']=='1':
            scopes.append('unlinked')
        if meta['minus']=='0':
            scopes.append('no_known_minus')
        for scope in scopes:
            collected[kind,scope].append((meta['group'],output))
    retrieval, matches, differences = [], [], []
    for (kind,scope), batch in collected.items():
        groups = [g for g,_ in batch]
        desc = dict(task=kind,scope=scope,cases=len(batch),groups=len(set(groups)))
        metrics = defaultdict(dict)
        for name in batch[0][1]:
            sample = [r[name] for _,r in batch]
            values = {k:np.array([v[k] for v in sample]) for k in sample[0] if k!='method'}
            totals = {k:int(v.sum()) for k,v in values.items() if k!='rr'}
            if kind=='paired':
                if name=='contacts':
                    totals.update(own_only='.',other_only='.',neither='.',both='.',
                                  absent='.',empty='.',site_n='.',site_absent='.')
                credit = values['correct']+.5*(values['tied']+values['unsupported'])
                low,high = paired(credit,groups)
                matches.append(dict(**desc,method=name,**totals,credit=fmt(credit.mean()),low=low,high=high))
                metrics['assignment'][name] = credit
            else:
                retrieval.append(dict(**desc,method=name,**totals,mrr=fmt(values['rr'].mean())))
                metrics['mrr'][name] = values['rr']
                metrics['first'][name] = values['first']
        for endpoint,vectors in metrics.items():
            contrasts(differences,kind,scope,groups,vectors,endpoint)
    return dict(retrieval=retrieval,assignment=matches,comparisons=differences)


def simulations(folder, coef, cut):
    totals = defaultdict(list)
    grouped = defaultdict(list)
    for case,x in matrices(folder,'test'):
        pop = case.split('-')[0]
        names, data = zip(*scenarios(x))
        targets = np.stack(data)
        batch = np.vstack([targets,x[3:]])
        pool = np.arange(len(names),len(batch))
        results = {name:(s,ok) for name,s,ok in methods(batch,coef)}
        for method,(s,ok) in results.items():
            called = ok & (s>cut[method])
            valid = ok.all(axis=1)
            dual = s.min(axis=1)
            for i,condition in enumerate(names):
                ranked, first, rr, ties = ranking(dual, valid, i, pool)
                a,b = called[i]
                detail = dict(supported=int(valid[i]), neither=int(not (a or b)),
                              a_only=int(a and not b), b_only=int(b and not a), both=int(a and b),
                              first=first, ranked=ranked, tied=ties, rr=rr,
                              weak=int(a and b and results['hard'][0][i].sum()==0),
                              outside_any=int(called[pool].any()),
                              outside_both=int(called[pool].all(axis=1).any()))
                for group in ('all',pop):
                    totals[group,condition,method].append(detail)
            # Same number of sharing loci, on two routes versus all four on one.
            k = names.index('balanced')
            pair = [names.index(c) for c in ('left','right')]
            for j in pair:
                delta = dual[k]-dual[j] if valid[k] and valid[j] else 0.
                grouped[method].append((case,int(delta>1e-10),int(delta < -1e-10),
                                        int(not (valid[k] and valid[j]))))
    rows = []
    for (pop,condition,method),sample in totals.items():
        rows.append(dict(population=pop,condition=condition,method=method,trials=len(sample),
                         **{k:sum(v[k] for v in sample) for k in sample[0] if k!='rr'},
                         mrr=fmt(np.mean([v['rr'] for v in sample]))))
    attribution = []
    vectors = {}
    for name,batch in grouped.items():
        case,win,lose,missing = zip(*batch)
        score = .5 + .5*(np.array(win)-np.array(lose))
        vectors[name] = score
        lo,hi = paired(score,case)
        attribution.append(dict(method=name,pairs=len(case),correct=sum(win),reversed=sum(lose),
                                tied=len(case)-sum(win)-sum(lose)-sum(missing),
                                unsupported=sum(missing),credit=fmt(score.mean()),low=lo,high=hi))
    diffs = []
    contrasts(diffs,'simulation','all',case,vectors,'balanced')
    return dict(simulation=rows, discrimination=attribution, contrasts=diffs)


def run(folder, output=None):
    from decision import decisions
    dependencies()
    archives = []
    for name in ('cases','train','test','historical'):
        pin, = read(folder/name/'archives.tsv')
        require(pin['file'] == name+'.tsv.gz', 'Archive identity')
        archives.append(pin)
    if output is None:
        require(archives == read(EVIDENCE/'archives.tsv'), 'Archive mismatch')
    train = list(matrices(folder,'train'))
    coef = calibrate(train)
    rules = thresholds(train,coef)
    cut = {r['method']:float(r['cutoff']) for r in rules}
    tables = dict(archives=archives,calibration=coef,cutoffs=rules)
    tables.update(simulations(folder,coef,cut))
    tables.update(history(folder,coef,cut))
    tables['decisions'] = decisions(tables)
    write_tables(tables,output)
    print('Recomputed calibration, thresholds, all searches and decisions.')


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive',type=Path)
    cli.add_argument('--out',type=Path)
    a = cli.parse_args()
    run(a.archive,a.out)
