"""Calibrate whole searches on controls, then score the locked test worlds."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from protocol import CAL,TEST,N,MODES,METHODS,WORLDS,BUDGET,load,emit,require,check_source

SIGNAL = WORLDS[:2]
NULL = WORLDS[2:4]


def decimal(x):
    return f'{x:.8f}'


def index(r):
    return r['pop'],int(r['rep']),r['mode'],r['world'],r['method']


def summarize(rows):
    question = {index(r):r for r in rows['searches']}
    items = defaultdict(list)
    for r in rows['candidates']:
        items[index(r)].append(r)
    keys = [(pop,i,m,w,h) for pop in CAL+TEST for i in range(N)
            for m in MODES for w in WORLDS for h in METHODS]
    require(list(question)==keys and len(keys)==len(rows['searches']) and items.keys()<=question.keys(),
            'Incomplete search ledger')
    out = {}
    for key,row in question.items():
        candidates = items[key]
        require(len(candidates)==int(row['shortlist'])==min(BUDGET,int(row['supported'])), 'Budget')
        winner = max(candidates,key=lambda r:float(r['strength']),default=None)
        value = -1. if winner is None else float(winner['strength'])
        sign = -1 if key[3]=='negative' else 1
        def match(r):
            return (int(r['aligned'])*float(r['joint'])*sign>0 and
                    float(r['f1'])>=.7 and float(r['gain'])>0)
        out[key] = dict(value=value,ranked=any(int(r['aligned']) for r in candidates),
                       recognized=any(match(r) for r in candidates),
                       winner_ok=winner is not None and match(winner),
                       winner_here=winner is not None and bool(int(winner['aligned'])),
                       valid=sum(int(r['valid']) for r in candidates),row=row)
    return out


def cutoff(values):
    require(len(values)==len(CAL)*N, 'Calibration size')
    return max(.25,sorted(values)[93])


def classify(data):
    calibration = []
    for m in MODES:
        for h in METHODS:
            null = [max(data[pop,i,m,w,h]['value'] for w in NULL) for pop in CAL for i in range(N)]
            limit = cutoff(null)
            calibration.append(dict(mode=m,method=h,n=len(null),cut=f'{limit:.10f}',
                                    exceed=sum(v>limit for v in null)))
            for pop in TEST:
                for i in range(N):
                    for w in WORLDS:
                        r = data[pop,i,m,w,h]
                        r['call'] = r['value']>limit
                        r['hit'] = r['call'] and r['winner_ok'] and w in SIGNAL
    return calibration


def counts(data):
    rows = []
    for m in MODES:
        for h in METHODS:
            for w in WORLDS:
                for group in (*TEST,'all'):
                    cases = [data[p,i,m,w,h] for p in (TEST if group=='all' else [group])
                             for i in range(N)]
                    def total(key):
                        return sum(int(r[key]) for r in cases)
                    def field(key):
                        return sum(int(r['row'][key]) for r in cases)
                    rows.append(dict(mode=m,method=h,world=w,pop=group,n=len(cases),
                        available=field('available'),eligible=field('eligible'),
                        ranked=total('ranked'),recognized=total('recognized'),
                        empty=sum(not int(r['row']['shortlist']) for r in cases),
                        no_valid=sum(not r['valid'] for r in cases),calls=total('call'),
                        abstain=len(cases)-total('call'),located=sum(r['call'] and r['winner_here']
                                                                    for r in cases),
                        hits=total('hit'),wrong=total('call')-total('hit') if w!='opposite' else '.'))
    return rows


def endpoint(mode,method,values):
    rows = {r['world']:r for r in values if r['pop']=='all' and
            r['mode']==mode and r['method']==method}
    n = len(TEST)*N
    calls = sum(rows[w]['calls'] for w in SIGNAL)
    errors = sum(rows[w]['wrong'] for w in SIGNAL)
    recovery = all(2*rows[w]['hits']>=n for w in SIGNAL)
    precision = calls>0 and 20*errors<=calls
    controls = all(20*rows[w]['calls']<=n for w in NULL)
    opposite = mode!='phased' or rows['opposite']['located']==0
    return dict(mode=mode,method=method,n_per_world=n,positive=rows['positive']['hits'],
                negative=rows['negative']['hits'],calls=calls,errors=errors,
                balanced=rows['balanced']['calls'],random=rows['random']['calls'],
                swapped_locations=rows['opposite']['located'],
                recovery=int(recovery),precision=int(precision),controls=int(controls),
                passed=int(recovery and precision and controls and opposite))


def paired(data,m):
    score = np.array([[[[int(data[p,i,m,w,h]['hit']) for w in SIGNAL]
                        for h in METHODS] for i in range(N)] for p in TEST])
    delta = score[:,:,0,:]-score[:,:,1,:]
    rng = np.random.default_rng(91002)
    picks = rng.integers(N,size=(len(TEST),10000,N))
    boot = np.stack([d[j].mean(axis=(1,2)) for d,j in zip(delta,picks)]).mean(0)
    lo,hi = np.quantile(boot,[.025,.975])
    return dict(mode=m,n=len(TEST)*N,both=int(score[:,:,0,:].all(-1).sum()),
                pair_both=int(score[:,:,1,:].all(-1).sum()),wins=int((delta>0).sum()),
                losses=int((delta<0).sum()),gain=decimal(delta.mean()),low=decimal(lo),
                high=decimal(hi),advantage=int(delta.mean()>=.10 and lo>0))


def diagnostics(data):
    rows = []
    for m in MODES:
        for w in WORLDS:
            cases = [data[p,i,m,w,'joint'] for p in TEST for i in range(N)]
            def total(key):
                return sum(float(r['row'][key]) for r in cases)
            n = int(total('withheld'))
            rows.append(dict(mode=m,world=w,n=len(cases),vertices=int(total('vertices')),
                junctions=int(total('junctions')),examined=int(total('examined')),
                supported=int(total('supported')),shortlisted=int(total('shortlist')),
                replicated_support=sum(r['valid'] for r in cases),
                coverage=decimal(total('observed')/total('possible')),withheld=n,
                model=decimal(total('model')/n),background=decimal(total('baseline')/n),
                reduction=decimal(1-total('model')/total('baseline'))))
    return rows


def results(records,archives):
    data = summarize(records)
    cal = classify(data)
    values = counts(data)
    decisions = [endpoint(m,h,values) for m in MODES for h in METHODS]
    comparisons = [paired(data,m) for m in MODES]
    for r,p in zip(decisions[::2],comparisons):
        p['success'] = int(r['passed'] and p['advantage'])
    return dict(archives=archives,calibration=cal,outcomes=values,decisions=decisions,
                comparison=comparisons,diagnostics=diagnostics(data))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    check_source()
    emit(results(*load(args.archive)),args.out)
    print('Summaries written' if args.out else 'All summary rows reproduced')
