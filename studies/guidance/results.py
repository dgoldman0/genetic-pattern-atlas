"""Control the complete search per starting point, then compare paired outcomes."""
import argparse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from settings import (ALL, ARMS, ADDITIONAL, CAL, TEST, MAIN, NULL, CONTROLS, MODES, N,
                      BUDGET, WORLDS, bind, export, load, require, roster)
from search import scores, shape


def decimal(value):
    return f'{value:.8f}'


def paired_indices(populations):
    return [(p,i) for p in populations for i in range(N)]


def strength(row):
    return float(row['score']) if row else -1.


def correct(row,truth):
    return bool(row and truth and int(row['aligned'])==truth)


def accurate(row,truth):
    return correct(row,truth) and float(row['gain'])>0 and float(row['f1'])>=.70


def agrees(row):
    if not row or not int(row['ok']):
        return False
    count,total = [np.fromstring(row[k],sep=',')[:,None] for k in ('fresh','total')]
    return int(row['group'])==scores(count,total)[:,0].argmax()+1


def identity(row):
    return tuple(row[k] for k in ('c','pos','x','left','right','other','start','y','group'))


@dataclass
class Trial:
    query: dict
    items: list
    winner: object
    truth: int
    value: float
    gate: bool = True
    first: bool = True
    first_form: bool = True
    call: bool = False
    hit: bool = False
    form: bool = False
    repeats: bool = False


def index(data):
    groups = defaultdict(list)
    for row in data['candidates']:
        groups[row['key']].append(row)
    keys = [(p,i,m,w,h) for p,i in paired_indices(CAL+TEST)
            for m in MODES for w in WORLDS for h in roster(w)]
    out = {}
    for q,k in zip(data['searches'],keys,strict=True):
        require(q['key']=='-'.join(map(str,k)),'Trial order')
        items = groups.pop(q['key'],[])
        require(min(int(q['eligible']),BUDGET)==int(q['short'])==len(items),'Shortlist size')
        winner = max(items,key=strength,default=None)
        out[k] = Trial(q,items,winner,int(q['truth']),strength(winner))
    require(not groups,'Extra comparisons')
    return out


def decide(data):
    calibration = []
    cuts = {}
    for m in MODES:
        for h in ALL:
            nulls = CONTROLS if h in ADDITIONAL else NULL
            worlds = ('extra',)+CONTROLS if h in ADDITIONAL else WORLDS if h=='y' else MAIN+NULL
            if h=='follow_y':
                for p,i in paired_indices(CAL+TEST):
                    for w in worlds:
                        case = data[p,i,m,w,h]
                        anchor = data[p,i,m,w,'y']
                        lead = anchor.items[0] if anchor.items else None
                        case.gate = strength(lead)>cuts[m,'y']
                        case.first = accurate(lead,anchor.truth)
                        case.first_form = correct(lead,anchor.truth)
                        if not case.gate:
                            case.value = -1.
            null = [max(data[p,i,m,w,h].value for w in nulls)
                    for p,i in paired_indices(CAL)]
            cut = cuts[m,h] = max(.25,sorted(null)[93])
            calibration.append(dict(mode=m,arm=h,n=len(null),cut=f'{cut:.10f}',
                                    exceed=sum(v>cut for v in null)))
            for p,i in paired_indices(TEST):
                for w in worlds:
                    case = data[p,i,m,w,h]
                    case.call = case.value>cut
                    case.form = case.call and case.first_form and correct(case.winner,case.truth)
                    case.hit = case.call and case.first and accurate(case.winner,case.truth)
                    case.repeats = case.form and agrees(case.winner)
    return cuts,calibration


def rows_for(data,m,h,worlds):
    return [data[p,i,m,w,h] for p,i in paired_indices(TEST) for w in worlds]


def tally(data,m,h,worlds,label):
    cases = rows_for(data,m,h,worlds)
    calls = sum(r.call for r in cases)
    hits = sum(r.hit for r in cases)
    return dict(mode=m,arm=h,world=label,n=len(cases),
        examined=sum(int(r.query['examined']) for r in cases),
        eligible=sum(int(r.query['eligible']) for r in cases),
        no_list=sum(not r.items for r in cases),
        no_support=sum(not any(int(s['ok']) for s in r.items) for r in cases),
        gated=sum(not r.gate for r in cases),
        ranked=sum(any(int(s['aligned']) for s in r.items) for r in cases),
        calls=calls,abstain=len(cases)-calls,
        located=sum(r.call and bool(int(r.winner['aligned'])) for r in cases),
        form=sum(r.form for r in cases),repeat_form=sum(r.repeats for r in cases),
        hits=hits,wrong=calls-hits)


def outcomes(data):
    result = []
    for m in MODES:
        for h in ALL:
            worlds = ('extra',)+CONTROLS if h in ADDITIONAL else MAIN+NULL
            for w in worlds:
                result.append(tally(data,m,h,(w,),w))
            if h in ARMS:
                result.append(tally(data,m,h,MAIN[:2],'diagonals'))
                result.append(tally(data,m,h,MAIN,'mixed'))
    return result


def status(outcomes):
    by = {(r['mode'],r['arm'],r['world']):r for r in outcomes}
    result = []
    for m in MODES:
        for h in ALL:
            extension = h in ADDITIONAL
            controls = CONTROLS if extension else NULL
            if h in ('decoy','claim'):
                continue
            worlds = (('extra',) if extension else
                      MAIN[:2] if h.startswith('fixed') else MAIN)
            label = 'extra' if extension else 'diagonals' if len(worlds)==2 else 'mixed'
            r = by[m,h,label]
            worst = min(by[m,h,w]['hits'] for w in worlds)
            precision = r['calls']>0 and 20*r['wrong']<=r['calls']
            nulls = [by[m,h,w]['calls'] for w in controls]
            enough = 2*worst>=N*len(TEST)
            quiet = max(nulls)*20<=N*len(TEST)
            result.append(dict(mode=m,arm=h,scope=label,n=r['n'],hits=r['hits'],minimum=worst,
                               wrong=r['wrong'],calls=r['calls'],null1=nulls[0],null2=nulls[1],
                               recovery=int(enough),precision=int(precision),controls=int(quiet),
                               passed=int(enough and precision and quiet)))
    return result


def difference(a,b):
    diff = a.astype(float)-b.astype(float)
    blocks = diff.reshape(len(TEST),N,-1).mean(2)
    rng = np.random.default_rng(92003)
    sample = rng.integers(N,size=(len(TEST),10000,N))
    boot = np.mean([row[index].mean(1) for row,index in zip(blocks,sample)],axis=0)
    low,high = np.quantile(boot,[.025,.975])
    return dict(n=len(diff),wins=int((diff>0).sum()),losses=int((diff<0).sum()),
                change=decimal(diff.mean()),low=decimal(low),high=decimal(high),
                gain=int(diff.mean()>=.1 and low>0))


def comparisons(data,cuts,decisions):
    passed = {(r['mode'],r['arm']):r['passed'] for r in decisions}
    result = []
    for m in MODES:
        for h,ref,worlds in [('fixed_sites','fixed_blind',MAIN[:2]),('sites','blind',MAIN),
                             ('x','blind',MAIN),('y','blind',MAIN),('x_sequence','x',MAIN),
                             ('y_sequence','y',MAIN),('branch','x',MAIN),('pieces','sites',MAIN),
                             ('revise','x',MAIN),('extend_branch','extend_x',('extra',))]:
            a = rows_for(data,m,h,worlds)
            b = rows_for(data,m,ref,worlds)
            delta = difference(np.array([r.hit for r in a]),np.array([r.hit for r in b]))
            common = sum(r.value>cuts[m,ref] and accurate(r.winner,r.truth) for r in a)
            result.append(dict(mode=m,arm=h,reference=ref,hits=sum(r.hit for r in a),
                               reference_hits=sum(r.hit for r in b),common_cut_hits=common,**delta,
                               success=int(passed[m,h] and delta['gain'])))
    return result


def convergence(data):
    result = []
    for m in MODES:
        for w in MAIN+NULL+('mixed',):
            worlds = MAIN if w=='mixed' else (w,)
            pairs = list(zip(rows_for(data,m,'x',worlds),rows_for(data,m,'y',worlds)))
            both = [(a,b) for a,b in pairs if a.call and b.call]
            same = [(a,b) for a,b in both if identity(a.winner)==identity(b.winner)]
            result.append(dict(mode=m,world=w,n=len(pairs),both=len(both),same=len(same),
                               correct=sum(a.hit and b.hit for a,b in same),
                               wrong=sum(not(a.hit and b.hit) for a,b in same),
                               x_only=sum(a.hit and not b.hit for a,b in pairs),
                               y_only=sum(b.hit and not a.hit for a,b in pairs)))
    return result


def confusion(data):
    rows = []
    for m in MODES:
        for h in ('blind','x','y','sites','pieces','claim','revise','extend_branch','follow_y'):
            for w in (('extra',) if h in ADDITIONAL else MAIN):
                cases = rows_for(data,m,h,(w,))
                groups = [int(c.winner['aligned']) for c in cases if c.call and int(c.winner['aligned'])]
                kinds = [shape(g) for g in groups]
                rows.append(dict(mode=m,arm=h,world=w,n=len(cases),
                                 abstained=sum(not c.call for c in cases),
                                 elsewhere=sum(c.call for c in cases)-len(groups),
                                 diagonal=kinds.count('diagonal'),left=kinds.count('left'),
                                 right=kinds.count('right'),exception=kinds.count('exception'),
                                 exact=sum(c.form for c in cases),full=sum(c.hit for c in cases)))
    return rows


def summaries(records,archives):
    data = index(records)
    cuts,cal = decide(data)
    values = outcomes(data)
    decisions = status(values)
    return dict(archives=archives,calibration=cal,outcomes=values,decisions=decisions,
                comparisons=comparisons(data,cuts,decisions),convergence=convergence(data),
                forms=confusion(data))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    bind()
    export(summaries(*load(args.archive)),args.out)
    print('Wrote summaries' if args.out else 'All seven tables reproduced')
