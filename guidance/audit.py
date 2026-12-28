"""Standard-library checks of the summaries and independent scalar archive recount."""
import argparse
from collections import defaultdict
from math import sqrt
from pathlib import Path

from settings import (ADDITIONAL, ALL, ARMS, BUDGET, CAL, CONTROLS, EVIDENCE, EXTRA, HERE,
                      MAIN, MODES, N, NULL, TEST, WORLDS, bind, digest, load, read, require,
                      roster, table)


def compact():
    bind()
    for line in (HERE/'checksums.sha256').read_text().splitlines():
        sha,path = line.split(maxsplit=1)
        require(digest(HERE/path)==sha,path)
    t = {p.stem:read(p) for p in EVIDENCE.glob('*.tsv')}
    n = N*len(TEST)
    expected = sum(len(roster(w)) for w in WORLDS)*len(MODES)*N*len(CAL+TEST)
    q,r = t['archives']
    require(int(q['rows'])==expected and 0<int(r['rows'])<=expected*BUDGET,'Archive count')
    require(len(t['calibration'])==len(ALL)*len(MODES),'Thresholds')
    for row in t['calibration']:
        require(int(row['n'])==N*len(CAL) and int(row['exceed'])<=2 and
                .25<=float(row['cut'])<=1,'Calibration')
    outcomes = {(r['mode'],r['arm'],r['world']):r for r in t['outcomes']}
    for (m,h,w),row in outcomes.items():
        k = 4 if w=='mixed' else 2 if w=='diagonals' else 1
        def num(field):
            return int(row[field])
        require(num('n')==n*k==num('calls')+num('abstain'),'Search size')
        require(num('wrong')+num('hits')==num('calls'),'Errors')
        require(num('examined')>=num('eligible') and num('ranked')<=num('n'),'Support')
        require(num('no_list')<=num('no_support')<=num('abstain'),'Empty searches')
        require(num('calls')>=num('located')>=num('form')>=num('hits')>=0 and
                num('repeat_form')<=num('form'),'Locations and groupings')
        if k>1:
            for field in list(row)[3:]:
                require(num(field)==sum(int(outcomes[m,h,s][field]) for s in MAIN[:k]),'Pooled count')
    for r in t['decisions']:
        m,h = r['mode'],r['arm']
        fields = ('extra',) if h in ADDITIONAL else MAIN[:2] if h.startswith('fixed') else MAIN
        nulls = CONTROLS if h in ADDITIONAL else NULL
        cases = [outcomes[m,h,w] for w in fields]
        worst = min(int(c['hits']) for c in cases)
        calls = sum(int(c['calls']) for c in cases)
        correct = sum(int(c['hits']) for c in cases)
        controls = [int(outcomes[m,h,w]['calls']) for w in nulls]
        expected = [len(fields)*n,correct,worst,calls-correct,calls]+controls
        expected.extend([2*worst>=n,calls>0 and 20*(calls-correct)<=calls,20*max(controls)<=n])
        expected.append(all(expected[-3:]))
        require(expected==list(map(int,list(r.values())[3:])),'Decision rules')
    for r in t['comparisons']:
        gain = int(r['hits'])-int(r['reference_hits'])
        require(gain==int(r['wins'])-int(r['losses']) and
                abs(gain/int(r['n'])-float(r['change']))<1e-8,'Paired comparison')
    for r in t['convergence']:
        m,w = r['mode'],r['world']
        a,b = [int(outcomes[m,h,w]['hits']) for h in ('x','y')]
        require(int(r['same'])==int(r['wrong'])+int(r['correct'])<=int(r['both']),'Agreement')
        require(a-int(r['x_only'])==b-int(r['y_only'])==int(r['correct']),'Shared detections')
    for r in t['forms']:
        require(sum(int(r[k]) for k in ('abstained','elsewhere','left','right','diagonal',
                                          'exception'))==n,'Form assignments')
    print('Verified starting information, search totals, agreement and decisions.')
    return t


def rates(row,a,b):
    counts,total = (list(map(float,row[label].split(','))) for label in (a,b))
    require(len(total)==len(counts)==4 and all(-1e-9<=y<=n+1e-9
                                              for y,n in zip(counts,total)),'Cell masses')
    if min(total)<2-1e-9 or sum(total)<16-1e-9:
        return None
    return tuple(y/n for y,n in zip(counts,total))


def contrast(r,g):
    a,b,c,d = r
    if g in (6,9):
        return (a-b-c+d)*(.5 if g==9 else -.5)
    if g in (12,3):
        return (a+b-c-d)*(.5 if g==12 else -.5)
    if g in (10,5):
        return (a-b+c-d)*(.5 if g==10 else -.5)
    high = g in (1,2,4,8)
    one = r[(8,4,2,1).index(g if high else 15-g)]
    return (4*one-sum(r))/sqrt(12)*(1 if high else -1)


def verify_row(q,r):
    arm = q['arm']
    g = int(r['group'])
    allowed = ([9] if arm=='claim' else [6,9] if arm.startswith('fixed') else range(1,15))
    one,two = rates(r,'counts','mass'),rates(r,'fresh','total')
    require(g in allowed and one and (two is not None)==int(r['ok']),'Unsupported comparison')
    fit = contrast(one,g)
    require(abs(float(r['fit'])-fit)<1e-8 and max(contrast(one,i) for i in allowed)<=fit+1e-8,
            'Chosen form')
    score = min(fit,contrast(two,g)) if two else -1.
    require(abs(float(r['score'])-score)<1e-8,'Replication contrast')
    x,y = (r['c'],r['pos']),(r['other'],r['start'])
    target = (q['x_c'],q['x_pos'])
    remote = (q['y_c'],q['y_pos'])
    extra = (q['z_c'],q['z_pos'])
    require(x[0]!=y[0],'Same chromosome')
    if arm not in ('fixed_blind','blind','y','y_sequence','follow_y'):
        require(x==target,'Incorrect X restriction')
    if arm in ('fixed_sites','sites','y','y_sequence','pieces','claim'):
        require(y==remote,'Incorrect Y restriction')
    if arm=='decoy':
        require(y==(q['w_c'],q['w_pos']),'Decoy')
    if arm in ADDITIONAL:
        require(y[0]!=remote[0],'Reused chromosome')
    here = x==target and y==(extra if arm in ADDITIONAL else remote)
    require(here==bool(int(r['aligned'])),'Scored location')


def recount(t,path):
    records,pins = load(path)
    require(table(pins)==table(t['archives']),'Archive differs')
    by = defaultdict(list)
    for row in records['candidates']:
        by[row['key']].append(row)
    scores,leads = {},{}
    for q in records['searches']:
        p,i,m,w,h = q['pop'],int(q['rep']),q['mode'],q['world'],q['arm']
        short = by.pop(q['key'],[])
        require(len(short)==int(q['short'])==min(BUDGET,int(q['eligible'])),'Budget')
        previous = 2.
        for j,r in enumerate(short,1):
            require(int(r['rank'])==j,'Rank')
            verify_row(q,r)
            if h!='revise' or j!=1:
                require(float(r['fit'])<=previous+1e-8,'Ranking')
                previous = float(r['fit'])
        def assess(row):
            if not row:
                return -1.,False,False
            form = int(q['truth'])>0 and row['aligned']==q['truth']
            ok = form and float(row['f1'])>=.70 and float(row['gain'])>0
            return float(row['score']),form,ok
        if h=='y':
            leads[p,i,m,w] = assess(short[0] if short else None)
        scores[p,i,m,w,h] = assess(max(short,key=lambda r:float(r['score']),default=None))
    require(not by and len(scores)==len(records['searches']),'Case identity')
    cuts = {}
    for c in t['calibration']:
        m,h = c['mode'],c['arm']
        if h=='follow_y':
            for (p,i,mode,w),lead in leads.items():
                if mode!=m or w not in ('positive',)+EXTRA:
                    continue
                k = (p,i,m,w,h)
                val,form,ok = scores[k]
                scores[k] = (val if lead[0]>cuts[m,'y'] else -1.,form and lead[1],ok and lead[2])
        controls = CONTROLS if h in ADDITIONAL else NULL
        null = [max(scores[p,i,m,w,h][0] for w in controls) for p in CAL for i in range(N)]
        cuts[m,h] = max(.25,sorted(null)[-3])
        require(cuts[m,h]==float(c['cut']),'Recomputed cutoff')
    for r in t['outcomes']:
        m,h,w = r['mode'],r['arm'],r['world']
        if w in ('mixed','diagonals'):
            continue
        trials = [scores[p,i,m,w,h] for p in TEST for i in range(N)]
        calls = [a for a in trials if a[0]>cuts[m,h]]
        require([len(calls),sum(c[1] for c in calls),sum(c[2] for c in calls)]==
                [int(r[k]) for k in ('calls','form','hits')],'Recounted recoveries')
    print('Recomputed',len(records['candidates']),'shortlisted relationships and',
          len(scores),'search decisions, including both steps from Y.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    args = parser.parse_args()
    tables = compact()
    if args.archive:
        recount(tables,args.archive)
