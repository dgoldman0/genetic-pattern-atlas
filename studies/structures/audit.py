"""Check the compact evidence and independently recount shortlisted relations."""
import argparse
from collections import Counter,defaultdict
from pathlib import Path

from protocol import (BUDGET,CAL,TEST,MODES,METHODS,N,WORLDS,EVIDENCE,ROOT,
                      check_source,read,digest,require,load,table)


def compact():
    check_source()
    for line in (ROOT/'checksums.sha256').read_text().splitlines():
        sha,name = line.split(maxsplit=1)
        require(digest(ROOT/name)==sha,name)
    t = {p.stem:read(p) for p in EVIDENCE.glob('*.tsv')}
    searches,candidates = t['archives']
    size = len(MODES)*len(METHODS)*len(WORLDS)*N*(len(CAL)+len(TEST))
    require(int(searches['rows'])==size and 0<int(candidates['rows'])<=size*BUDGET,'Sizes')
    require(len(t['calibration'])==len(t['decisions'])==6 and len(t['outcomes'])==150,'Cells')
    for r in t['calibration']:
        require(int(r['n'])==N*len(CAL) and int(r['exceed'])<=2 and float(r['cut'])>=.25,'Cutoff')
    counts = {(r['mode'],r['method'],r['world'],r['pop']):r for r in t['outcomes']}
    for (m,h,w,p),row in counts.items():
        n = N*(len(TEST) if p=='all' else 1)
        def value(name):
            return int(row[name])
        require(value('n')==n and value('calls')+value('abstain')==n,'Calls')
        require(0<=value('empty')<=value('no_valid')<=value('abstain'),'Support')
        require(n>=value('available')>=value('eligible')>=value('ranked')>=value('recognized')
                >=value('hits')>=0,'Discovery stages')
        require(value('hits')<=value('located')<=value('calls'),'Locations')
        if w!='opposite':
            require(value('hits')+value('wrong')==value('calls'),'Error accounting')
        if p=='all':
            for k in list(row)[4:]:
                if row[k]!='.':
                    require(sum(int(counts[m,h,w,g][k]) for g in TEST)==value(k),'Population totals')
    decisions = {}
    for r in t['decisions']:
        m,h = r['mode'],r['method']
        pos,neg,bal,rnd,opp = (counts[m,h,w,'all'] for w in WORLDS)
        n = N*len(TEST)
        calls = int(pos['calls'])+int(neg['calls'])
        hits = int(pos['hits'])+int(neg['hits'])
        expected = [n,int(pos['hits']),int(neg['hits']),calls,calls-hits,
                    int(bal['calls']),int(rnd['calls']),int(opp['located'])]
        require(expected==list(map(int,list(r.values())[2:10])),'Decision counts')
        flags = [min(expected[1:3])*2>=n, calls>0 and 20*(calls-hits)<=calls,
                 max(expected[5:7])*20<=n]
        flags.append(all(flags) and (m!='phased' or expected[7]==0))
        require(flags==list(map(int,list(r.values())[10:])),'Decision rules')
        decisions[m,h] = hits,flags[-1]
    for r in t['comparison']:
        m = r['mode']
        d = int(r['wins'])-int(r['losses'])
        require(d==decisions[m,'joint'][0]-decisions[m,'pair'][0],'Paired counts')
        require(abs(float(r['gain'])-d/(2*len(TEST)*N))<1e-8,'Paired gain')
        more = float(r['gain'])>=.10 and float(r['low'])>0
        require(more==int(r['advantage']) and int(r['success'])==(more and decisions[m,'joint'][1]),
                'Comparison rule')
    for r in t['diagnostics']:
        require(int(r['examined'])>=int(r['supported'])>=int(r['shortlisted'])>=
                int(r['replicated_support']) and int(r['withheld'])>0,'Comparison counts')
        require(abs(1-float(r['model'])/float(r['background'])-float(r['reduction']))<1e-6,
                'Prediction errors')
    print('Verified the pattern discovery manifest, counts, simulated controls and decisions.')
    return t


def contrast(counts,mass):
    y,n = (list(map(float,v.split(','))) for v in (counts,mass))
    require(len(y)==len(n)==4 and all(-1e-8<=a<=b+1e-8 for a,b in zip(y,n)),'Mass')
    if min(n)<2-1e-9 or sum(n)<16-1e-9:
        return None
    def rate(*which):
        return sum(y[i] for i in which)/sum(n[i] for i in which)
    return ((rate(0)+rate(3)-rate(1)-rate(2))/2,
            max(abs(rate(0,1)-rate(2,3)),abs(rate(0,2)-rate(1,3))))


def sparse_review(t,items):
    """Post-test description of wrong reports. No changes to decisions."""
    limit, = [float(r['cut']) for r in t['calibration']
              if (r['mode'],r['method'])==('sparse','joint')]
    reasons = Counter()
    for (p,i,m,w,h),rows in items.items():
        if p not in TEST or w not in WORLDS[:2] or (m,h)!=('sparse','joint') or not rows:
            continue
        best = max(rows,key=lambda r:float(r['strength']))
        if float(best['strength'])<=limit:
            continue
        if not int(best['aligned']):
            reasons['location']+=1
        else:
            sign = int(best['aligned'])*(-1 if w=='negative' else 1)
            if sign*float(best['joint'])<=0:
                reasons['direction']+=1
            if float(best['f1'])<.70:
                reasons['membership']+=1
            if float(best['gain'])<=0:
                reasons['sequence']+=1
    require(reasons=={'location':5,'membership':4},'Sparse error review')
    print('Sparse reports missed the location in five searches and membership in four.')


def key(r):
    return r['pop'],int(r['rep']),r['mode'],r['world'],r['method']


def recount(t,archive):
    records,pins = load(archive)
    require(table(t['archives'])==table(pins),'Wrong archive index')
    qs = {key(r):r for r in records['searches']}
    items = defaultdict(list)
    for r in records['candidates']:
        items[key(r)].append(r)
    require(len(qs)==len(records['searches']) and items.keys()<=qs.keys(),'Unknown trial')
    best = {}
    for k,q in qs.items():
        p,i,m,w,h = k
        require(int(q['shortlist'])==len(items[k])==min(BUDGET,int(q['supported'])),'Shortlist')
        if w=='opposite' and m!='phased':
            k0 = p,i,m,'positive',h
            require(dict(q,world='positive')==qs[k0] and
                    [dict(r,world='positive') for r in items[k]]==items[k0],'Phase leakage')
        previous = 2.
        winner = (-1.,False,False)
        for j,r in enumerate(items[k],1):
            first = contrast(r['counts'],r['mass'])
            second = contrast(r['fresh'],r['total'])
            require(first and int(r['valid'])==(second is not None),'Validity')
            a,b = first
            require(abs(a-float(r['joint']))<1e-8 and abs(b-float(r['pair']))<1e-8,'Scores')
            rank = abs(a) if h=='joint' else b
            require(int(r['rank'])==j and rank<=previous+1e-8 and
                    r['chrom']!=r['remote_c'],'Nomination order')
            previous = rank
            score = -1. if not second else min(abs(a),second[0]*(1 if a>0 else -1 if a<0 else 0))
            saved = float(r['strength'])
            require(abs(score-saved)<1e-8 or (second and abs(a)<1e-9 and saved<=1e-9),'Replication')
            location = ((q['target_c'],q['target_pos'],q['y_c'],q['y_pos'])==
                        (r['chrom'],r['pos'],r['remote_c'],r['remote_pos']))
            require(location==bool(int(r['aligned'])),'Position')
            signed = float(r['joint'])*int(r['aligned'])*(-1 if w=='negative' else 1)
            ok = (w in WORLDS[:2] and location and float(r['f1'])>=.7 and
                  float(r['gain'])>0 and signed>0)
            if saved>winner[0]:
                winner = saved,location,ok
        best[k] = winner
    for cal in t['calibration']:
        m,h = cal['mode'],cal['method']
        null = sorted(max(best[p,i,m,w,h][0] for w in ('random','balanced'))
                      for p in CAL for i in range(N))
        cut = max(.25,null[-3])
        require(float(cal['cut'])==cut and int(cal['exceed'])==sum(s>cut for s in null),'Threshold')
        for row in t['outcomes']:
            if (row['mode'],row['method'])!=(m,h) or row['pop']=='all':
                continue
            calls = [best[row['pop'],i,m,row['world'],h] for i in range(N)]
            reported = [x for x in calls if x[0]>cut]
            require([len(reported),sum(q[1] for q in reported),sum(q[2] for q in reported)]==
                    [int(row[c]) for c in ('calls','located','hits')],'Recount')
    print('Recomputed contrasts, replication scores, cutoffs and outcomes from',
          len(records['candidates']),'shortlisted rows across',len(qs),'searches.')
    sparse_review(t,items)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    args = parser.parse_args()
    tables = compact()
    if args.archive:
        recount(tables,args.archive)
