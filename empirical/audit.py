"""Standard-library recount of the historical patterns and the full-search controls."""
import argparse
from collections import Counter, defaultdict
from itertools import combinations
from math import sqrt
from pathlib import Path

from records_io import (CONTROLS, EVIDENCE, REPEATS, ROOT, ROLES, bind, checked, digest,
                        emit, read, require, restore, table)
from decide_search import compact
from graph_review import extras


def observations(row,a,b):
    hits,mass = (list(map(float,row[k].split(','))) for k in (a,b))
    require(len(hits)==len(mass)==4 and min(mass)>=12 and sum(mass)>=80,'Support')
    require(all(0<=y<=n and y.is_integer() and n.is_integer() for y,n in zip(hits,mass)),
            'Invalid observed counts')
    require(10<=sum(hits)<=sum(mass)-10,'Partner count')
    return hits,mass


def contrast(counts,g):
    y,n = counts
    k = g.bit_count()
    high = [bool(g & b) for b in (8,4,2,1)]
    rates = [a/b for a,b in zip(y,n)]
    gap = (sum(r for r,h in zip(rates,high) if h)/k -
           sum(r for r,h in zip(rates,high) if not h)/(4-k))
    q = (sum(y)+.5)/(sum(n)+1)
    variance = q*(1-q)*sum(1/(m*(k if h else 4-k)**2) for m,h in zip(n,high))
    return gap*sqrt(k*(4-k))/2,gap/sqrt(variance)


def losses(train,test,group):
    d,m = train
    def forecast(g):
        def rate(mask):
            use = [i for i in range(4) if mask & (8>>i)]
            return (sum(d[i] for i in use)+.5)/(sum(m[i] for i in use)+1)
        return [rate(g if g & b else 15-g) for b in (8,4,2,1)]
    def loss(pred,obs):
        y,n = obs
        return sum(a-2*a*p+b*p*p for a,b,p in zip(y,n,pred))/sum(n)
    single = min(map(forecast,[12,10]),key=lambda v:loss(v,train))
    # Weighted projection of observed rates onto the zero-interaction plane.
    rates = [a/b for a,b in zip(d,m)]
    signs = (1,-1,-1,1)
    factor = sum(r*s for r,s in zip(rates,signs))/sum(1/b for b in m)
    linear = [min(1,max(0,r-s*factor/b)) for r,s,b in zip(rates,signs,m)]
    ref = loss(forecast(group),test)
    return [loss(v,test)-ref for v in (forecast(15),single,linear)]


def recount(row):
    train = observations(row,'discovery','mass')
    test = observations(row,'observed','total')
    def top(counts):
        return max(range(1,15),key=lambda g:round(contrast(counts,g)[0],10))
    g = top(train)
    require(int(row['group'])==g and int(row['fresh'])==top(test),'Wrong grouping')
    d,z = contrast(train,g)
    t,w = contrast(test,g)
    a,b = (contrast(counts,9)[1] for counts in (train,test))
    base,one,add = losses(train,test,g)
    expected = dict(fit=d,test=t,rank_score=z,interaction=a,joint=max(0,min(z,w)),
                    nonadditive=max(0,min(abs(a),b if a>0 else -b)),
                    baseline=base,single=one,additive=add)
    for k,v in expected.items():
        require(abs(float(row[k])-v)<1.1e-9,'Discrepancy in '+k)


def check_compact():
    bind()
    for line in (ROOT/'checksums.sha256').read_text().splitlines():
        value,path = line.split(maxsplit=1)
        require(digest(ROOT/path)==value,path)
    s, = read(ROOT/'selection.tsv')
    t = {p.stem:read(p) for p in EVIDENCE.glob('*.tsv')}
    for field,target in (('','used'),('_sites','sites')):
        require(sum(int(s[k+field]) for k in ROLES)==int(s[target]),target)
    for r in t['coverage']:
        require(s[r['role']]==r['people'] and int(r['slots'])==sum(int(r[k])
                for k in ('zero','heterozygous','two','missing')),'Coverage')
    proposals = read(ROOT/'proposals.tsv')
    checked(table(proposals),read(ROOT/'seal.tsv')[0])
    branches = defaultdict(list)
    for p,d,h in zip(proposals,t['decisions'],t['replication'],strict=True):
        require(all(d[k]==r[k] for r in (p,h) for k in d.keys() & r.keys()),'Changed edge')
        require(d['group']==d['fresh'] and d['valid']==d['repeat']==d['broad']=='1' and
                d['higher']==d['local']==d['exact']=='0','Wrong association decision')
        require(float(d['technical_probability'])<=.05<float(d['local_probability']),'Control')
        branches[p['x'],p['start']].append(p)
    require(len(branches)==11 and all(len({r['y'] for r in v})==len(v)==2
                                     for v in branches.values()),'Branch count')
    for r in t['summary']:
        require(int(r['branches'])*int(r['partners'])==int(r['examined']),'Comparison count')
        require(int(r['selected'])==sum(p['method']==r['method'] for p in proposals),'Nominations')
        for row in t['support']:
            if row['method']==r['method']:
                require(row['pass_all']==r['supported'] and row['n']==r['examined'],'Eligibility')
    def partners(v):
        return {(r['y'],r['pos']) for r in v}
    degree = Counter(y for v in branches.values() for y in partners(v))
    stats = dict(partners=len(degree),most=max(degree.values()),paired=len(branches),
                 same=sum(a['group']==b['group'] for a,b in branches.values()),
                 shared_pairs=sum(partners(a)==partners(b)
                                  for a,b in combinations(branches.values(),2)))
    for row in t['network']:
        require(stats[row['statistic']]==int(row['actual']),'Graph counts')
    print('Historical graph, disjoint sample totals, prediction ledger and decisions agree.')


def check_archive(folder):
    for path,name in [(folder,'archives'),(folder/'review','review_archives')]:
        require((path/'archives.tsv').read_bytes()==(EVIDENCE/(name+'.tsv')).read_bytes(),
                'Changed archive index')
    data,pins = restore(folder)
    emit(compact(data,pins),None)
    emit(extras(data,*restore(folder/'review')),None)
    proposals = read(ROOT/'proposals.tsv')
    frozen = dict(proposals=proposals,coverage=data['coverage'][:3],
                  inventory=data['inventory'],catalog=data['catalog'])
    for pin in read(ROOT/'seal.tsv'):
        checked(table(frozen[Path(pin['file']).stem]),pin)
    nulls = data['nulls']
    for c in CONTROLS:
        require([int(r['rep']) for r in nulls if r['control']==c]==list(range(REPEATS)),
                'Control replicates')
    for p,r,d in zip(proposals,data['results'],read(EVIDENCE/'decisions.tsv'),strict=True):
        require(all(r[k]==p[k] for k in p),'Changed proposal')
        recount(r)
        for c in CONTROLS:
            for field,key in [('joint','probability'),('nonadditive','interaction')]:
                exceed = sum(float(v[field])>=float(r[field]) for v in nulls if v['control']==c)
                require(float(d[c+'_'+key])==(1+exceed)/(1+REPEATS),'Adjusted probability')
    print('Recounted 22 comparisons, losses, control probabilities and graph summaries.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    args = parser.parse_args()
    check_compact()
    if args.archive:
        check_archive(args.archive)
