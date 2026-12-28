"""Run matched searches and retain anonymous evidence for every shortlisted relation."""
import argparse
from dataclasses import dataclass
import multiprocessing as mp
from pathlib import Path

import numpy as np

from graph import discover, confirm, compose, extensions, links
from layout import hidden, locations, phase_control, sample, swap_right
from material import chromosome, draw_roles, population, prepare
from protocol import CAL, TEST, N, SIZE, MODES, WIDTH, WORLDS, require, save
from vertices import learn, transfer

DATA = {}


def number(value):
    return f'{value:.10f}'


def vector(values):
    return ','.join(map(number,values))


@dataclass
class Tile:
    pattern: object
    fresh: object
    losses: tuple
    truth: tuple
    observed: int
    possible: int


def held_block(pattern,fresh,a,b,p):
    """Predict the replication tail using component weights fixed on the heads."""
    if not len(p):
        return 0,0.,0.
    bg = p if a.ndim==3 else .005+.99*p
    x,y = (d.reshape(-1,len(p)) for d in (a,b))
    seen = y>=0
    pred = bg
    if pattern is not None:
        k = len(pattern.sequence)
        w,v = [np.nan_to_num(t.reshape(k,-1)) for t in (pattern.membership,fresh)]
        q = (w @ (x==1)+2*bg)/(w @ (x>=0)+2)
        pred = bg + v.T @ (q-bg)
    return int(seen.sum()), float(((pred-y)[seen]**2).sum()), float(((bg-y)[seen]**2).sum())


def tile(a,b,freq,cut,templates,label):
    p = freq[:cut]
    fit = learn(a[...,:cut],p)
    fresh = transfer(fit,b[...,:cut],p)
    loss = held_block(fit,fresh,a[...,cut:],b[...,cut:],freq[cut:])
    truth = (templates[:,:cut],label,p) if templates is not None else None
    return Tile(fit,fresh,loss,truth,int((a[...,:cut]>=0).sum()),a[...,:cut].size)


def versions(rng,layout,panels,arrays,roles,packed):
    """Identical input tiles share a fit. Each complete search runs separately."""
    cache = {m:{} for m in MODES}
    for c,(positions,mid,single) in layout.plan.items():
        cm,donor,p,sides = chromosome(arrays[c],roles,packed,rng)
        for start in positions:
            key = c,start
            i,j,k = np.searchsorted(cm,[start,start+6,start+WIDTH])
            part = {mid-WIDTH:(0,2),mid:(2,3),mid+WIDTH:(3,5),single:(5,6)}.get(start)
            templates = donor[slice(*part),i:k] if part else None
            target = key==layout.remote
            control = key==(layout.core[0],layout.core[1]+WIDTH)
            options = (WORLDS[:4] if target else ('positive','opposite') if control else ('positive',))
            inputs = {name:[] for name in options}
            for (labels,worlds),(base,main,other,mask) in zip(panels,sides):
                choose = rng.random((SIZE,k-i))<.5
                errors = rng.random((SIZE,k-i))<.005
                homolog = other if start==single else main
                for name in options:
                    tag = worlds[name][None,:] if target else labels.get(key)
                    dip = base[:,:,i:k].copy()
                    if part:
                        for seq,rows in zip(templates,tag,strict=True):
                            dip[rows,homolog[rows]] = seq
                    if name=='opposite':
                        original = dip
                        dip = swap_right(dip)
                        require(phase_control(original,dip),'Unordered genotypes changed')
                        obs = sample(dip,~choose,errors)
                        require(np.array_equal(obs,sample(original,choose,errors)),'Draws changed')
                    else:
                        obs = sample(dip,choose,errors)
                    inputs[name].append((dip,obs,np.where(mask[:,i:k],obs,-1),tag))
            for mi,mode in enumerate(MODES):
                cooked = {}
                for name,(a,b) in inputs.items():
                    if name=='opposite' and mi:
                        continue
                    cooked[name] = tile(a[mi],b[mi],p[i:k],j-i,templates,b[-1])
                cache[mode][key] = cooked
    return cache


def match(t,indices):
    """Align by discovery sequence alone, then check planted replication membership."""
    templates,labels,p = t.truth
    seq = t.pattern.sequence[list(indices)]
    cost = ((templates[:,None]-seq[None,:])**2).mean(2)
    flip = len(seq)==2 and np.trace(cost[:,::-1])<np.trace(cost)
    chosen = list(indices[::-1] if flip else indices)
    est = np.nan_to_num(t.fresh[chosen].max(2))
    f1 = 2*(labels*est).sum(1)/(est.sum(1)+labels.sum(1))
    improvement = ((templates-p)**2-(templates-t.pattern.sequence[chosen])**2).mean(1)
    return -1 if flip else 1, float(f1.min()), float(improvement.min())


def evaluate(candidate,layout,tiles):
    b = candidate.branch
    if (b.core[:2],candidate.remote[:2]) != (layout.core,layout.remote):
        return dict(aligned=0,f1='.',gain='.')
    matches = [match(tiles[keys[0][:2]],tuple(k[2] for k in keys))
               for keys in (b.left,(b.core,),b.right,(candidate.remote,))]
    return dict(aligned=int(np.prod([m[0] for m in matches])),
                f1=number(min(m[1] for m in matches)),gain=number(min(m[2] for m in matches)))


def diagnostic(observed,layout):
    """Did any local labels even support this pair of coordinates before ranking?"""
    y = observed.get(layout.remote)
    available = False
    if y is not None:
        for b in extensions(observed):
            if b.core[:2]==layout.core:
                available = True
                if links(compose(observed,b),y.max(2))[2].any():
                    return 1,1
    return int(available),0


def measure(meta,tiles,layout):
    observed = {key:t.pattern.membership for key,t in tiles.items() if t.pattern is not None}
    short,stats = discover(observed)
    fresh = {key:t.fresh for key,t in tiles.items() if t.pattern is not None}
    # Truth and held blocks become available for scoring after both lists are fixed.
    loss = [sum(column) for column in zip(*(t.losses for t in tiles.values()))]
    available,eligible = diagnostic(observed,layout)
    details = dict(**stats,available=available,eligible=eligible,
                   target_c=layout.core[0],target_pos=layout.core[1],
                   y_c=layout.remote[0],y_pos=layout.remote[1],
                   observed=sum(t.observed for t in tiles.values()),
                   possible=sum(t.possible for t in tiles.values()),
                   withheld=loss[0],model=number(loss[1]),baseline=number(loss[2]))
    searches,candidates = [],[]
    for method,items in short.items():
        group = dict(**meta,method=method)
        searches.append(dict(**group,**details,shortlist=len(items)))
        for r,item in enumerate(items,1):
            strength,valid,counts,mass = confirm(item,fresh)
            b = item.branch
            candidates.append(dict(**group,rank=r,chrom=b.core[0],pos=b.core[1],core=b.core[2],
                left=','.join(str(k[2]) for k in b.left),right=','.join(str(k[2]) for k in b.right),
                remote_c=item.remote[0],remote_pos=item.remote[1],remote=item.remote[2],
                joint=number(item.joint),pair=number(item.pair),counts=vector(item.counts),
                mass=vector(item.mass),valid=valid,fresh=vector(counts),total=vector(mass),
                strength=number(strength),**evaluate(item,layout,tiles)))
    return searches,candidates


def simulate(pop,rep,arrays,source):
    rng = np.random.default_rng([91001,(CAL+TEST).index(pop),rep])
    roles = draw_roles(rng,arrays[1][1].shape[1],source['masks'][int(pop in TEST)])
    layout = locations(rng,source['ranges'])
    panels = [hidden(rng,layout) for _ in range(2)]
    cache = versions(rng,layout,panels,arrays,roles,source['packed'])
    for mode in MODES:
        for world in WORLDS:
            tiles = {key:variants.get(world,variants['positive']) for key,variants in cache[mode].items()}
            yield measure(dict(pop=pop,rep=rep,mode=mode,world=world),tiles,layout)


def batch(pop):
    arrays = population(DATA,pop)
    searches,candidates = [],[]
    for rep in range(N):
        for s,c in simulate(pop,rep,arrays,DATA):
            searches.extend(s)
            candidates.extend(c)
    print('Finished',pop,flush=True)
    return searches,candidates


def run(args):
    DATA.update(prepare(args.panel,args.phased,args.plan))
    with mp.get_context('fork').Pool(args.workers) as pool:
        groups = pool.map(batch,CAL+TEST)
    save(args.output,dict(searches=[r for s,_ in groups for r in s],
                          candidates=[r for _,c in groups for r in c]))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('plan','panel','phased','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args())
