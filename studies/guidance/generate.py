"""Fresh matched panels with two independently assigned distant relationships."""
from dataclasses import dataclass

import numpy as np

from settings import (CAL, TEST, N, MODES, SIZE, MAIN, NULL, EXTRA, WIDTH, require)
from layout import hidden, locations, sample
from material import chromosome, draw_roles
from vertices import Patterns, learn, transfer


@dataclass
class Truth:
    x: tuple
    y: tuple
    z: tuple
    decoy: tuple
    groups: dict


@dataclass
class Local:
    pattern: object
    fresh: object
    truth: tuple


def assignment(rng,labels,x,group):
    """Preserve 24 occurrences. Draw independently inside each combination and outside X."""
    c,pos = x
    cells = [a & b for a in labels[c,pos-WIDTH] for b in labels[c,pos+WIDTH]]
    high = np.array([bool(group & bit) for bit in (8,4,2,1)])
    low = {1:3,2:2,3:1}[int(high.sum())]
    amounts = list(low+6*high)
    amounts.append(24-sum(amounts))
    y = np.zeros(SIZE,bool)
    for cell,n in zip(cells+[~labels[x][0]],amounts,strict=True):
        y[rng.choice(np.flatnonzero(cell),n,replace=False)] = True
    require(y.sum()==24,'Y frequency')
    return y


def designs(rng,layout,pi,rep):
    """Randomly permute a balanced roster of side and exceptional forms in each population."""
    shuffle = np.random.default_rng([92002,pi])
    def rotate(options):
        return int(shuffle.permutation(np.tile(options,N//len(options)))[rep])
    groups = dict(positive=9,negative=6,axis=rotate([3,5,10,12]),
                  exception=rotate([1,2,4,8,14,13,11,7]),balanced=0,random=0,
                  extra=rotate([1,2,4,8,14,13,11,7]),sham=0)
    spares = [c for c in layout.plan if c not in (layout.core[0],layout.remote[0])]
    z,w = map(int,rng.choice(spares,2,replace=False))
    return Truth(layout.core,layout.remote,(z,layout.plan[z][2]),(w,layout.plan[w][2]),groups)


def reference(a,b,templates,p):
    """A supplied sequence informs allele probabilities only. No supplied occurrences."""
    if len(p)<24:
        return None
    k = len(templates)
    pattern = Patterns(templates.astype(float),None,np.full(k+1,1/(k+1)))
    pattern.membership = transfer(pattern,a,p)
    return pattern,transfer(pattern,b,p)


def fit(a,b,p,templates,label,provide):
    learned = learn(a,p)
    truth = (templates,label,p) if templates is not None else None
    local = None if learned is None else Local(learned,transfer(learned,b,p),truth)
    ref = reference(a,b,templates,p) if provide else None
    return local,None if ref is None else Local(*ref,truth)


def panels_for(rng,layout,truth):
    panels = []
    for _ in range(2):
        local,ys = hidden(rng,layout)
        for name in ('axis','exception'):
            ys[name] = assignment(rng,local,truth.x,truth.groups[name])
        zs = dict(positive=local[truth.z][0],sham=rng.permutation(local[truth.z][0]),
                  extra=assignment(rng,local,truth.x,truth.groups['extra']))
        panels.append((local,ys,zs))
    return panels


def simulate(pop,rep,arrays,source):
    pi = (CAL+TEST).index(pop)
    rng = np.random.default_rng([92001,pi,rep])
    roles = draw_roles(rng,arrays[1][1].shape[1],source['masks'][int(pop in TEST)])
    layout = locations(rng,source['ranges'])
    truth = designs(rng,layout,pi,rep)
    panels = panels_for(rng,layout,truth)
    cache = {mode:{} for mode in MODES}
    visible,possible = 0,0
    for c,(positions,mid,other) in layout.plan.items():
        cm,donors,freq,sides = chromosome(arrays[c],roles,source['packed'],rng)
        for pos in positions:
            key = c,pos
            # The last two cM of every interval are excluded from all study operations.
            i,j = np.searchsorted(cm,[pos,pos+6])
            block = {mid-WIDTH:(0,2),mid:(2,3),mid+WIDTH:(3,5),other:(5,6)}.get(pos)
            templates = donors[slice(*block),i:j] if block else None
            variants = (MAIN+NULL if key==truth.y else
                        ('positive',)+EXTRA if key==truth.z else ('positive',))
            provide = key==truth.y or (c==truth.x[0] and abs(pos-mid)<=WIDTH)
            inputs = {name:[] for name in variants}
            for (labels,ys,zs),(base,main,single,mask) in zip(panels,sides):
                choose = rng.random((SIZE,j-i))<.5
                errors = rng.random((SIZE,j-i))<.005
                homolog = single if pos==other else main
                visible += int(mask[:,i:j].sum())
                possible += mask[:,i:j].size
                for name in variants:
                    tag = (ys[name][None,:] if key==truth.y else
                           zs[name][None,:] if key==truth.z else labels.get(key))
                    dip = base[:,:,i:j].copy()
                    if block:
                        for seq,rows in zip(templates,tag,strict=True):
                            dip[rows,homolog[rows]] = seq
                    obs = np.where(mask[:,i:j],sample(dip,choose,errors),-1)
                    inputs[name].append((dip,obs,tag))
            for mi,mode in enumerate(MODES):
                cache[mode][key] = {name:fit(a[mi],b[mi],freq[i:j],templates,b[-1],provide)
                                    for name,(a,b) in inputs.items()}
    return truth,cache,visible,possible
