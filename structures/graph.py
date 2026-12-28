"""Search the pattern graph without planting labels, pedigree paths or validation data."""
from dataclasses import dataclass
from itertools import combinations
import numpy as np

from protocol import BUDGET, METHODS, WIDTH


@dataclass(frozen=True,order=True)
class Junction:
    # Each vertex is (chromosome, start on map, local sequence index).
    core: tuple
    left: tuple
    right: tuple


@dataclass(frozen=True)
class Candidate:
    branch: Junction
    remote: tuple
    joint: float
    pair: float
    counts: tuple
    mass: tuple

    @property
    def key(self):
        return self.branch,self.remote


def extensions(vertices):
    for (c,pos),core in sorted(vertices.items()):
        if (c,pos-WIDTH) not in vertices or (c,pos+WIDTH) not in vertices:
            continue
        for i in range(len(core)):
            for left in combinations(range(len(vertices[c,pos-WIDTH])),2):
                for right in combinations(range(len(vertices[c,pos+WIDTH])),2):
                    yield Junction((c,pos,i),tuple((c,pos-WIDTH,j) for j in left),
                                   tuple((c,pos+WIDTH,j) for j in right))


def weight(vertices,key):
    return vertices[key[:2]][key[2]]


def compose(vertices,branch):
    """A longer pattern is itself a vertex with support in the underlying observations."""
    x = weight(vertices,branch.core)
    members = [np.minimum(1,(weight(vertices,a)*x*weight(vertices,b)).sum(axis=1))
               for a in branch.left for b in branch.right]
    return np.nan_to_num(np.array(members))


def links(composite,remote):
    """Count co-occurrence of four compound patterns with each separate local pattern."""
    total = composite @ np.isfinite(remote).astype(float).T
    joint = composite @ np.nan_to_num(remote).T
    rates = joint/np.maximum(total,1e-12)
    contrast = (rates[0]-rates[1]-rates[2]+rates[3])/2
    def main(i,j,k,l):
        return ((joint[i]+joint[j])/np.maximum(total[i]+total[j],1e-12)
                -(joint[k]+joint[l])/np.maximum(total[k]+total[l],1e-12))
    pair = np.maximum(abs(main(0,1,2,3)),abs(main(0,2,1,3)))
    ok = (total.min(0)>=2-1e-9) & (total.sum(0)>=16-1e-9)
    return contrast,pair,ok,joint,total


def discover(vertices):
    """Enumerate every supported link, then seal two shortlists before replication."""
    all_keys = [(c,pos,i) for (c,pos),arr in sorted(vertices.items()) for i in range(len(arr))]
    short = {method:[] for method in METHODS}
    stats = dict(vertices=len(all_keys),junctions=0,examined=0,supported=0)
    if not all_keys:
        return short,stats
    remote = np.stack([weight(vertices,k).max(1) for k in all_keys])
    chrom = np.array([k[0] for k in all_keys])
    for branch in extensions(vertices):
        stats['junctions']+=1
        allowed = chrom!=branch.core[0]
        stats['examined']+=int(allowed.sum())
        values,pair,ok,joint,total = links(compose(vertices,branch),remote)
        eligible = np.flatnonzero(allowed & ok)
        stats['supported']+=len(eligible)
        for method,score in [('joint',abs(values)),('pair',pair)]:
            order = np.argsort(-np.round(score[eligible],10),kind='stable')[:BUDGET]
            for i in eligible[order]:
                short[method].append(Candidate(branch,all_keys[i],float(values[i]),float(pair[i]),
                                                tuple(joint[:,i]),tuple(total[:,i])))
    for method in METHODS:
        short[method].sort(key=lambda r:(-round(abs(getattr(r,method)),10),r.key))
        short[method] = short[method][:BUDGET]
    return short,stats


def confirm(candidate, fresh):
    """The validation sample cannot supply a missing candidate or change its orientation."""
    support = compose(fresh,candidate.branch)
    remote = weight(fresh,candidate.remote).max(1)[None,:]
    values,_,ok,joint,total = links(support,remote)
    strength = min(abs(candidate.joint),np.sign(candidate.joint)*values[0]) if ok[0] else -1.
    return float(strength),int(ok[0]),tuple(joint[:,0]),tuple(total[:,0])
