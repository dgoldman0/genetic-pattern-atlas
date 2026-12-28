"""Nominate a relationship using only discovery memberships and the supplied clues."""
from dataclasses import dataclass

import numpy as np

from settings import BUDGET
from graph import compose, extensions, links, weight

# Enumerate all nonempty, proper subsets in local sequence order.
BITS = np.array([8,4,2,1])
HIGH = (np.arange(1,15)[:,None] & BITS)>0
DIRECTIONS = HIGH-HIGH.mean(1,keepdims=True)
DIRECTIONS /= np.linalg.norm(DIRECTIONS,axis=1)[:,None]


@dataclass(frozen=True)
class Proposal:
    branch: object
    remote: tuple
    group: int
    score: float
    counts: tuple
    totals: tuple


def scores(counts,totals):
    return np.round(DIRECTIONS @ (counts/np.maximum(totals,1e-12)),10)


def choose(matrix,rule):
    if rule=='claim':
        return np.full(matrix.shape[1],9)
    if rule=='fixed':
        return np.where(matrix[8]>=0,9,6)
    return 1+matrix.argmax(0)


def project_group(group,left_reverse,right_reverse):
    cells = HIGH[group-1].reshape(2,2)
    if left_reverse:
        cells = cells[::-1]
    if right_reverse:
        cells = cells[:,::-1]
    return int(cells.ravel() @ BITS)


def shape(group):
    if group in (9,6):
        return 'diagonal'
    if group in (3,12):
        return 'left'
    if group in (5,10):
        return 'right'
    return 'exception'


class Search:
    """Materialize eligible comparisons once for any number of queries on the same graph."""
    def __init__(self,members,only_core=None,only_remote=None):
        self.branches = [b for b in extensions(members)
                         if only_core is None or b.core[:2]==only_core]
        self.keys = [(*key,i) for key,m in sorted(members.items())
                     if only_remote is None or key==only_remote for i in range(len(m))]
        self.core = np.array([b.core[:2] for b in self.branches],int).reshape(-1,2)
        self.remote = np.array([k[:2] for k in self.keys],int).reshape(-1,2)
        self.allowed = self.core[:,0,None]!=self.remote[None,:,0]
        self.ok = np.zeros_like(self.allowed)
        self.counts = np.zeros((len(self.branches),len(self.keys),4))
        self.totals = np.zeros_like(self.counts)
        if self.keys:
            remote = np.stack([weight(members,k).max(1) for k in self.keys])
            for i,b in enumerate(self.branches):
                _,_,valid,hits,total = links(compose(members,b),remote)
                self.ok[i] = valid & self.allowed[i]
                self.counts[i],self.totals[i] = hits.T,total.T
        self.matrix = scores(self.counts.reshape(-1,4).T,self.totals.reshape(-1,4).T)

    def nominate(self,core=None,remote=None,rule='open',exclude=None,branch=None,
                 preference=None):
        mask = self.allowed.copy()
        if core is not None:
            mask &= (self.core==core).all(1)[:,None]
        if remote is not None:
            mask &= (self.remote==remote).all(1)[None,:]
        if branch is not None:
            mask &= np.array([b==branch for b in self.branches],bool)[:,None]
        if exclude is not None:
            mask &= self.remote[None,:,0]!=exclude
        indices = np.flatnonzero(mask & self.ok)
        if not len(indices):
            return int(mask.sum()),0,[]
        grouping = choose(self.matrix[:,indices],rule)
        values = self.matrix[grouping-1,indices]
        order = np.argsort(-values,kind='stable')
        if preference is not None:
            # Reserve one slot for the proposed partner, leaving all others open.
            preferred = (self.remote[indices[order]%len(self.keys)]==preference).all(1)
            if preferred.any():
                pos = preferred.argmax()
                order = np.r_[order[pos],order[:pos],order[pos+1:]]
        short = []
        for j in order[:BUDGET]:
            i,k = divmod(int(indices[j]),len(self.keys))
            short.append(Proposal(self.branches[i],self.keys[k],int(grouping[j]),
                                  float(values[j]),tuple(self.counts[i,k]),tuple(self.totals[i,k])))
        return int(mask.sum()),len(indices),short


def replicate(item,fresh):
    x = compose(fresh,item.branch)
    y = weight(fresh,item.remote).max(1)[None,:]
    _,_,ok,count,total = links(x,y)
    values = scores(count,total)[:,0]
    value = float(values[item.group-1])
    # Hold the original grouping fixed. Only its signed direction is tested.
    strength = min(item.score,value) if ok[0] else -1.
    return strength,int(ok[0]),tuple(count[:,0]),tuple(total[:,0])


def plan(discovered,with_core,with_y,with_branch,with_pieces,x,y,decoy,primary,additional):
    """Freeze all discovery lists, including the continuation from Y, before replication."""
    a = discovered
    result = {}
    if primary:
        result.update(fixed_blind=a.nominate(rule='fixed'),
                      fixed_sites=a.nominate(core=x,remote=y,rule='fixed'),
                      blind=a.nominate(),x=a.nominate(core=x))
    result['y'] = a.nominate(remote=y)
    if primary:
        result.update(sites=a.nominate(core=x,remote=y),
                      x_sequence=with_core.nominate(),y_sequence=with_y.nominate(),
                      branch=with_branch.nominate(),pieces=with_pieces.nominate(),
                      claim=with_pieces.nominate(rule='claim'),
                      decoy=a.nominate(core=x,remote=decoy),
                      revise=a.nominate(core=x,preference=decoy))
    if additional:
        start = result['y'][2]
        result.update(extend_x=a.nominate(core=x,exclude=y[0]),
                      extend_branch=with_branch.nominate(exclude=y[0]),
                      follow_y=(a.nominate(branch=start[0].branch,exclude=y[0])
                                if start else (0,0,[])))
    return result
