"""Matched synthetic memberships. These objects are accessible only to generator and scorer."""
from dataclasses import dataclass
from itertools import product
import numpy as np

from protocol import SIZE, TILES, WIDTH, require


@dataclass
class Layout:
    core: tuple
    remote: tuple
    plan: dict


def locations(rng, ranges):
    positions = {}
    for c,(start,end) in ranges.items():
        base = int(rng.integers(start,end-WIDTH*TILES+1))
        tiles = [base+WIDTH*i for i in range(TILES)]
        mid = int(rng.integers(1,TILES-1))
        other = int(rng.choice(tiles[:mid-1]+tiles[mid+2:]))
        positions[c] = tiles,tiles[mid],other
    a,b = map(int,rng.choice(list(positions),2,replace=False))
    return Layout((a,positions[a][1]), (b,positions[b][2]), positions)


def balanced_decoy(rng,groups,counts,labels):
    """Give all four switching strata the same multiset, independently permuted."""
    chosen = np.zeros(len(counts),int)
    for _ in range(6):
        available = np.maximum(0,np.array(counts)//4-chosen)
        chosen[rng.choice(len(counts),p=available/available.sum())]+=1
    common = np.repeat(labels,chosen)
    out = np.empty(SIZE,int)
    for g in groups:
        out[g] = rng.permutation(common)
    remaining = np.setdiff1d(np.arange(SIZE),np.concatenate(groups))
    out[remaining] = rng.permutation(np.repeat(labels,np.array(counts)-4*chosen))
    return out


def hidden(rng,layout):
    """One row index is one synthetic diploid. Four classes are AC, AD, BC and BD."""
    order = rng.permutation(SIZE)
    cells = order[:40].reshape(4,10)
    code = np.full(SIZE,-1)
    code[order[:40]] = np.repeat(np.arange(4),10)
    groups = [cells[ix,s:s+3].ravel() for ix in ([0,3],[1,2]) for s in (0,3)]
    common = np.r_[cells[:,6:8].ravel(),order[40:44]]
    worlds = {}
    for name,idx in [('positive',(0,1)),('negative',(2,3)),('balanced',(0,2))]:
        y = np.zeros(SIZE,bool)
        y[np.r_[common,groups[idx[0]],groups[idx[1]]]]=True
        worlds[name] = y
    worlds['random'] = rng.permutation(worlds['balanced'])
    worlds['opposite'] = worlds['positive']
    local = {}
    for c,(_,mid,ypos) in layout.plan.items():
        labels = (code if c==layout.core[0] else
                  balanced_decoy(rng,groups,[10,10,10,10,8],[0,1,2,3,-1]))
        local[c,mid] = (labels>=0)[None,:]
        local[c,mid-WIDTH] = np.array([labels//2==i for i in range(2)])
        local[c,mid+WIDTH] = np.array([(labels>=0)&(labels%2==i) for i in range(2)])
        if c!=layout.remote[0]:
            local[c,ypos] = balanced_decoy(rng,groups,[24,24],[0,1])[None,:].astype(bool)
    # One changed column. Its count and all its intersections with every
    # other primitive column suffice to verify equality of all pair tables.
    states = np.vstack([np.ones(SIZE,bool),*local.values()]).astype(int)
    margin = states @ worlds['positive']
    for name,amount in [('positive',8),('negative',2),('balanced',5)]:
        y = worlds[name]
        require(np.array_equal(states @ y,margin), 'Pair margins changed')
        require(y[cells].sum(1).tolist()==[amount,10-amount,10-amount,amount], 'Wrong interaction')
    return local,worlds


def swap_right(data):
    """Change the physical phasing without changing a single unordered genotype."""
    return data[:,::-1,:]


def phase_control(a,b):
    return np.array_equal(a.sum(1),b.sum(1))


def sample(dip,choose,errors):
    return np.where(choose,dip[:,0],dip[:,1]) ^ errors
