"""Discover local sequence patterns from calls alone, then project frozen templates."""
from dataclasses import dataclass
import numpy as np


@dataclass
class Patterns:
    sequence: np.ndarray      # pattern by site, probability of allele one
    membership: np.ndarray    # pattern by observation by physical copy (one column if unresolved)
    prior: np.ndarray         # group frequencies for projection, including background


def exact(data, templates):
    return np.stack([(data==t).all(-1) for t in templates]).astype(float)


def draws(data):
    return (data==0).astype(float), (data==1).astype(float)


def evidence(p):
    # Probability of a sampled one from an unrelated diploid or a diploid
    # carrying respectively the zero or the one template allele.
    return .005+.99*p, .005+.495*p, .005+.495*(1+p)


def project(data,p,templates,prior):
    """One observed allele per marker. Missing markers contribute zero log contrast."""
    zeros, ones = draws(data)
    bg,lo,hi = evidence(p)
    q = lo+(hi-lo)*templates
    ll = zeros @ np.log((1-q)/(1-bg)).T + ones @ np.log(q/bg).T
    return responsibilities(ll,prior,(data>=0).sum(1)>=10)


def responsibilities(ll,prior,valid):
    weight = np.column_stack([np.zeros(len(ll)),ll])+np.log(prior)
    weight = np.exp(weight-weight.max(1,keepdims=True))
    weight /= weight.sum(1,keepdims=True)
    weight[~valid] = 0
    return weight[:,1:].T


def inferred(data,p):
    """Compete one or two recurring templates against the all-background model."""
    valid = (data>=0).sum(1)>=10
    if valid.sum()<8:
        return None
    zeros,ones = draws(data)
    bg,lo,hi = evidence(p)
    zero = zeros*np.log((1-lo)/(1-bg))+ones*np.log(lo/bg)
    one = zeros*np.log((1-hi)/(1-bg))+ones*np.log(hi/bg)
    genotype = (ones-(zeros+ones)*bg)/np.sqrt(bg*(1-bg))
    kernel = genotype @ genotype.T
    np.fill_diagonal(kernel,0)
    # A common copy attracts positive total similarity. Contrast between
    # two groups instead uses the leading centered direction.
    degree = kernel.sum(1)
    centered = kernel-kernel.mean(1,keepdims=True)
    centered -= centered.mean(0,keepdims=True)
    vector = np.linalg.eigh(centered)[1][:,-1]
    split = vector > np.median(vector[valid])
    starts = [np.where(degree>=np.median(degree[valid]),.98,.35)[None,:],
              np.array([split,~split],float)*.95]
    best, answer = 0., None
    for weights in starts:
        weights[:,~valid]=0
        k = len(weights)
        for step in range(8):
            pi = np.r_[valid.sum()-weights.sum(),weights.sum(1)]+1
            pi /= pi.sum()
            z0 = np.log1p(-p)+weights @ zero
            z1 = np.log(p)+weights @ one
            norm = np.logaddexp(z0,z1)
            seq = np.exp(z1-norm)
            if step<7:
                weights = project(data,p,seq,pi)
        # Integrated template evidence with a soft allocation and a
        # background class. Penalize extra frequency parameters.
        allocation = np.vstack([np.maximum(0,1-weights.sum(0)),weights])[:,valid]
        penalty = (allocation*np.log(np.maximum(allocation,1e-30)/pi[:,None])).sum()
        objective = norm.sum()-penalty-.5*k*np.log(valid.sum())
        if objective>best and weights.sum(1).min()>=8:
            best = objective
            answer = Patterns(seq,weights[:,:,None],pi)
    return answer


def learn(data,p):
    if len(p)<24:
        return None
    if data.ndim==2:
        result = inferred(data,p)
        if result is not None:
            result.membership[:,(data>=0).sum(1)<10]=np.nan
        return result
    # Count an exact phased pattern once per diploid even if both copies agree.
    distinct,inverse = np.unique(data.reshape(-1,len(p)),axis=0,return_inverse=True)
    labels = inverse.reshape(data.shape[:2])
    counts = np.bincount(labels.ravel(),minlength=len(distinct))
    dup = labels[labels[:,0]==labels[:,1],0]
    counts -= np.bincount(dup,minlength=len(distinct))
    keep = np.flatnonzero(counts>=8)
    if not len(keep):
        return None
    seq = distinct[keep].astype(float)
    return Patterns(seq,exact(data,seq),np.array([]))


def transfer(pattern,data,p):
    if pattern is None:
        return None
    if data.ndim==3:
        return exact(data,pattern.sequence)
    weights = project(data,p,pattern.sequence,pattern.prior)
    weights[:,(data>=0).sum(1)<10]=np.nan
    return weights[:,:,None]
