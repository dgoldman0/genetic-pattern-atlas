"""Compare recurrence on one route, two intersecting routes and incidental sharing."""
from itertools import groupby, product

import numpy as np

from sources import N_OUT, N_TEST, N_TRAIN, TEST, TRAIN, require
from study_io import load

LOCAL = ('two', 'one', 'pair')
SUBSETS = np.array([s for s in product((0,1), repeat=4) if sum(s) >= 2], float)
CROSS = [0,5,2,7,4,1,6,3]


def matrices(folder, stage, meta=None):
    """Rows are people or paired counterfactuals, columns are distinct chromosomes."""
    data = load(folder/stage, stage+'.tsv.gz')
    if stage == 'historical':
        expected = list(meta)
    else:
        pops, n = (TRAIN,N_TRAIN) if stage == 'train' else (TEST,N_TEST)
        expected = [f'{pop}-{i}' for pop in pops for i in range(n)]
    groups = groupby(data, key=lambda r:r['case'])
    for name, (actual, batch) in zip(expected, groups, strict=True):
        require(name == actual, 'Case sequence')
        if meta is None:
            size, slots = 3+N_OUT, 8
        else:
            kind = meta[name]['kind']
            size = int(meta[name]['n']) + (2 if kind == 'paired' else 1)
            slots = 4 if kind in ('single','grand') else 8
        records = list(batch)
        require(len(records) == size*slots and
                len({r['chrom'] for r in records}) == slots, 'Missing or overlapping loci')
        values = np.empty((size, slots, 4))
        for j,r in enumerate(records):
            s, i = divmod(j,size)
            require(int(r['slot']) == s and int(r['row']) == i and
                    all(records[s*size][k] == r[k] for k in ('chrom','start','contributors','markers')),
                    'Local records out of order')
            require(2 <= int(r['contributors']) <= 4 and 0 <= int(r['draws']) <= int(r['markers'])
                    and (r['supported']=='0' or (r['supported']=='1' and
                         int(r['draws']) >= 10 and int(r['markers']) >= 40)), 'Marker support')
            values[i,s] = [r[k] for k in (*LOCAL,'supported')]
        require(np.isfinite(values).all(), 'Nonfinite local score')
        yield name, values


def calibrate(train):
    """Balanced logistic calibration on matched positive and negative draws."""
    pairs = np.concatenate([x[:2].transpose(1,0,2) for _, x in train])
    require(np.array_equal(pairs[:,0,3], pairs[:,1,3]), 'Unmatched masks')
    sample = pairs[pairs[:,0,3]==1]
    y = np.tile([0., 1.], len(sample))
    estimates = []
    for j, name in enumerate(LOCAL):
        x = np.column_stack([np.ones(len(y)), sample[:,:,j].reshape(-1)])
        coef = np.zeros(2)
        for _ in range(30):
            p = 1/(1+np.exp(-np.clip(x @ coef, -40, 40)))
            h = (x.T * (p*(1-p))) @ x + np.eye(2)
            change = np.linalg.solve(h, x.T @ (y-p)-coef)
            coef += change
            if np.linalg.norm(change) < 1e-10:
                break
        require(np.linalg.norm(change)<1e-8 and coef[1]>0, 'Calibration convergence or direction')
        estimates.append(dict(local=name, loci=len(pairs), supported=len(sample),
                              intercept=f'{coef[0]:.10f}', slope=f'{coef[1]:.10f}'))
    return estimates


def repeat(z):
    """Log ratio for at least two represented loci versus zero or one."""
    positive = np.exp(z @ SUBSETS.T).mean(axis=-1)
    incidental = .8 + .05*np.exp(z).sum(axis=-1)
    return np.log(positive / incidental)


def methods(data, coefficients):
    """Return scores and eligibility by person and route. Missing evidence has ratio one."""
    n = len(data)
    a, b = np.array([[float(r['intercept']),float(r['slope'])] for r in coefficients]).T
    seen = data[:,:,3].astype(bool)
    z = np.where(seen[:,:,None], (a+b*data[:,:,:3]).clip(-8,8), 0.)
    ok = seen.reshape(n,-1,4).sum(-1) >= 2
    for j,name in enumerate(LOCAL):
        yield name, repeat(z[:,:,j].reshape(n,-1,4)), ok
    two = z[:,:,0].reshape(n,-1,4)
    yield 'peak', np.where(seen.reshape(n,-1,4), two, -np.inf).max(-1), ok
    yield 'hard', (two >= np.log(9)).sum(-1).astype(float), ok
    additive = (np.logaddexp(0, two) - np.log(2)).sum(-1)
    yield 'add', additive, ok
    if two.shape[1] == 2:
        swapped = z[:,CROSS,0].reshape(n,2,4)
        yield 'cross', repeat(swapped), seen[:,CROSS].reshape(n,2,4).sum(-1) >= 2
        # A person-level score keeps all eight loci but forgets their grouping.
        yield 'flat', np.repeat(additive.sum(-1, keepdims=True), 2, axis=1), ok


def thresholds(train, coef):
    maxima = {}
    for _, x in train:
        for name, s, ok in methods(x[3:],coef):
            maxima.setdefault(name,[]).append(np.where(ok,s,-np.inf).max())
    result = []
    for name, values in maxima.items():
        require(np.isfinite(values).all(), 'No supported calibration candidates')
        cut = np.quantile(values,.95)
        result.append(dict(method=name, searches=len(values), cutoff=f'{cut:.10f}',
                           exceeded=sum(v > round(cut,10) for v in values)))
    return result


def scenarios(x):
    """No new fitting. Each selected locus takes exactly one of the candidate records."""
    for name, a, b in [('background',0,0), ('isolated',1,1), ('sparse',2,0), ('left',4,0),
                       ('right',0,4), ('extra',4,1), ('balanced',2,2), ('full',4,4)]:
        mask = np.r_[np.arange(4)<a, np.arange(4)<b]
        yield name, np.where(mask[:,None], x[1], x[0])
    yield 'partial', x[2]


def ranking(scores, eligible, i, outside):
    """First place requires a unique winner. Give average reciprocal credit for ties."""
    rivals = scores[outside][eligible[outside]]
    if not eligible[i] or len(rivals) < N_OUT//2:
        return 0, 0, 0., 0
    higher, ties = int((rivals>scores[i]).sum()), int((rivals==scores[i]).sum())
    rr = sum(1/(1+higher+j) for j in range(1+ties))/(ties+1)
    return 1, int(higher+ties==0), rr, int(ties>0)
