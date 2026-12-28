"""Score the two-copy carrier model and contemporaneously reproduce the frozen baselines."""
import argparse
from pathlib import Path

import numpy as np

from data import DATA, cases, metadata, region
from model import DRIFT, ERROR, score_locus
from partition import fit, scores
from study_io import save


def simulate(c, t, outside, mu, block, seed):
    """One latent parental copy has a single representative, the other has k-1."""
    rng = np.random.default_rng(seed)
    m = (1-DRIFT)/DRIFT
    p = rng.beta(m*mu, m*(1-mu))

    def background(shape):
        return rng.random(shape) < p

    def person(h, mask):
        y = np.where(rng.random(mask.shape) < .5, h, background(mask.shape))
        y ^= rng.random(mask.shape) < ERROR
        return np.where(mask, 2*y, 3).astype('uint8')

    x, y = background((2, len(p)))
    sources = np.tile(x, (len(c), 1))
    sources[rng.integers(len(c))] = y
    contributors = person(sources, c != 3)
    decoys = person(background(outside.shape), outside != 3)
    # Matched background, sampled copy, damage and mask for both children and controls.
    other, new = background((2, len(p)))
    draw = rng.random(len(p)) < .5
    flip = rng.random(len(p)) < ERROR

    def child(h):
        return np.where(t != 3, 2*(np.where(draw, h, other) ^ flip), 3).astype('uint8')

    return contributors, decoys, child(x), child(y), child(np.where(block < 8, x, y)), child(new)


def evaluate(meta, kind, c, targets, decoys, params, same):
    block, width, mu, var, rare = params
    candidate = np.vstack([*targets, decoys])
    methods, _ = score_locus(c, candidate, *params)
    fitted = fit(c, *params)
    joint, single, _ = scores(fitted, candidate, block, width)
    methods.update(one=single, two=joint)
    for method, v in methods.items():
        target, half, near, *extra = v[:len(targets)]
        d = v[len(targets):]
        def f(x):
            return format(x, '.8f')
        yield dict(**meta, kind=kind, method=method, n=len(d), rank=1+int((d > target).sum()),
                   ties=int((d == target).sum()), score=f(target), decoy=f(d.max()),
                   site=f(d[same].max()) if same.any() else '.', half=f(half), near=f(near),
                   switch=f(extra[0]) if extra else '.', null=f(extra[1]) if extra else '.')


def trial(task):
    track, case, _ = task
    c, t, decoys, reserve, params = region(case)
    block, _, mu, _, _ = params
    same = np.array([bool(case['target_site']) and site == case['target_site']
                     for site in DATA['pools'][case['cohort']]['search_sites']])
    meta = dict(**metadata(task), markers=len(block), contributors=len(c))
    if len(block) < 40 or not (t != 3).any() or (c != 3).any(1).sum() < 2:
        raise ValueError('Coverage differs from the pinned fully supported roster')
    half, near = (np.where(block < b, t, reserve[0]) for b in (8, 14))
    result = list(evaluate(meta, 'observed', c, [t, half, near], decoys, params, same))
    if track == 'parent_withheld':
        sim, pool, x, y, switch, new = simulate(c, t, decoys, mu, block, [90701, case['case']])
        for name, child in [('majority', x), ('minority', y)]:
            half, near = (np.where(block < b, child, new) for b in (8, 14))
            result.extend(evaluate(meta, name, sim, [child, half, near, switch, new], pool, params, same))
    return result


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('plan', 'panel', 'output'):
        cli.add_argument(name, type=Path)
    cli.add_argument('--workers', type=int, required=True)
    a = cli.parse_args()
    save(a.output, 'search.tsv.gz', cases(trial, a.plan, a.panel, a.workers))
