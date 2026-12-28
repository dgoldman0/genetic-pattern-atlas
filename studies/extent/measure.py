"""Paired known paths and conditional historical extensions beyond the frozen 16 cM search."""
import argparse
import multiprocessing as mp
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'copies'))
from study_io import checked, compact, digest, load, read, require, save
from data import DATA, initialize, metadata, region, unpack_dosage
from summary import thresholds, PARENT
from connect import brier, classify, core, evidence, overlap

POPS = ('CHB', 'FIN', 'GIH', 'LWK')
KINDS = ('same', 'other', 'absent', 'half', 'replacement')
REPS = 12


def require_pins():
    copies = ROOT.parent / 'copies'
    require(digest(copies/'checksums.sha256') ==
            'b6011305e1b959d11ff4d0dbd5d06699676ba6735311322680053f377ff53aef', 'Search code')
    compact(copies)
    inputs = ROOT.parent/'flanks/inputs.tsv'
    require(digest(inputs) == 'c962fb8806aa2c1ba0fc99a8ac8adb7a16c1b26af51aeccece0e930b8ff83c6a',
            'Phased input pins')
    for r in read(inputs):
        if r['file'].startswith('calibration/'):
            checked((ROOT.parent / r['file']).read_bytes(), r)


def historical(task):
    _, case, _ = task
    ix = case['case']
    original, tau = DATA['cutoffs'][ix]
    c, t, pool, _, params = region(case)
    scores, q = core(c, np.vstack([t, pool]), params)
    require(format(scores[0], '.8f') == original['score']
            and format(scores[1:].max(), '.8f') == original['decoy']
            and int(original['rank']) == 1+int((scores[1:] > scores[0]).sum()), 'Core search')
    called = np.round(scores, 8) > tau
    eligible = overlap(c, np.vstack([t, pool])).sum(1) >= 10
    out = []
    for side, offset in [('left', -8), ('right', 16)]:
        sc, st, outside, reserve, sp = region(case, offset, 8)
        candidates = np.vstack([st, outside, reserve[0]])
        obs = overlap(sc, candidates).sum(1)
        supported = np.r_[eligible, eligible[0]] & (obs >= 10)
        same, other = evidence(np.concatenate([q, q[:1]]), sc, candidates, sp)
        any_copy, linked, reverse = classify(same, other)
        losses = brier(q[0], sc, st, sp) if eligible[0] else ['.']*3
        decoy = called[1:] & supported[1:-1]
        out.append(dict(**metadata(task), side=side, core_called=int(called[0]),
                        core_outside=int(called[1:].any()), draws=int(obs[0]), supported=int(supported[0]),
                        any_copy=int(any_copy[0] and supported[0]), same=int(linked[0] and supported[0]),
                        other=int(reverse[0] and supported[0]), reserve_n=int(supported[-1]),
                        reserve=int(linked[-1] and supported[-1]), outside_n=int(decoy.any()),
                        outside_link=int((decoy & linked[1:-1]).any()),
                        linked_loss=losses[0], reset_loss=losses[1], background_loss=losses[2]))
    return out


def draw_trial(hap, masks, blocks, rng):
    """Matched potential outcomes on the two sides. Only the designated shared alleles vary."""
    idx = rng.choice(hap.shape[1], 9, replace=False)
    x, y, z, u, *others = hap[:, idx, rng.integers(2, size=len(idx))].T
    take = rng.random(masks.shape) < .5
    error = rng.random(masks.shape) < .005
    def observed(sources):
        alleles = np.where(take, np.array(sources), others) ^ error
        return np.where(masks, 2*alleles, 3).astype('uint8')
    half = np.where((blocks >= 4) & (blocks < 28), x, z)
    return [observed([x, x, y, y, a]) for a in (x, y, z, half)] + [observed([u, u, y, y, u])]


def simulation(task):
    pi, chrom = task
    name = POPS[pi] + str(chrom) + '.npz'
    path = DATA['phased'] / name
    checked(path.read_bytes(), DATA['arrays'][name])
    start = DATA['mid'][chrom]-16
    index = DATA['positions'][chrom]
    with np.load(path) as z:
        blocks = np.floor(z['cm']-start).astype(int)
        ok = (blocks >= 0) & (blocks < 32) & z['tv'].astype(bool)
        ok &= np.isin(z['bp'], list(index))
        cols = np.array([index[b] for b in z['bp'][ok]], int)
        hap, blocks = z['hap'][ok], blocks[ok]
        mu = (z['ac'][ok] + .5)/81
    var = mu*(1-mu)*(.015+.985/82)
    rare = np.minimum(mu, 1-mu) < .05

    def locus(lo, width):
        use = (blocks >= lo) & (blocks < lo+width)
        return use, (blocks[use]-lo, width, mu[use], var[use], rare[use])

    middle, params = locus(8, 16)
    sides = [('left', *locus(0, 8)), ('right', *locus(24, 8))]
    out = []
    for rep in range(REPS):
        rng = np.random.default_rng([90801, pi, chrom, rep])
        people = rng.choice(DATA['masks'], 5, replace=False)
        masks = unpack_dosage(DATA['packed'], people, cols) != 3
        trials = draw_trial(hap, masks, blocks, rng)
        center = trials[0][:, middle]
        enough = overlap(center[:-1], center[-1]).sum() >= 10
        _, q = core(center[:-1], center[-1:], params)
        for side, use, args in sides:
            draws = [a[:, use] for a in trials]
            n = int(overlap(draws[0][:-1], draws[0][-1]).sum())
            a, b = evidence(q, draws[0][:-1], np.stack([x[-1] for x in draws[:4]]), args)
            u, v = evidence(q, draws[4][:-1], draws[4][-1:], args)
            for kind, same, other in zip(KINDS, np.r_[a, u], np.r_[b, v], strict=True):
                out.append(dict(pop=POPS[pi], chrom=chrom, rep=rep, side=side, kind=kind,
                                supported=int(enough and n >= 10), draws=n,
                                same=format(same, '.15g'), other=format(other, '.15g')))
    return out


def run(a):
    require_pins()
    tasks = [t for t in initialize(a.plan, a.panel) if t[0] == PARENT]
    require((a.search/'archives.tsv').read_bytes() == (ROOT.parent/'copies/evidence/archives.tsv').read_bytes(),
            'Original two-copy archive')
    records = sorted((r for r in load(a.search, 'search.tsv.gz') if r['track'] == PARENT
                      and r['kind'] == 'observed' and r['method'] == 'two'), key=lambda r: int(r['case']))
    tau = thresholds(np.array([float(r['decoy']) for r in records]), np.array([r['group'] for r in records]))
    DATA['cutoffs'] = list(zip(records, tau))
    panel = ROOT.parent/'calibration/evidence/panel'
    DATA['mid'] = {int(r['chrom']): (int(r['start'])+int(r['end']))//2 for r in read(panel/'alignment.tsv')}
    DATA['arrays'] = {r['file']: r for r in read(panel/'arrays.tsv')}
    DATA['phased'] = a.phased
    DATA['masks'] = sorted({i for p in DATA['pools'].values() for i in p['ref_rows']})
    require(len(DATA['masks']) == 2238, 'Missingness roster')
    with (a.panel/'markers.snp').open() as f:
        bp = np.fromiter((int(line.split()[3]) for line in f), dtype=int)
    DATA['positions'] = {c: dict(zip(bp[cols], cols)) for c, (_, cols) in DATA['tv'].items()}
    with mp.get_context('fork').Pool(a.workers) as pool:
        history = pool.map(historical, tasks, chunksize=1)
        simulations = pool.map(simulation, [(p, c) for p in range(4) for c in range(1, 23)], chunksize=1)
    for name, batches in [('historical', history), ('simulation', simulations)]:
        save(a.output/name, name+'.tsv.gz', [row for group in batches for row in group])


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('plan', 'panel', 'search', 'phased', 'output'):
        cli.add_argument(name, type=Path)
    cli.add_argument('--workers', type=int, required=True)
    run(cli.parse_args())
