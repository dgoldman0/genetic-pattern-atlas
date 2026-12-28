"""Create anonymous, candidate-by-locus contrasts. Never pool a person's raw draws."""
import argparse
import multiprocessing as mp
from pathlib import Path

import numpy as np

from sources import (N_OUT, N_TEST, N_TRAIN, PINS, ROOT, TEST, TRAIN, checked,
                     dependencies, digest, read, read_plan, require)
from model import block_reduce, pair_llr_matrix
from partition import fit, scores
from score import FREQ_MODEL, load_tv_map, prepare, reference_counts, unpack_dosage
from study_io import save

DATA = {}


def local(contributors, candidates, block, mu, var, rare):
    """The two-copy, all-together, and best pair scores use exactly the same markers."""
    obs = (contributors == 0) | (contributors == 2)
    overlap = (((candidates == 0) | (candidates == 2)) & obs.any(axis=0)).sum(axis=1)
    eligible = (len(block) >= 40 and (obs.sum(axis=1) > 0).sum() >= 2)
    if not eligible:
        return overlap, np.zeros((3, len(candidates))), np.zeros(len(candidates), bool)
    fitted = fit(contributors, block, 8, mu, var, rare)
    two, one, _ = scores(fitted, candidates, block, 8)
    ll = pair_llr_matrix(contributors, candidates, mu, var)
    pair = block_reduce(ll, block, 8, rare).sum(axis=-1).max(axis=0)
    return overlap, np.stack([two, one, pair]), overlap >= 10


def records(case, slot, chrom, start, c, t, block, mu, var, rare):
    count, values, ok = local(c, t, block, mu, var, rare)
    require(np.isfinite(values).all(), 'Nonfinite contrasts')
    for i, (two, one, pair) in enumerate(values.T):
        yield dict(case=case, slot=slot, chrom=chrom, start=start, contributors=len(c),
                   markers=len(block), row=i, draws=int(count[i]), supported=int(ok[i]),
                   two=f'{two:.8f}', one=f'{one:.8f}', pair=f'{pair:.8f}')


def historical(index):
    case = DATA['plan']['cases'][index]
    result = []
    for slot, (chrom, start, who) in enumerate(case['loci']):
        cm, cols = DATA['tv'][chrom]
        lo, hi = np.searchsorted(cm, [start,start+8])
        cols = cols[lo:hi]
        ref = DATA['plan']['refs'][case['cohort']]
        candidates = case['targets'] + case['search']
        all_rows = who + candidates + ref + case['hidden']
        require(len(all_rows) == len(set(all_rows)), 'Repeated role')
        if not len(cols):
            # No markers survive the physical exclusions. Preserve the entire
            # candidate roster as unsupported without asking for frequencies.
            result.extend(records(index, slot, chrom, start, np.empty((len(who),0)),
                                  np.empty((len(candidates),0)), cols, None, None, None))
            continue
        counts = reference_counts(unpack_dosage(DATA['packed'], np.array(ref), cols))
        f = prepare(counts, mode='integrated', model=FREQ_MODEL)
        use = f.eligible & (f.common | (counts.minor_profiles >= 2))
        block = np.floor(cm[lo:hi][use]-start).astype(int)
        def fetch(rows):
            return unpack_dosage(DATA['packed'], np.array(rows), cols[use])
        result.extend(records(index, slot, chrom, start, fetch(who), fetch(candidates),
                              block, f.mean[use], f.variance[use], ~f.common[use]))
    return result


def genomes(pop, chromosomes):
    """Cache read-only 1000 Genomes rows within one population batch."""
    result = {}
    for chrom in chromosomes:
        name = f'{pop}{chrom}.npz'
        path = DATA['phased']/name
        checked(path.read_bytes(), DATA['array_pins'][name])
        with np.load(path) as z:
            pos = DATA['positions'][chrom]
            keep = z['tv'].astype(bool) & np.isin(z['bp'], list(pos))
            cols = np.array([pos[x] for x in z['bp'][keep]], dtype=int)
            result[chrom] = (z['cm'][keep], z['hap'][keep], (z['ac'][keep]+.5)/81, cols)
    return result


def observed(a, b, take, flip, mask):
    allele = np.where(take, a, b) ^ flip
    return np.where(mask, 2*allele, 3).astype(np.uint8)


def simulated(pop):
    training = pop in TRAIN
    n = N_TRAIN if training else N_TEST
    pi = (TRAIN+TEST).index(pop)
    arrays = genomes(pop, range(1,23))
    result = []
    for rep in range(n):
        rng = np.random.default_rng([90901, pi, rep])
        chroms = rng.choice(np.arange(1,23), 8, replace=False)
        people = rng.choice(DATA['plan']['masks'][int(not training)], 9 + N_OUT, replace=False)
        donors = rng.choice(arrays[1][1].shape[1], 11 + N_OUT, replace=False)
        for slot, chrom in enumerate(chroms):
            arm = slot//4
            cm, h, freq, cols = arrays[chrom]
            start = rng.choice(DATA['starts'][chrom])
            lo, hi = np.searchsorted(cm, [start,start+8])
            block = np.floor(cm[lo:hi]-start).astype(int)
            a = h[lo:hi, donors].transpose(1,2,0)
            mu = freq[lo:hi]
            var = mu*(1-mu)*(.015+.985/82)
            rare = np.minimum(mu, 1-mu) < .05
            x, y = a[arm]
            k = int(rng.integers(2,5))
            labels = rng.permutation([0,1] + rng.integers(2, size=k-2).tolist())
            use = np.r_[4*arm:4*arm+k, 8:9+N_OUT]
            masks = unpack_dosage(DATA['packed'], people[use], cols[lo:hi]) != 3
            take = rng.random(masks.shape) < .5
            flip = rng.random(masks.shape) < .005
            shared = a[arm,labels]
            c = observed(shared, a[2+4*arm:2+4*arm+k,1], take[:k], flip[:k], masks[:k])
            # Same candidate, mask, background, draws and errors in all counterfactuals.
            base, other = a[10]
            match = (x,y)[rng.integers(2)]
            def draw(source):
                return observed(source, other, take[k], flip[k], masks[k])
            outside = observed(a[11:,0], a[11:,1], take[k+1:], flip[k+1:], masks[k+1:])
            targets = np.vstack([draw(base), draw(match), draw(np.where(block < 6, match, base)),
                                 outside])
            result.extend(records(f'{pop}-{rep}', slot, chrom, start, c, targets, block, mu, var, rare))
    return result


def initialize(plan, panel, phased):
    dependencies()
    for name in ('panel.tsv','markers.snp','panel.npz'):
        pin = PINS['merged_45panel/'+name]
        path = panel/name
        require(path.stat().st_size == int(pin['bytes']) and digest(path) == pin['sha256'], name)
    ids = [r['genetic_id'] for r in read(panel/'panel.tsv')]
    with np.load(panel/'panel.npz') as z:
        require(z['genetic_id'].tolist() == ids, 'Panel order')
        require(str(z['snp_sha256']) == PINS['merged_45panel/markers.snp']['sha256'], 'Marker map')
        packed = z['packed_mat']
    packed.setflags(write=False)
    tv = load_tv_map(panel/'markers.snp')
    with (panel/'markers.snp').open() as f:
        bp = np.fromiter((int(line.split()[3]) for line in f), dtype=int)
    positions = {c:dict(zip(bp[cols],cols)) for c, (_,cols) in tv.items()}
    index = ROOT.parent/'calibration/evidence/panel'
    starts = {int(r['chrom']):np.arange(int(r['start']),int(r['end'])-7,8)
              for r in read(index/'alignment.tsv')}
    DATA.update(plan=plan, packed=packed, tv=tv, positions=positions, starts=starts,
                phased=phased, array_pins={r['file']:r for r in read(index/'arrays.tsv')})


def run(args):
    plan = read_plan(args.plan)
    initialize(plan, args.panel, args.phased)
    meta = [dict(case=i, kind=c['kind'], cohort=c['cohort'], group=c['group'],
                 minus=c['minus'], unlinked=c['unlinked'], distinct=c['distinct'],
                 site=','.join(map(str,c['site'])), n=len(c['search']),
                 contacts=','.join(str(x) for row in c['contacts'] for x in row))
            for i,c in enumerate(plan['cases'])]
    save(args.output/'cases', 'cases.tsv.gz', meta)
    with mp.get_context('fork').Pool(args.workers) as pool:
        def write(name, batches):
            save(args.output/name, name+'.tsv.gz', [row for batch in batches for row in batch])
        write('train', pool.map(simulated, TRAIN, chunksize=1))
        write('test', pool.map(simulated, TEST, chunksize=1))
        write('historical', pool.map(historical, range(len(plan['cases'])), chunksize=1))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for arg in ('plan','panel','phased','output'):
        cli.add_argument(arg, type=Path)
    cli.add_argument('--workers', type=int, required=True)
    run(cli.parse_args())
