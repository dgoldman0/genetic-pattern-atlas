"""Score one fixed schedule. Public genotypes stay in memory on the compute host."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np

import paths
from evidence_io import ROOT, archive, checked, pins, rows, table

POPS = ('CHB', 'FIN', 'GIH', 'LWK')
REPLICATES = 24
WIDTHS = (2, 8, 16)
COUNTS = (1, 2, 4)


def load_panel(panel, plan):
    manifest = pins()
    for name in ('markers.snp', 'panel.tsv', 'panel.npz'):
        pin = manifest['merged_45panel/' + name]
        path = panel / name
        hasher = hashlib.sha256()
        with path.open('rb') as f:
            for part in iter(lambda: f.read(2**20), b''):
                hasher.update(part)
        if path.stat().st_size != int(pin['bytes']) or hasher.hexdigest() != pin['sha256']:
            raise ValueError('Changed panel input: ' + name)
    if plan['roster'] != manifest['merged_45panel/panel.tsv']['sha256']:
        raise ValueError('Selection used a different roster')
    markers = defaultdict(list)
    with (panel / 'markers.snp').open() as f:
        for i, line in enumerate(f):
            _, c, m, bp, a, b = line.split()
            c, bp = int(c), int(bp)
            if not 1 <= c <= 22 or (c == 6 and 25_000_000 <= bp <= 35_000_000):
                continue
            if c == 8 and 7_000_000 <= bp <= 13_000_000:
                continue
            if ''.join(sorted((a, b))) in ('AC', 'AT', 'CG', 'GT'):
                markers[c].append((float(m)*100, bp, i))
    roster = rows((panel / 'panel.tsv').read_bytes())
    with np.load(panel / 'panel.npz') as data:
        if data['genetic_id'].tolist() != [r['genetic_id'] for r in roster]:
            raise ValueError('Panel order')
        if str(data['snp_sha256']) != manifest['merged_45panel/markers.snp']['sha256']:
            raise ValueError('Marker order')
        packed = data['packed_mat']
    if packed.shape != (len(roster), (i + 4)//4):
        raise ValueError('Panel shape')
    return {c: np.asarray(sorted(m)).T for c, m in markers.items()}, packed


def unpack(packed, people, cols):
    return (packed[np.ix_(people, cols // 4)] >> (6 - 2 * (cols % 4)).astype('uint8')) & 3


def historical(cases, refs, chrom, markers, packed):
    cm, _, cols = markers
    cols = cols.astype(int)
    outside = unpack(packed, refs, cols)
    n = (outside != 3).sum(axis=0)
    freq = (np.where(outside == 3, 0, outside).sum(axis=0) / 2 + 0.5) / (n + 1)
    ok = (n >= 10) & (freq >= .05) & (freq <= .95)
    end = int(cm[-1])
    cm, cols, freq = cm[ok], cols[ok], freq[ok]
    for case in cases:
        raw = unpack(packed, case['order'], cols).T
        rng = np.random.default_rng([90602, case['family'], chrom])
        draws = np.where(raw == 1, rng.integers(2, size=raw.shape), (raw + 1)//2)
        for start in range(0, end - 27, 28):
            a, b, d, e = np.searchsorted(cm, start + np.array([0, 8, 20, 28]))
            left = draws[a:b]
            right = draws[d:e]
            def covered(window):
                return (window[:, 0] != 2) & (window[:, 1:] != 2).any(axis=1)
            usable = covered(right)
            nl, nr = int(covered(left).sum()), int(usable.sum())
            totals = dict.fromkeys(paths.METHODS, '.')
            if min(nl, nr) >= 10:
                prior = paths.left_posterior(left, freq[a:b], (cm[a:b]-start).astype(int))
                pred = paths.predict(prior, right[:, 1:], freq[d:e], (cm[d:e]-start-20).astype(int))
                losses = ((pred[usable] - right[usable, 0, None])**2).sum(axis=0)
                totals = {m: format(v, '.12g') for m, v in zip(paths.METHODS, losses, strict=True)}
            yield dict(family=case['family'], component=case['component'], cohort=case['cohort'],
                       chrom=chrom, start=start, left=nl, right=nr, **totals)


def generate(hap, mask, blocks, pairing, rng):
    """The hidden pairing only affects inheritance, never the supplied flank labels."""
    n = 5
    donors = rng.choice(hap.shape[1], 4+n, replace=False)
    alleles = hap[:, donors, rng.integers(2, size=len(donors))].T
    templates = np.where(blocks < 16, alleles[:2], alleles[2:4])
    path = np.zeros((n, 44), dtype=int)
    path[:, 0] = rng.integers(2, size=n)
    path[:, 1:] = rng.random((n, 43)) < paths.switch(1)
    path = np.cumsum(path, axis=1) % 2
    path[:, 28:] ^= pairing
    parent = np.take_along_axis(templates, path[:, blocks], axis=0)
    sampled = np.where(rng.random(mask.shape) < .5, parent, alleles[4:])
    sampled ^= (rng.random(mask.shape) < paths.ERROR).astype(sampled.dtype)
    return templates, np.where(mask, sampled, 2), int(path[4, 28] == 0)


def phased(folder, arrays, pop_index, chrom, mid, markers, packed, mask_rows):
    name = f'{POPS[pop_index]}{chrom}.npz'
    path = folder / name
    checked(path.read_bytes(), arrays[name])
    _, bp, columns = markers
    index = dict(zip(bp.astype(int), columns.astype(int)))
    with np.load(path) as z:
        blocks = np.floor(z['cm'] - mid + 22).astype(int)
        physical = z['bp']
        use = z['tv'].astype(bool) & ((blocks < 16) | (blocks >= 28)) & (blocks >= 0) & (blocks < 44)
        use &= np.isin(physical, bp)
        blocks = blocks[use]
        columns = np.array([index[x] for x in physical[use]], int)
        hap = z['hap'][use]
        freq = (z['ac'][use] + .5) / 81
    for rep in range(REPLICATES):
        rng = np.random.default_rng([90601, pop_index, chrom, rep])
        mask = unpack(packed, rng.choice(mask_rows, 5, replace=False), columns) != 3
        templates, calls, child = generate(hap, mask, blocks, rep % 2, rng)
        messages = paths.flank_messages(templates, calls[:4], freq, blocks)
        left_index = blocks < 16
        query = paths.flank_messages(templates[:, left_index], calls[4:, left_index],
                                     freq[left_index], blocks[left_index])
        for width in WIDTHS:
            left = paths.local_copy(messages[:, 16-width:16])
            right = paths.local_copy(messages[:, 28:28+width][:, ::-1])
            forecast = paths.to_right(paths.local_copy(query[:, 16-width:16]))[0]
            for count in COUNTS:
                prob = paths.pair_probability(left[:count], right[:count])
                # Give each half to a different child, with no observation on the opposite side.
                blank = paths.local_copy(np.zeros((count, width)))
                null = paths.pair_probability(np.r_[left[:count], blank], np.r_[blank, right[:count]])
                # Stress control: an unrecognized switch of label within each transmission.
                broken = np.random.default_rng([90605, pop_index, chrom, rep]).integers(2, size=4)
                spliced = np.where(broken[:count], 1 - right[:count], right[:count])
                false_link = paths.pair_probability(left[:count], spliced)
                p_child = prob * forecast + (1 - prob) * (1 - forecast)
                yield dict(pop=POPS[pop_index], chrom=chrom, rep=rep, width=width, witnesses=count,
                           first=int(rep % 2 == 0), probability=format(prob, '.12g'),
                           disconnected=format(null, '.12g'), spliced=format(false_link, '.12g'),
                           child=child, forecast=format(p_child, '.12g'))


def run(plan_path, panel, phased_dir, out):
    pin, = rows((ROOT / 'evidence/selection.tsv').read_bytes())
    plan = json.loads(checked(plan_path.read_bytes(), dict(bytes=pin['plan_bytes'], sha256=pin['plan_sha256'])))
    meta = {}
    for name, ref in pins().items():
        if name.startswith('calibration/'):
            meta[Path(name).stem] = rows(checked((ROOT.parent / name).read_bytes(), ref))
    arrays = {r['file']: r for r in meta['arrays']}
    mid = {int(r['chrom']): (int(r['start'])+int(r['end']))//2 for r in meta['alignment']}
    out.mkdir(exist_ok=False, parents=True)
    markers, packed = load_panel(panel, plan)
    by_cohort = defaultdict(list)
    for case in plan['cases']:
        by_cohort[case['cohort']].append(case)
    known, history = [], []
    for chrom in range(1, 23):
        for pop in range(len(POPS)):
            known.extend(phased(phased_dir, arrays, pop, chrom, mid[chrom], markers[chrom], packed,
                                plan['masks']))
        for cohort, cases in by_cohort.items():
            history.extend(historical(cases, plan['refs'][cohort], chrom, markers[chrom], packed))
        print('Finished chromosome', chrom, 'rows', len(known), len(history), flush=True)
    records = [archive(out, 'pairings.tsv.gz', known), archive(out, 'families.tsv.gz', history)]
    (out / 'archives.tsv').write_bytes(table(records))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    for name in ('plan', 'panel', 'phased', 'out'):
        cli.add_argument(name, type=Path)
    args = cli.parse_args()
    run(args.plan, args.panel, args.phased, args.out)
