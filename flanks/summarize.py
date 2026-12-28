"""Recreate predeclared comparisons from anonymous aggregate losses and simulated paths."""
import argparse
from collections import defaultdict
import gzip
from pathlib import Path

import numpy as np

from evidence_io import ROOT, checked, rows, table
from paths import METHODS
from run import COUNTS, POPS, REPLICATES, WIDTHS


def require(cond, message):
    if not cond:
        raise ValueError(message)


def f(number):
    return format(number, '.9g')


def contrast(loss, other, group, seed):
    """Paired cluster resampling with each observation given its original weight."""
    _, index = np.unique(group, return_inverse=True)
    m = index.max() + 1
    draws = np.random.default_rng(seed).integers(m, size=(4000, m))
    def totals(v):
        return np.bincount(index, weights=v)[draws].sum(axis=1)
    lo, hi = np.percentile(1 - totals(loss)/totals(other), [2.5, 97.5])
    return dict(loss=f(loss.mean()), baseline=f(other.mean()), gain=f(1-loss.mean()/other.mean()),
                low=f(lo), high=f(hi), improved=int((loss < other).sum()),
                worse=int((loss > other).sum()), tied=int((loss == other).sum()))


def simulation(records):
    by_design = defaultdict(dict)
    for r in records:
        key = r['pop'], int(r['chrom']), int(r['rep'])
        group = by_design[int(r['width']), int(r['witnesses'])]
        require(key not in group and int(r['first']) == (key[2] % 2 == 0), 'Simulation trial identity')
        group[key] = [float(r[k]) for k in ('first', 'probability', 'child', 'forecast', 'disconnected', 'spliced')]
    keys = [(p, c, i) for p in POPS for c in range(1, 23) for i in range(REPLICATES)]
    require(set(by_design) == {(w, n) for w in WIDTHS for n in COUNTS}, 'Unexpected design')
    summary, comparisons = [], []
    null_error = 0
    for (w, n), group in sorted(by_design.items()):
        require(set(group) == set(keys), 'Simulation census')
        y, p, child, pred, disconnected, spliced = np.array([group[k] for k in keys]).T
        require(np.all((p >= 0) & (p <= 1) & (pred >= 0) & (pred <= 1)), 'Probability range')
        require(np.isin(child, [0, 1]).all(), 'Invalid transmission')
        null_error += int((np.abs(disconnected - .5) > 1e-12).sum())
        for label, use in [('all', y >= 0), ('AC', y == 1), ('AD', y == 0)]:
            prob, truth = p[use], y[use]
            call = (prob >= .9) | (prob <= .1)
            correct = (prob > .5) == truth
            wrong = int((call & ~correct).sum())
            summary.append(dict(width=w, witnesses=n, pairing=label, trials=len(prob),
                                accuracy=f(np.where(prob == .5, .5, correct).mean()),
                                brier=f(np.mean((truth - prob)**2)), called=int(call.sum()),
                                wrong=wrong, abstained=int((~call).sum()),
                                spliced_calls=int(((spliced[use] >= .9) | (spliced[use] <= .1)).sum()),
                                child_brier=f(np.mean((child[use]-pred[use])**2))))
        if (w, n) == (16, 4):
            one = np.array([by_design[w, 1][k] for k in keys])
            require(np.array_equal(one[:, 2], child), 'Mismatched prediction trials')
            chrom = [k[1] for k in keys]
            for name, loss, other in [('pairing', (p-y)**2, (one[:, 1]-y)**2),
                                      ('child', (pred-child)**2, np.full(len(p), .25))]:
                comparisons.append(dict(target=name, **contrast(loss, other, chrom, 90603)))
    return summary, comparisons, null_error


def historical(records):
    groups, unique = defaultdict(list), set()
    for r in records:
        key = int(r['family']), int(r['chrom']), int(r['start'])
        require(key not in unique and key[2] % 28 == 0 and 1 <= key[1] <= 22, 'Window identity')
        unique.add(key)
        groups[key[0]].append(r)
    require(set(groups) == set(range(33)), 'Historical census')
    coverage, values, labels, outside = [], [], [], []
    windows = None
    for idx, data in sorted(groups.items()):
        grid = {(int(r['chrom']), int(r['start'])) for r in data}
        require(windows is None or windows == grid, 'Inconsistent grid')
        windows = grid
        require(len({(r['cohort'], r['component']) for r in data}) == 1, 'Family changed group')
        ok = [r for r in data if min(int(r['left']), int(r['right'])) >= 10]
        for r in data:
            use = min(int(r['left']), int(r['right'])) >= 10
            require(all((r[m] != '.') == use for m in METHODS), 'Mismatched abstention')
            if use:
                require(all(0 <= float(r[m]) <= int(r['right']) for m in METHODS), 'Brier sum')
        n = sum(int(r['right']) for r in ok)
        row = dict(family=idx, component=int(data[0]['component']), cohort=data[0]['cohort'],
                   windows=len(data), left_short=sum(int(r['left']) < 10 for r in data),
                   right_short=sum(int(r['right']) < 10 for r in data),
                   scored=len(ok), abstained=len(data)-len(ok), calls=n, supported=int(n >= 100))
        coverage.append(row)
        if n >= 100:
            values.append([sum(float(r[m]) for r in ok)/n for m in METHODS])
            labels.append(row['component'])
            outside.append(row['cohort'] != 'carpathian_migration')
    comparisons = []
    for label, mask in [('all', np.ones(len(values), bool)), ('outside', np.array(outside, bool))]:
        if not mask.any():
            continue
        loss = np.array(values)[mask].T
        components = np.array(labels)[mask]
        for base, other in zip(METHODS[1:], loss[1:]):
            comparisons.append(dict(scope=label, comparator=base, trios=len(other),
                                    components=len(set(components)), **contrast(loss[0], other, components, 90604)))
    return coverage, comparisons


def decide(summary, simulated, null_error, history):
    main, = [r for r in summary if r['width'] == 16 and r['witnesses'] == 4 and r['pairing'] == 'all']
    known = (null_error == 0 and 5*main['called'] >= main['trials'] and 10*main['wrong'] <= main['called']
             and float(simulated[0]['gain']) >= .10 and all(float(r['low']) > 0 for r in simulated))
    by = {(r['scope'], r['comparator']): r for r in history}
    adequate = (len(by) == 2*(len(METHODS)-1) and by['all', 'reset']['trios'] >= 24
                and by['all', 'reset']['components'] >= 16 and by['outside', 'reset']['trios'] >= 10)

    def gain(name, minimum):
        row = by['all', name]
        return (float(row['gain']) >= minimum and float(row['low']) > 0
                and float(by['outside', name]['gain']) > 0)

    continuity = adequate and gain('reset', .001) and gain('swapped', 0)
    dependence = continuity and gain('separate', .001)
    result = lambda ok: 'pass' if ok else ('short' if adequate else 'unresolved')
    return [dict(test='known_pairing', result='pass' if known else 'short', null_errors=null_error),
            dict(test='historical_continuity', result=result(continuity), null_errors='.'),
            dict(test='historical_dependence', result=result(dependence), null_errors='.')]


def summarize(folder):
    raw = rows((folder/'archives.tsv').read_bytes())
    require([r['file'] for r in raw] == ['pairings.tsv.gz', 'families.tsv.gz'], 'Archive names')
    data = []
    for r in raw:
        data.append(rows(gzip.decompress(checked((folder/r['file']).read_bytes(), r))))
        require(len(data[-1]) == int(r['rows']), 'Archive row count')
    summary, simulations, null_error = simulation(data[0])
    coverage, history = historical(data[1])
    decisions = decide(summary, simulations, null_error, history)
    return dict(pairings=summary, simulation=simulations, coverage=coverage, historical=history,
                decisions=decisions)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', type=Path)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument('--out', type=Path)
    mode.add_argument('--replay', action='store_true')
    args = cli.parse_args()
    evidence = ROOT / 'evidence'
    if args.replay:
        require((args.archive / 'archives.tsv').read_bytes() == (evidence / 'archives.tsv').read_bytes(),
                'Trial manifest mismatch')
    results = summarize(args.archive)
    if args.out:
        args.out.mkdir(exist_ok=False)
    for name, records in results.items():
        file = name + '.tsv'
        if args.replay:
            require(table(records) == (evidence / file).read_bytes(), file)
        else:
            (args.out / file).write_bytes(table(records))
    print('Rebuilt all five tables from the two trial archives.')
