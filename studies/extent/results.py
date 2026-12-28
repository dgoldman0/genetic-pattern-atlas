"""Replay the predeclared left and right challenges without genotypes or outside packages."""
import argparse
from collections import defaultdict
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'copies'))
from study_io import load, read, require, table
from connect import classify

SIDES = ('left', 'right')
KINDS = ('same', 'other', 'absent', 'half', 'replacement')


def labels(d):
    return {k: int(v) for k, v in d.items()}


def simulated(records):
    data = {}
    for r in records:
        key = r['pop'], int(r['chrom']), int(r['rep']), r['side'], r['kind']
        require(key not in data, 'Duplicate condition')
        same, other = float(r['same']), float(r['other'])
        require(0 < same <= np.exp(48)*1.001 and 0 < other <= np.exp(48)*1.001, 'Invalid ratio')
        data[key] = [int(r['supported']), *classify(same, other)]
    grid = [(p, c, i) for p in ('CHB', 'FIN', 'GIH', 'LWK') for c in range(1, 23) for i in range(12)]
    require(len(data) == len(grid)*10, 'Simulation size')
    summary = []
    for side in ('both', *SIDES):
        block = [(*key, s) for key in grid for s in SIDES if side in (s, 'both')]
        chrom = np.array([key[1]-1 for key in block])
        draw = np.random.default_rng(90803).integers(22, size=(4000, 22))
        multiple = np.bincount(chrom)[draw].sum(1)
        ref = None
        for k in KINDS:
            good, any_copy, same, other = np.array([data[(*key, k)] for key in block], bool).T
            require(ref is None or np.array_equal(good, ref), 'Matched support')
            ref = good
            counts = labels(dict(trials=len(good), supported=good.sum(), unsupported=(~good).sum(),
                                 any_copy=(good & any_copy).sum(), same=(good & same).sum(),
                                 other=(good & other).sum(), ambiguous=(good & any_copy & ~same & ~other).sum(),
                                 below=(good & ~any_copy).sum()))
            intervals = {}
            for label, flag in [('any', any_copy), ('same', same), ('other', other)]:
                totals = np.bincount(chrom, weights=good & flag)[draw].sum(1)
                lo, hi = np.quantile(totals / multiple, [.025, .975])
                intervals[label+'_low'] = f'{lo:.8f}'
                intervals[label+'_high'] = f'{hi:.8f}'
            summary.append(dict(side=side, condition=k, **counts, **intervals))
    return summary


def compare(a, b, groups):
    _, idx = np.unique(groups, return_inverse=True)
    n = idx.max()+1
    draws = np.random.default_rng(90802).integers(n, size=(4000, n))
    def total(x):
        return np.bincount(idx, weights=x)[draws].sum(axis=1)
    lo, hi = np.quantile(1-total(a)/total(b), [.025, .975])
    return dict(linked=f'{a.mean():.10f}', baseline=f'{b.mean():.10f}', gain=f'{1-a.mean()/b.mean():.10f}',
                low=f'{lo:.10f}', high=f'{hi:.10f}', better=int((a < b).sum()),
                worse=int((a > b).sum()), tied=int((a == b).sum()))


def history(records):
    by_case = defaultdict(dict)
    for r in records:
        i = int(r['case'])
        require(r['side'] not in by_case[i], 'Duplicate historical trial')
        require(all((r[m+'_loss'] == '.') == (r['supported'] == '0')
                    for m in ('linked', 'reset', 'background')), 'Availability')
        require(int(r['same'])+int(r['other']) <= int(r['any_copy']) <= int(r['supported']),
                'Evidence without support')
        by_case[i][r['side']] = r
    require(set(by_case) == set(range(143)), 'Cases')
    for d in by_case.values():
        require(set(d) == set(SIDES), 'Missing side')
        for label in ('group', 'core_called', 'core_outside', 'star', 'unlinked', 'outside'):
            require(d['left'][label] == d['right'][label], 'Changed core')

    totals, comparisons = [], []
    for scope in ('all', 'outside', 'star', 'unlinked', 'core_called'):
        selected = [d for d in by_case.values() if scope == 'all' or int(d['left'][scope])]
        for side in ('both', *SIDES):
            lists = [[d[s] for s in SIDES if side in ('both', s)] for d in selected]
            person = [r for case in lists for r in case]
            good = [r for r in person if int(r['supported'])]
            def count(label):
                return sum(int(r[label]) for r in person)
            def people(label):
                return sum(any(int(r[label]) for r in case) for case in lists)
            totals.append(dict(scope=scope, side=side, cases=len(lists), spans=len(person),
                               supported=len(good), unsupported=len(person)-len(good),
                               draws=sum(int(r['draws']) for r in good), any_copy=count('any_copy'),
                               same=count('same'), other=count('other'), people_same=people('same'),
                               reserve_n=count('reserve_n'), reserve=count('reserve'),
                               core_removed=people('core_outside'), eligible_removed=people('outside_n'),
                               removed_link=people('outside_link')))
            samples, groups = [], []
            for case in lists:
                use = [r for r in case if int(r['supported'])]
                if not use:
                    continue
                n = sum(int(r['draws']) for r in use)
                samples.append([sum(float(r[k+'_loss']) for r in use)/n for k in ('linked', 'reset', 'background')])
                groups.append(case[0]['group'])
            if samples:
                a, b, c = np.array(samples).T
                for name, other in [('reset', b), ('background', c)]:
                    comparisons.append(dict(scope=scope, side=side, comparator=name, cases=len(groups),
                                            groups=len(set(groups)), **compare(a, other, groups)))
    return totals, comparisons


def decisions(sim, hist):
    by = {r['condition']: r for r in sim if r['side'] == 'both'}
    x, y, z = [by[name] for name in KINDS[:3]]
    n = x['trials']
    any_copy = min(x['any_copy'], y['any_copy']) >= .25*n and z['any_copy'] <= .05*n
    link = all(a >= .1*n and b <= .1*(a+b) for a,b in [(x['same'], x['other']), (y['other'], y['same'])])
    hidden = by['replacement']['same'] <= .05*n
    def result(ok, enough=True):
        return 'unresolved' if not enough else ('pass' if ok else 'short')
    out = [dict(test='simulated_extent', status=result(any_copy)),
           dict(test='simulated_copy', status=result(any_copy and link)),
           dict(test='replacement_control', status=result(hidden))]
    for name in ('reset', 'background'):
        rows = {r['scope']: r for r in hist if r['side'] == 'both' and r['comparator'] == name}
        a = rows.get('all', {})
        outside = rows.get('outside', {})
        adequate = a.get('cases', 0) >= 60 and a.get('groups', 0) >= 12 and outside.get('cases', 0) >= 15
        gain = adequate and float(a['gain']) >= .001 and float(a['low']) > 0 and float(outside['gain']) > 0
        out.append(dict(test='historical_vs_'+name, status=result(gain, adequate)))
    return out


def replay(folder, output):
    sim = simulated(load(folder/'simulation', 'simulation.tsv.gz'))
    coverage, hist = history(load(folder/'historical', 'historical.tsv.gz'))
    pins = [read(folder/name/'archives.tsv')[0] for name in ('historical', 'simulation')]
    outputs = dict(simulation=sim, coverage=coverage, predictions=hist,
                   decisions=decisions(sim, hist), archives=pins)
    if output:
        output.mkdir(parents=True, exist_ok=False)
    for name, records in outputs.items():
        path = (output or ROOT/'evidence') / (name+'.tsv')
        if output:
            path.write_bytes(table(records))
        else:
            require(path.read_bytes() == table(records), name+' differs')
    print('Rebuilt all four extent tables and verified both archive entries.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--out', type=Path)
    a = parser.parse_args()
    replay(a.archive, a.out)
