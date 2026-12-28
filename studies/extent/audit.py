"""Verify support, fixed decisions and the link to the original two-copy case counts."""
import argparse
from collections import defaultdict
from math import isclose
from pathlib import Path
from statistics import mean
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'copies'))
from study_io import checked, compact, digest, load, read, require


def audit():
    compact(ROOT)
    require(digest(ROOT.parent / 'copies/checksums.sha256') ==
            'b6011305e1b959d11ff4d0dbd5d06699676ba6735311322680053f377ff53aef', 'Two-copy manifest')
    inputs = ROOT.parent / 'flanks/inputs.tsv'
    require(digest(inputs) == 'c962fb8806aa2c1ba0fc99a8ac8adb7a16c1b26af51aeccece0e930b8ff83c6a',
            'Phased inputs')
    for r in read(inputs):
        if r['file'].startswith('calibration/'):
            checked((ROOT.parent/r['file']).read_bytes(), r)
    folder = ROOT/'evidence'
    pins = {r['file']: int(r['rows']) for r in read(folder/'archives.tsv')}
    require(pins == {'historical.tsv.gz': 143*2, 'simulation.tsv.gz': 22*4*12*2*5}, 'Sample sizes')
    def indexed(name, *fields):
        return {tuple(r[f] for f in fields): r for r in read(folder/(name+'.tsv'))}
    sim = indexed('simulation', 'condition', 'side')
    cov = indexed('coverage', 'scope', 'side')
    pred = indexed('predictions', 'scope', 'side', 'comparator')
    require(len(sim) == len(cov) == 15 and len(pred) == 30, 'Table sizes')
    for data, columns in [(sim, 'trials supported unsupported any_copy same other ambiguous below'),
                          (cov, 'spans supported unsupported draws any_copy same other reserve_n reserve')]:
        for (name, side), r in data.items():
            total = 'trials' if data is sim else 'spans'
            require(int(r['supported']) + int(r['unsupported']) == int(r[total]), 'Coverage')
            require(int(r['same']) + int(r['other']) <= int(r['any_copy']) <= int(r['supported']), 'Calls')
            if side == 'both':
                for key in columns.split():
                    require(int(r[key]) == sum(int(data[name, s][key]) for s in ('left', 'right')), key)
    center, = [r for r in read(ROOT.parent/'copies/evidence/metrics.tsv')
               if r['track'] == 'parent_withheld' and r['kind'] == 'observed'
               and r['method'] == 'two' and r['scope'] == 'all']
    require(cov['core_called', 'both']['cases'] == center['called']
            and cov['all', 'both']['core_removed'] == center['absent'], 'Core retrieval')
    for key, r in pred.items():
        require(int(r['cases']) == sum(int(r[k]) for k in ('better', 'worse', 'tied')), 'Prediction pairs')
        require(isclose(1-float(r['linked'])/float(r['baseline']), float(r['gain']), abs_tol=1e-9),
                'Relative gain')

    def count(kind, key):
        return int(sim[kind, 'both'][key])
    n = 2112
    enough = min(count(k, 'any_copy') for k in ('same', 'other')) >= n/4
    detected = enough and count('absent', 'any_copy') <= n/20
    resolved = all(count(a, a) >= n/10 and 9*count(a, b) <= count(a, a)
                   for a, b in [('same', 'other'), ('other', 'same')])
    decisions = dict(simulated_extent=detected, simulated_copy=detected and resolved,
                     replacement_control=count('replacement', 'same') <= n/20)
    for baseline in ('reset', 'background'):
        a, b = pred['all', 'both', baseline], pred['outside', 'both', baseline]
        require(int(a['cases']) >= 60 and int(a['groups']) >= 12 and int(b['cases']) >= 15, 'Adequacy')
        decisions['historical_vs_'+baseline] = (float(a['gain']) >= .001 and float(a['low']) > 0
                                                and float(b['gain']) > 0)
    actual = {r['test']: r['status'] for r in read(folder/'decisions.tsv')}
    require(actual == {k: 'pass' if v else 'short' for k,v in decisions.items()}, 'Decisions')
    print('Verified extent, support, paired losses, controls and the underlying search totals.')
    return sim, pred


def recount(archive, sim, pred):
    """Re-evaluate each simulated inequality and both historical forecasts without NumPy."""
    for entry in read(ROOT/'evidence/archives.tsv'):
        folder = archive / entry['file'].split('.')[0]
        require(read(folder/'archives.tsv') == [entry], 'Archive identity')
    synthetic = load(archive/'simulation', 'simulation.tsv.gz')
    for (kind, side), row in sim.items():
        sample = [r for r in synthetic if r['kind'] == kind and side in ('both', r['side'])]
        supported = [r for r in sample if int(r['supported'])]
        pairs = [(float(r['same']), float(r['other'])) for r in supported]
        positives = [(a,b) for a,b in pairs if a+b >= 18]
        require(len(sample) == int(row['trials']) and len(supported) == int(row['supported'])
                and len(positives) == int(row['any_copy']), 'Simulated extent')
        for label, choices in [('same', positives), ('other', [(b,a) for a,b in positives])]:
            require(sum(x/(1+x+y) >= .9 for x,y in choices) == int(row[label]), 'Simulated copy')
    original = load(archive/'historical', 'historical.tsv.gz')
    for (scope, side, base), row in pred.items():
        groups = defaultdict(list)
        for r in original:
            if side in ('both', r['side']) and int(r['supported']) and (scope == 'all' or int(r[scope])):
                groups[r['case']].append(r)
        def average(case, method):
            return sum(float(a[method+'_loss']) for a in case)/sum(int(a['draws']) for a in case)
        linked = [average(g, 'linked') for g in groups.values()]
        other = [average(g, base) for g in groups.values()]
        require(len(groups) == int(row['cases']) and abs(mean(linked)-float(row['linked'])) < 1e-10
                and abs(mean(other)-float(row['baseline'])) < 1e-10, 'Forecast error')
        require(sum(a < b for a,b in zip(linked, other)) == int(row['better']), 'Per-child wins')
    print('Recounted the 15 simulation cells and 30 historical contrasts independently.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path)
    args = parser.parse_args()
    sim, pred = audit()
    if args.archive:
        recount(args.archive, sim, pred)
