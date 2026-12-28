"""Check the compact record and optionally compare all baseline scores with the earlier trial file."""
import argparse
import gzip
from math import isclose
from pathlib import Path

from study_io import ROOT, compact, load, read, require, rows, checked


def audit():
    compact(ROOT)
    folder = ROOT / 'evidence'
    archive, = read(folder / 'archives.tsv')
    require(int(archive['rows']) == 7*(3*143+150), 'Trial count')
    metrics = {(r['track'], r['kind'], r['scope'], r['method']): r
               for r in read(folder / 'metrics.tsv')}
    require(len(metrics) == (7*3+2)*7, 'Metric table')
    for (_, _, scope, _), r in metrics.items():
        n = int(r['cases'])
        require(0 <= int(r['top1']) <= int(r['top5']) <= n and int(r['abstained']) == 0, 'Ranking')
        require(0 <= int(r['site']) <= min(int(r['site_n']), int(r['absent'])) <= n, 'Site')
    results = {}
    for r in read(folder / 'comparisons.tsv'):
        key = r['track'], r['kind'], r['scope']
        new, base = metrics[(*key, 'two')], metrics[(*key, r['baseline'])]
        require(isclose(float(new['mrr'])-float(base['mrr']), float(r['delta']), abs_tol=2e-9), 'MRR')
        require(int(new['called'])-int(base['called']) == int(r['gained'])-int(r['lost']), 'Call count')
        require(sum(int(r[k]) for k in ('wins', 'losses', 'ties')) == int(new['cases']), 'Ranks')
        results[(*key, r['baseline'])] = r
    require(len(results) == 23*6, 'Contrasts')
    for r in read(folder / 'decisions.tsv'):
        key = ('parent_withheld', r['kind'], r['scope'])
        out = (*key[:2], 'outside' if r['scope'] == 'all' else 'star_outside')
        stats = metrics[(*key, 'two')]
        require(int(stats['cases']) >= 60 and int(stats['groups']) >= 12
                and int(metrics[(*out, 'two')]['cases']) >= 15, 'Support')
        better = float(results[(*key, r['baseline'])]['low']) > 0 and float(results[(*out, r['baseline'])]['delta']) > 0
        safe = int(stats['absent']) <= .08*int(stats['cases']) and int(stats['site']) <= .08*int(stats['site_n'])
        require((r['ranking'] == 'pass') == better and (r['controls'] == 'pass') == safe, 'Decision')
    print('Checked the two-copy files, paired rank changes, nomination counts and decisions.')


def compare(archive, original):
    pin, = [p for p in read(ROOT.parent / 'carriers/evidence/archives.tsv') if p['file'] == 'historical.tsv.gz']
    prior = rows(gzip.decompress(checked((original / pin['file']).read_bytes(), pin)))
    def key(r):
        return r['track'], r['case'], r['method']
    old = {key(r): r for r in prior if r['regime'] == 'observed'}
    new = {key(r): r for r in load(archive, 'search.tsv.gz')
           if r['kind'] == 'observed' and r['method'] not in ('one', 'two')}
    require(len(old) == 1465 and old.keys() == new.keys(), 'Original cases')
    for a, b in [('score', 'score'), ('rank', 'rank'), ('search_n', 'n'), ('max_same_site', 'site'),
                 ('max_decoy', 'decoy'), ('half_score', 'half'), ('p78_score', 'near')]:
        require(all(old[k][a] == new[k][b] for k in old), 'Baseline changed for ' + a)
    print('All 1,465 observed baseline ranks and scores match the earlier trial archive.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compare', type=Path, nargs=2, metavar=('ARCHIVE', 'ORIGINAL'))
    args = parser.parse_args()
    audit()
    if args.compare:
        compare(*args.compare)
