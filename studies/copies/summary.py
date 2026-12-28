"""Rebuild ranks, paired differences and error counts from the anonymous searches."""
import argparse
from collections import defaultdict
from pathlib import Path

import numpy as np

from study_io import ROOT, emit, load, require
from model import METHODS

NAMES = (*METHODS, 'one', 'two')
PARENT = 'parent_withheld'
CLIQUE = 'clique_carriers'


def paired(values, groups, seed):
    _, idx = np.unique(groups, return_inverse=True)
    sizes = np.bincount(idx)
    totals = np.bincount(idx, weights=values)
    draw = np.random.default_rng(seed).integers(len(sizes), size=(4000, len(sizes)))
    means = totals[draw].sum(1) / sizes[draw].sum(1)
    lo, hi = np.quantile(means, [.025, .975])
    return dict(delta=f'{values.mean():.9f}', low=f'{lo:.9f}', high=f'{hi:.9f}',
                wins=int((values > 0).sum()), losses=int((values < 0).sum()),
                ties=int((values == 0).sum()))


def thresholds(decoy, group):
    result = np.empty(len(decoy))
    for label in np.unique(group):
        mask = group == label
        result[mask] = np.quantile(decoy[~mask], .95)
    return result


def summarize(records):
    data = defaultdict(dict)
    schedule = {(PARENT, k): 143 for k in ('observed', 'majority', 'minority')}
    schedule[CLIQUE, 'observed'] = 150
    for r in records:
        key = r['track'], r['kind']
        require(key in schedule and r['method'] in NAMES, 'Unknown search')
        code = int(r['case']), r['method']
        require(code not in data[key], 'Duplicate search')
        require(1 <= int(r['rank']) <= int(r['n'])+1 and int(r['markers']) >= 40, 'Unsupported search')
        data[key][code] = r

    metrics, contrasts, status = [], [], []
    for key, n in schedule.items():
        track, kind = key
        rows = data[key]
        require(len(rows) == n * len(NAMES), 'Search count')
        ref = [rows[i, 'two'] for i in range(n)]
        def column(field):
            return np.array([int(r[field]) for r in ref])
        groups = column('group')
        outside = column('outside').astype(bool)
        star, unlinked = column('star').astype(bool), column('unlinked').astype(bool)
        scopes = {'all': np.ones(n, bool), 'outside': outside}
        if track == PARENT:
            scopes.update(star=star, star_outside=star & outside, dense=~star, unlinked=unlinked,
                          unlinked_outside=unlinked & outside)
        ranks, calls = {}, {}
        for m in NAMES:
            arr = [rows[i, m] for i in range(n)]
            require(all(all(r[f] == t[f] for f in ('group', 'outside', 'star', 'unlinked', 'n',
                                                     'markers', 'contributors'))
                        for r, t in zip(ref, arr)), 'Mismatched pools')
            def vec(field):
                return np.array([float(r[field]) if r[field] != '.' else np.nan for r in arr])
            ranks[m] = vec('rank')
            tau = thresholds(vec('decoy'), groups)
            calls[m] = vec('score') > tau
            for scope, use in scopes.items():
                def above(field):
                    return int(((vec(field) > tau) & use).sum())
                rank = ranks[m][use]
                metrics.append(dict(track=track, kind=kind, scope=scope, method=m,
                                    cases=len(rank), groups=len(set(groups[use])), abstained=0,
                                    top1=int((rank == 1).sum()), top5=int((rank <= 5).sum()),
                                    ties=int((vec('ties')[use] > 0).sum()), mrr=f'{(1/rank).mean():.9f}',
                                    called=above('score'), absent=above('decoy'),
                                    site_n=int(np.isfinite(vec('site')[use]).sum()), site=above('site'),
                                    half=above('half'), near=above('near'),
                                    switch=above('switch') if kind != 'observed' else '.',
                                    null=above('null') if kind != 'observed' else '.'))
        for scope, use in scopes.items():
            for m in NAMES[:-1]:
                change = (1/ranks['two'] - 1/ranks[m])[use]
                contrasts.append(dict(track=track, kind=kind, scope=scope, baseline=m,
                                      **paired(change, groups[use], 90702),
                                      gained=int((use & calls['two'] & ~calls[m]).sum()),
                                      lost=int((use & ~calls['two'] & calls[m]).sum())))
    for kind, scope, baseline in [('observed', 'star', 'max_pair'), ('observed', 'star', 'one'),
                                  ('observed', 'star', 'pattern_hmm'), ('minority', 'all', 'one')]:
        def lookup(items, label, method):
            name = 'baseline' if items is contrasts else 'method'
            return next(r for r in items if r['track'] == PARENT and r['kind'] == kind
                        and r['scope'] == label and r[name] == method)
        delta = lookup(contrasts, scope, baseline)
        other = 'star_outside' if scope == 'star' else 'outside'
        ext = lookup(contrasts, other, baseline)
        a, b = lookup(metrics, scope, 'two'), lookup(metrics, other, 'two')
        enough = a['cases'] >= 60 and a['groups'] >= 12 and b['cases'] >= 15
        ranking = float(delta['low']) > 0 and float(ext['delta']) > 0
        within = a['absent'] <= .08*a['cases'] and a['site_n'] > 0 and a['site'] <= .08*a['site_n']
        status.append(dict(kind=kind, scope=scope, baseline=baseline,
                           ranking=('pass' if ranking else 'short') if enough else 'unresolved',
                           controls=('pass' if within else 'short') if enough else 'unresolved'))
    return dict(metrics=metrics, comparisons=contrasts, decisions=status)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('archive', type=Path)
    cli.add_argument('--out', type=Path, help='Omit for checked replay')
    a = cli.parse_args()
    emit(a.archive, a.out, ROOT / 'evidence', summarize(load(a.archive, 'search.tsv.gz')))
