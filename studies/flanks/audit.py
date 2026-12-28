"""Check the small inventory and independently apply the decision rules without NumPy."""
from math import isclose

from evidence_io import ROOT, checked, pins, rows, sha


def require(ok, problem):
    if not ok:
        raise ValueError(problem)


def read(name):
    return rows((ROOT / 'evidence' / (name + '.tsv')).read_bytes())


def check_gain(r, n):
    require(isclose(1 - float(r['loss']) / float(r['baseline']), float(r['gain']), abs_tol=1e-8),
            'Relative loss mismatch')
    require(sum(int(r[k]) for k in ('improved', 'worse', 'tied')) == n, 'Win and loss totals')


def audit():
    lines = (ROOT / 'checksums.sha256').read_text().splitlines()
    for line in lines:
        digest, name = line.split(maxsplit=1)
        require(sha((ROOT / name).read_bytes()) == digest, name)
    for name, record in pins().items():
        if name.startswith('calibration/'):
            checked((ROOT.parent / name).read_bytes(), record)

    selection, = read('selection')
    archives = {r['file']: int(r['rows']) for r in read('archives')}
    trials = 22 * 4 * 24
    families = read('coverage')
    require(len(families) == len({r['family'] for r in families}) == int(selection['trios']),
            'Family roster')
    require(len({r['component'] for r in families}) == int(selection['components']), 'Groups')
    require(len({r['cohort'] for r in families}) == int(selection['cohorts']), 'Cohorts')
    for r in families:
        require(int(r['scored']) + int(r['abstained']) == int(r['windows']), 'Abstentions')
        require(int(r['supported']) == (int(r['calls']) >= 100), 'Support floor')
    require(archives == {'pairings.tsv.gz': trials*9,
                         'families.tsv.gz': sum(int(r['windows']) for r in families)}, 'Trial totals')

    pairing = {(int(r['width']), int(r['witnesses']), r['pairing']): r for r in read('pairings')}
    for w in (2, 8, 16):
        for k in (1, 2, 4):
            both, ac, ad = [pairing[w, k, j] for j in ('all', 'AC', 'AD')]
            require(int(both['trials']) == trials, 'Trial count')
            require(int(both['called']) + int(both['abstained']) == trials, 'Call census')
            for field in ('trials', 'called', 'wrong', 'abstained', 'spliced_calls'):
                require(int(both[field]) == int(ac[field]) + int(ad[field]), field)
            for field in ('brier', 'accuracy', 'child_brier'):
                require(isclose(float(both[field]), (float(ac[field])+float(ad[field]))/2,
                                abs_tol=1e-8), field)
    main = pairing[16, 4, 'all']
    sim = {r['target']: r for r in read('simulation')}
    for r in sim.values():
        check_gain(r, trials)
    require(sim['pairing']['loss'] == main['brier']
            and sim['pairing']['baseline'] == pairing[16, 1, 'all']['brier']
            and sim['child']['loss'] == main['child_brier'] and float(sim['child']['baseline']) == .25,
            'Primary simulation contrast')
    known, continuity, dependence = read('decisions')
    passed = (int(known['null_errors']) == 0 and int(main['called']) >= .2 * trials
              and int(main['wrong']) <= .1*int(main['called']) and float(sim['pairing']['gain']) >= .1
              and min(float(r['low']) for r in sim.values()) > 0)
    require(known['result'] == ('pass' if passed else 'short'), 'Simulation decision')
    hist = {(r['scope'], r['comparator']): r for r in read('historical')}
    eligible = [r for r in families if int(r['supported'])]
    outside = [r for r in eligible if r['cohort'] != 'carpathian_migration']
    for (scope, _), row in hist.items():
        subset = eligible if scope == 'all' else outside
        require(int(row['trios']) == len(subset)
                and int(row['components']) == len({r['component'] for r in subset}), 'Contrast scope')
        check_gain(row, len(subset))

    adequate = len(eligible) >= 24 and len({r['component'] for r in eligible}) >= 16 and len(outside) >= 10
    passed = True
    for name, margin in (('swapped', 0), ('reset', .001), ('separate', .001)):
        if adequate:
            passed &= (float(hist['all', name]['gain']) >= margin and float(hist['all', name]['low']) > 0
                       and float(hist['outside', name]['gain']) > 0)
        if name != 'swapped':
            expected = ('pass' if passed else 'short') if adequate else 'unresolved'
            actual = continuity if name == 'reset' else dependence
            require(actual['result'] == expected, name + ' decision')
    print(f'Checked {len(lines)} flank study files, trial counts, paired losses and decisions.')


if __name__ == '__main__':
    audit()
