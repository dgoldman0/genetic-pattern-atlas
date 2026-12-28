"""Apply the frozen criteria to in-memory or archived compact summaries."""


def decisions(tables):
    def get(table, **conditions):
        return next((r for r in tables[table] if all(r[k]==v for k,v in conditions.items())), None)

    results = []
    def decision(name, passed, enough=True):
        status = ('pass' if passed else 'short') if enough else 'unresolved'
        results.append(dict(test=name, status=status))

    def sim(condition):
        return get('simulation', method='two', population='all', condition=condition)
    def rate(row, key, unit='trials'):
        return int(row[key])/int(row[unit])
    for base in ('flat','cross','pair'):
        diff = get('contrasts',baseline=base)
        decision('distribution_vs_'+base, float(diff['gain']) >= .05 and float(diff['low']) > 0)
    controls = ('background','isolated','left','right','extra')
    specificity = all(rate(sim(c),'both') <= .05 for c in controls)
    decision('simulated_intersection', rate(sim('balanced'),'both') >= .25 and specificity)
    decision('simulated_removal', rate(sim('background'),'outside_any') <= .08)

    for kind in ('single','grand','both','paired'):
        def row(scope, table='retrieval'):
            return get(table, task=kind, scope=scope, method='two')
        if kind == 'paired':
            r = row('all','assignment')
            enough = (int(r['cases'])-int(r['unsupported']) >= 50 and int(r['groups']) >= 6
                      and int(row('outside','assignment')['cases']) >= 15)
            decision('same_site_assignment', r['low']!='.' and float(r['low'])>.5, enough)
            decision('paired_removal', int(r['absent']) <= .08*int(r['cases']) and
                     int(r['site_absent']) <= .08*int(r['site_n']), enough and int(r['site_n'])>=40)
            baselines = ('cross','pair','contacts','add')
        else:
            r = row('all')
            out = row('outside')
            enough = (int(r['supported'])>=60 and int(r['groups'])>=12 and out is not None
                      and int(out['supported'])>=15)
            site = int(r['site_n'])
            safe = (int(r['absent']) <= .08*int(r['cases']) and int(r['site_absent']) <= .08*site)
            decision(kind+'_removal',safe,enough and site>=40)
            baselines = ('peak','pair','one','add','hard') + (('flat','cross') if kind=='both' else ())
        for base in baselines:
            def delta(scope):
                return get('comparisons', task=kind,scope=scope,baseline=base,
                           endpoint='assignment' if kind=='paired' else 'mrr')
            x,y = delta('all'),delta('outside')
            sufficient = enough and y is not None and x['low']!='.'
            positive = (sufficient and float(x['gain']) >= (.05 if kind=='paired' else .02)
                        and float(x['low'])>0 and float(y['gain'])>0)
            decision(kind+'_vs_'+base,positive,sufficient)
    return results
