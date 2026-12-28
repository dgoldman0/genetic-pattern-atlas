"""Frozen decisions for recurring historical co-occurrences and their larger structures."""
import argparse
from collections import defaultdict
from pathlib import Path

from records_io import CONTROLS, METHODS, REPEATS, bind, emit, require, restore, table


def form(group):
    g = int(group)
    if g in (6,9):
        return 'diagonal'
    if g in (3,12):
        return 'left'
    if g in (5,10):
        return 'right'
    return 'exception'


def pvalue(value,reference):
    return (1+sum(x>=value for x in reference))/(1+len(reference))


def decisions(data):
    null = {(c,k):[float(r[k]) for r in data['nulls'] if r['control']==c]
            for c in CONTROLS for k in ('joint','nonadditive')}
    require(all(len(x)==REPEATS for x in null.values()),'Permutation count')
    out = []
    for r in data['results']:
        def probability(c,k):
            return pvalue(float(r[k]),null[c,k])
        valid = int(r['valid'])==1
        positive = valid and min(float(r['fit']),float(r['test']))>=.10 and float(r['baseline'])>0
        broad = positive and probability('technical','joint')<=.05
        repeat = valid and r['group']==r['fresh']
        local = broad and probability('local','joint')<=.05
        exact = local and repeat
        higher = (exact and form(r['group']) in ('diagonal','exception') and
                  min(float(r['single']),float(r['additive']))>0 and
                  max(probability(c,'nonadditive') for c in CONTROLS)<=.05)
        row = {k:r[k] for k in ('method','x','start','slot','y','pos','group','fresh','valid',
                                 'fit','test','baseline','single','additive')}
        row.update(form=form(r['group']),positive=int(positive),repeat=int(repeat))
        for c in CONTROLS:
            row[c+'_probability'] = f"{probability(c,'joint'):.3f}"
            row[c+'_interaction'] = f"{probability(c,'nonadditive'):.3f}"
        row.update(broad=int(broad),local=int(local),exact=int(exact),higher=int(higher))
        out.append(row)
    return out


def summary(data,rows):
    result = []
    for method in METHODS:
        subset = [r for r in rows if r['method']==method]
        meta, = [r for r in data['inventory'] if r['method']==method]
        require(len(subset)==int(meta['selected']),'Lost predictions')
        groups = defaultdict(list)
        for r in subset:
            groups[r['x'],r['start']].append(r)
        values = dict(meta)
        for k in ('valid','positive','repeat','broad','local','exact','higher'):
            values[k] = sum(int(r[k]) for r in subset)
        values.update(branches_tested=len(groups),paired=sum(len(g)==2 for g in groups.values()))
        for k in ('broad','local','exact','higher'):
            values[k+'_pairs'] = sum(len(g)==2 and all(int(r[k]) for r in g)
                                     for g in groups.values())
        for k in ('baseline','single','additive'):
            values[k+'_wins'] = sum(int(r['valid']) and float(r[k])>0 for r in subset)
            values[k+'_losses'] = sum(int(r['valid']) and float(r[k])<0 for r in subset)
        result.append(values)
    return result


def compact(data,pins):
    rows = decisions(data)
    controls = []
    for c in CONTROLS:
        a = [r for r in data['nulls'] if r['control']==c]
        info = dict(control=c,permutations=len(a))
        for k in ('discovery_moved','replication_moved','supported','selected','tested',
                  'joint','nonadditive'):
            z = sorted(float(r[k]) for r in a)
            info[k+'_median'] = f'{z[len(a)//2]:.6f}'
            if k in ('joint','nonadditive'):
                info[k+'_critical'] = f'{z[-10]:.9f}'
        controls.append(info)
    return dict(archives=pins,decisions=rows,summary=summary(data,rows),controls=controls,
                shuffles=data['shuffles'],coverage=data['coverage'])


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    bind()
    output = compact(*restore(args.archive))
    emit(output,args.out)
    print(table(output['summary']).decode())
