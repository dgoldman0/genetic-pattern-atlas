"""Build a self-contained viewer from the verified trial evidence, without allele arrays."""
import argparse
from collections import Counter
import json
from pathlib import Path

from settings import (ADDITIONAL, ARMS, EVIDENCE, HERE, MAIN, MODES, NULL, TEST, WORLDS,
                      bind, load, require, table)
from results import decide, index, paired_indices, strength


def rates(row,num,mass):
    y,n = [map(float,row[k].split(',')) for k in (num,mass)]
    return [round(100*a/b,1) if b>0 else None for a,b in zip(y,n)]


def proposal(row):
    if row is None:
        return None
    return dict(at=[int(row[k]) for k in ('c','pos','other','start')],
                rank=int(row['rank']),group=int(row['group']),fit=float(row['fit']),
                value=strength(row),ok=int(row['ok']),
                first=rates(row,'counts','mass'),second=rates(row,'fresh','total'))


def explain(case):
    if not case.gate:
        return 'First step below cutoff'
    if not case.items:
        return 'No candidate'
    if not case.call:
        return 'Abstained'
    if case.hit:
        return 'Full recovery'
    if not case.truth:
        return 'False report on control'
    if not case.first:
        return 'First step failed full checks'
    if not int(case.winner['aligned']):
        return 'Other location'
    if not case.form:
        return 'Wrong grouping'
    if float(case.winner['gain'])<=0:
        return 'Sequence error'
    return 'Membership error'


def build(path):
    rows,pins = load(path)
    require(table(pins)==(EVIDENCE/'archives.tsv').read_bytes(),'Archive index')
    data = index(rows)
    cuts,calibration = decide(data)
    require(table(calibration)==(EVIDENCE/'calibration.tsv').read_bytes(),'Calibration')
    output = dict(reps=[f'{pop} {i}' for pop,i in paired_indices(TEST)],cases={})
    for m in MODES:
        output['cases'][m] = {}
        for w in WORLDS:
            block = {}
            output['cases'][m][w] = block
            for h in ARMS+ADDITIONAL:
                if h in ADDITIONAL and w not in ('positive','extra','sham'):
                    continue
                if h in ARMS and w not in MAIN+NULL:
                    continue
                cases = []
                for pop,i in paired_indices(TEST):
                    case = data[pop,i,m,w,h]
                    summary = dict(status=explain(case),proposal=proposal(case.winner),
                                   form=int(case.form),hit=int(case.hit),call=int(case.call),
                                   possible=int(case.query['eligible']),kept=len(case.items))
                    if h=='follow_y':
                        anchor = data[pop,i,m,w,'y']
                        lead = anchor.items[0] if anchor.items else None
                        summary.update(lead=proposal(lead),gate=case.gate,first=case.first,
                                       leadcut=cuts[m,'y'])
                    cases.append(summary)
                block[h] = dict(cut=cuts[m,h],cases=cases,
                                hits=sum(c['hit'] for c in cases),
                                forms=sum(c['form'] for c in cases),
                                errors=sum(c['call']-c['hit'] for c in cases))
    return output


def review(payload):
    # Descriptive checks for the error breakdown, separate from the design.
    cases = payload['cases']['sparse']
    for arm,worlds in [('fixed_sites',MAIN[:2]),('sites',MAIN),('pieces',MAIN)]:
        problems = Counter(r['status'] for w in worlds for r in cases[w][arm]['cases']
                           if r['call'] and not r['hit'])
        print(arm,dict(problems))
    for mode in MODES:
        trials = payload['cases'][mode]['extra']['follow_y']['cases']
        print(mode,'first passed',sum(r['gate'] for r in trials),'first recovered',
              sum(r['gate'] and r['first'] for r in trials),'chain',sum(r['hit'] for r in trials))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('out',type=Path)
    args = parser.parse_args()
    bind()
    payload = build(args.archive)
    review(payload)
    template = (HERE/'viewer.html').read_text()
    with args.out.open('x') as f:
        f.write(template.replace('/*SIMULATIONS*/null',json.dumps(payload,separators=(',',':'))))
