"""Inspect a replicated pattern association using anonymous search records."""
import argparse
from pathlib import Path

from protocol import (EVIDENCE, METHODS, MODES, N, TEST, WIDTH, WORLDS, load, read,
                      require, table)


def rates(num,den):
    y,n = (list(map(float,v.split(','))) for v in (num,den))
    return ['unobserved' if b==0 else f'{100*a/b:.1f}%' for a,b in zip(y,n)]


def describe(row):
    c,x = row['chrom'],int(row['pos'])
    y = int(row['remote_pos'])
    print(f"Discovery rank {row['rank']}. Core {row['core']} on chromosome {c}, "
          f"interval beginning at {x} cM.")
    print(f"Left alternatives at {x-WIDTH} cM and right alternatives at {x+WIDTH} cM.")
    print(f"Y is pattern {row['remote']} on chromosome {row['remote_c']} at {y} cM.")
    print("Left   Right      Y in discovery     Y in replication")
    cells = [(a,b) for a in row['left'].split(',') for b in row['right'].split(',')]
    for (a,b),one,two in zip(cells,rates(row['counts'],row['mass']),rates(row['fresh'],row['total'])):
        print(f"{a:>4}   {b:>5}   {one:>17}   {two:>18}")
    if int(row['valid']):
        print(f"Signed discovery contrast {float(row['joint']):+.3f}. "
              f"Replication score {float(row['strength']):.3f}.")
    else:
        print("Insufficient replication support.")


def show(args):
    data,pins = load(args.archive)
    require(table(pins)==(EVIDENCE/'archives.tsv').read_bytes(),'Unexpected archive')
    cut, = [float(r['cut']) for r in read(EVIDENCE/'calibration.tsv')
            if (r['mode'],r['method'])==(args.mode,args.method)]
    print('Positions use centimorgans (cM). Each number identifies a pattern within its interval.')
    print('Rates use both copies in phased searches and membership weights for single draws.')
    for world in args.world or WORLDS:
        cases = [r for r in data['candidates'] if
                 (r['pop'],int(r['rep']),r['mode'],r['world'],r['method'])==
                 (args.pop,args.rep,args.mode,world,args.method)]
        print(f"\n{args.pop} replicate {args.rep}, {args.mode}, {world}, {args.method}.")
        if not cases:
            print('No supported candidates.')
            continue
        winner = max(cases,key=lambda r:float(r['strength']))
        if args.all:
            print('Other shortlisted relationships in discovery order')
            for row in cases:
                if row is not winner:
                    describe(row)
        elif winner is not cases[0]:
            print('The first discovery candidate lost its lead on replication.')
            describe(cases[0])
        print('Highest replication score among the shortlisted relationships')
        describe(winner)
        decision = 'Reported' if float(winner['strength'])>cut else 'Abstained'
        print(f'{decision} at the strict cutoff of {cut:.10f}.')


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    parser.add_argument('--pop',choices=TEST,default=TEST[0])
    parser.add_argument('--rep',type=int,choices=range(N),default=0)
    parser.add_argument('--mode',choices=MODES,default='phased')
    parser.add_argument('--method',choices=METHODS,default='joint')
    parser.add_argument('--world',choices=WORLDS,nargs='+')
    parser.add_argument('--all',action='store_true',help='Show every shortlisted relationship.')
    show(parser.parse_args())
