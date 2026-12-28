"""Describe the locked graph and build a portable viewer using aggregate counts only."""
import argparse
import json
from pathlib import Path
from statistics import median

from records_io import CONTROLS, EVIDENCE, REPEATS, ROOT, bind, emit, read, require, restore
from decide_search import compact


def extras(data,review,pins):
    results = data['results']
    x = {(r['x'],r['start']) for r in results}
    y = {(r['y'],r['pos']) for r in results}
    patterns = [dict(role='branch' if (r['chrom'],r['start']) in x else 'partner',
                     chrom=r['chrom'],start=r['start'],markers=r['direct'],major=r['major'])
                for r in data['catalog'] if (r['chrom'],r['start']) in x | y]
    require(len(patterns)==len(x)+len(y),'Missing marker sets')
    held = [{k:r[k] for k in ('x','start','y','pos','observed','total','joint','nonadditive')}
            for r in results]
    actual,*samples = review['network']
    require(actual['control']=='actual','Missing observed network')
    graph = []
    for k in ('partners','most','paired','same','shared_pairs'):
        a = int(actual[k])
        for name in CONTROLS:
            rows = [r for r in samples if r['control']==name]
            require([int(r['rep']) for r in rows]==list(range(REPEATS)),'Review controls')
            v = [int(r[k]) for r in rows]
            graph.append(dict(statistic=k,actual=a,control=name,n=len(v),median=median(v),
                              at_least=sum(b>=a for b in v),at_most=sum(b<=a for b in v)))
    return dict(review_archives=pins,support=review['support'],network=graph,
                patterns=patterns,replication=held)


def viewer(path):
    def source(name):
        return read(EVIDENCE/(name+'.tsv'))
    links = []
    for p,d,h in zip(read(ROOT/'proposals.tsv'),source('decisions'),source('replication'),strict=True):
        for k in ('x','start','y','pos'):
            require(p[k]==d[k]==h[k],'Unmatched edge')
        links.append({**p,**d,**h})
    payload = json.dumps(dict(edges=links,patterns=source('patterns')),separators=(',',':'))
    page = (ROOT/'viewer.html').read_text()
    require(page.count('/*DATA*/null')==1,'Viewer template')
    path.write_text(page.replace('/*DATA*/null',payload.replace('<','\\u003c')))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',type=Path)
    parser.add_argument('--out',type=Path)
    parser.add_argument('--html',type=Path)
    args = parser.parse_args()
    if args.out and not args.archive or not (args.archive or args.html):
        parser.error('Supply --archive to replay or --html to build from compact evidence')
    bind()
    if args.archive:
        data,pins = restore(args.archive)
        emit(compact(data,pins),None)
        emit(extras(data,*restore(args.archive/'review')),args.out)
    if args.html:
        viewer(args.html)
