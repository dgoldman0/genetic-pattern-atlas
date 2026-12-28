"""Run complete paired searches and record every shortlisted comparison."""
import argparse
import multiprocessing as mp
from pathlib import Path


from settings import (ADDITIONAL, CAL, EXTRA, MODES, N, TEST, WIDTH, WORLDS, bind,
                      roster, require, save)
from search import Search, plan, project_group, replicate
from generate import simulate
from experiment import match, number, vector
from material import population, prepare

SOURCE = {}


def graphs(cache,world,t):
    raw = {key:sub.get(world,sub['positive']) for key,sub in cache.items()}
    c,x = t.x
    branch = [(c,x-WIDTH),t.x,(c,x+WIDTH)]
    def view(keys):
        known = set(keys)
        return {key:v for key,pair in raw.items() if (v:=pair[int(key in known)]) is not None}
    base = view([])
    views = dict(x_sequence=view([t.x]),y_sequence=view([t.y]),
                 branch=view(branch),pieces=view(branch+[t.y]))
    views.update(extend_branch=views['branch'],claim=views['pieces'])
    def build(v,**kwargs):
        return Search({k:t.pattern.membership for k,t in v.items()},**kwargs)
    primary = world not in EXTRA
    additional = world in ('positive',)+EXTRA
    lists = plan(build(base),build(views['x_sequence'],only_core=t.x) if primary else None,
                 build(views['y_sequence'],only_remote=t.y) if primary else None,
                 build(views['branch'],only_core=t.x),
                 build(views['pieces'],only_core=t.x,only_remote=t.y) if primary else None,
                 t.x,t.y,t.decoy,primary,additional)
    require(tuple(lists)==roster(world),'Missing arm')
    return base,views,lists


def evaluate(item,tiles,core,remote):
    b = item.branch
    if (b.core[:2],item.remote[:2])!=(core,remote):
        return 0,'.','.'
    matches = [match(tiles[ks[0][:2]],tuple(k[2] for k in ks))
               for ks in (b.left,(b.core,),b.right,(item.remote,))]
    aligned = project_group(item.group,matches[0][0]<0,matches[2][0]<0)
    return aligned,number(min(v[1] for v in matches)),number(min(v[2] for v in matches))


def trial(pop,rep,arrays,source):
    t,cache,visible,possible = simulate(pop,rep,arrays,source)
    for mode in MODES:
        for world in WORLDS:
            base,views,lists = graphs(cache[mode],world,t)
            for arm,(examined,eligible,short) in lists.items():
                key = f'{pop}-{rep}-{mode}-{world}-{arm}'
                tiles = views.get(arm,base)
                fresh = {k:v.fresh for k,v in tiles.items()}
                remote = t.z if arm in ADDITIONAL else t.y
                truth = (9 if world in EXTRA and arm=='y' else
                         0 if arm in ADDITIONAL and world=='positive' else t.groups[world])
                q = dict(key=key,pop=pop,rep=rep,mode=mode,world=world,arm=arm,
                         x_c=t.x[0],x_pos=t.x[1],y_c=t.y[0],y_pos=t.y[1],
                         z_c=t.z[0],z_pos=t.z[1],w_c=t.decoy[0],w_pos=t.decoy[1],
                         truth=truth,examined=examined,eligible=eligible,short=len(short),
                         observed=visible if mode=='sparse' else 2*possible,
                         possible=possible if mode=='sparse' else 2*possible)
                rows = []
                for rank,item in enumerate(short,1):
                    strength,ok,counts,total = replicate(item,fresh)
                    aligned,f1,gain = evaluate(item,tiles,t.x,remote)
                    b = item.branch
                    rows.append(dict(key=key,rank=rank,c=b.core[0],pos=b.core[1],x=b.core[2],
                                     left=','.join(str(k[2]) for k in b.left),
                                     right=','.join(str(k[2]) for k in b.right),
                                     other=item.remote[0],start=item.remote[1],y=item.remote[2],
                                     group=item.group,fit=number(item.score),
                                     counts=vector(item.counts),mass=vector(item.totals),
                                     fresh=vector(counts),total=vector(total),ok=ok,
                                     score=number(strength),aligned=aligned,f1=f1,gain=gain))
                yield q,rows


def batch(pop):
    arrays = population(SOURCE,pop)
    searches,candidates = [],[]
    for rep in range(N):
        for q,rows in trial(pop,rep,arrays,SOURCE):
            searches.append(q)
            candidates.extend(rows)
    print('Completed',pop,flush=True)
    return searches,candidates


def run(args):
    bind()
    SOURCE.update(prepare(args.panel,args.phased,args.plan))
    with mp.get_context('fork').Pool(args.workers) as workers:
        parts = workers.map(batch,CAL+TEST)
    save(args.output,dict(searches=[r for s,_ in parts for r in s],
                          candidates=[r for _,c in parts for r in c]))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('plan','panel','phased','output'):
        parser.add_argument(name,type=Path)
    parser.add_argument('--workers',type=int,default=2)
    run(parser.parse_args())
