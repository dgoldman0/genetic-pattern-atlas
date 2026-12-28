"""Make the site split from the release and roster without accessing the genotype matrix."""
import argparse
from collections import defaultdict
from pathlib import Path
import unicodedata

from records_io import (bind, COLLECTION, digest, dump, read, require,
                        ROLES, ROOT, table)
from select_routes import Cohort, key
from select_families import components


def normalize(label):
    return ''.join(c for c in unicodedata.normalize('NFKD',label).casefold() if c.isalnum())


def partition(folder,path):
    bind()
    cohort = Cohort(folder,path)
    panel = cohort.identity.layer.panel
    people = panel.people
    relationships = read(folder/'context/merged/relationships.tsv')
    # Carry non-primary endpoints through the full graph before choosing representatives.
    links = [(a,b) for a,b in cohort.groups.items()]
    links.extend((r['a'],r['b']) for r in relationships)
    group = components(links)
    candidates = sorted(cohort.index,key=lambda u:key('93001',u))
    one = {}
    for u in candidates:
        one.setdefault(group.get(u,u),u)
    by_site = defaultdict(list)
    for u in one.values():
        record = people[u]
        site = normalize(record['site'])
        if site not in ('','none','unknown','na') and float(record['mean_ce'])<1900:
            by_site[site].append(u)
    sample = {role:[] for role in ROLES}
    nets = sorted({n for u in cohort.index for n in cohort.membership[u]})
    for site_id,site in enumerate(sorted(by_site)):
        slot = int(key('93002',site),16)%100
        role = ROLES[0 if slot<12 else 1 if slot<20 else 2 if slot<60 else 3]
        for u in by_site[site][:8]:
            r = people[u]
            assay = r['assay'].casefold()
            method = 0 if '1240k' in assay else 1 if 'shotgun' in assay else 2
            net = min(cohort.membership[u])
            sample[role].append([cohort.index[u],site_id,nets.index(net),method,
                                 int(float(r['mean_ce'])//1000)])
    combined = [r for group in sample.values() for r in group]
    total = len(combined)
    require(len({r[0] for r in combined})==total,'Duplicated row')
    require(len({cohort.roster[r[0]]['master_id'] for r in combined})==total,'Duplicated person')
    require(sum(len({r[1] for r in v}) for v in sample.values())==len(by_site),'Site reused')
    return dict(collection=COLLECTION,roles=sample),dict(eligible=len(candidates),components=len(one),
                                                        sites=len(by_site),used=total)


def run(args):
    obj,meta = partition(args.release,args.roster)
    for key,items in obj['roles'].items():
        meta[key]=len(items)
        meta[key+'_sites']=len({r[1] for r in items})
    args.output.mkdir(parents=True,exist_ok=False)
    path = args.output/'plan.json'
    dump(path,obj)
    meta.update(bytes=path.stat().st_size,sha256=digest(path))
    (args.output/'selection.tsv').write_bytes(table([meta]))
    if (ROOT/'selection.tsv').exists():
        require((ROOT/'selection.tsv').read_bytes()==table([meta]),'Changed site split')
    print(meta)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('release','roster','output'):
        parser.add_argument(name,type=Path)
    run(parser.parse_args())
