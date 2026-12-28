"""Public phased founder arrays and assay masks. No historical alleles enter the search."""
from pathlib import Path
import json

import numpy as np

from protocol import ROOT, SIZE, checked, check_source, PINS, read, digest, require
from score import load_tv_map, unpack_dosage


def prepare(panel,phased,plan_path):
    check_source()
    pin, = read(ROOT.parent/'multilocus/evidence/selection.tsv')
    plan = json.loads(checked(plan_path.read_bytes(),pin))
    require(not set(plan['masks'][0]) & set(plan['masks'][1]), 'Mask split')
    folder = ROOT.parent/'calibration/evidence/panel'
    for name in ('markers.snp','panel.npz','panel.tsv'):
        pin = PINS['merged_45panel/'+name]
        path = panel/name
        require(path.stat().st_size==int(pin['bytes']) and digest(path)==pin['sha256'], name)
    with np.load(panel/'panel.npz') as z:
        require(z['genetic_id'].tolist()==[r['genetic_id'] for r in read(panel/'panel.tsv')], 'Row order')
        require(str(z['snp_sha256'])==PINS['merged_45panel/markers.snp']['sha256'], 'Map order')
        packed = z['packed_mat']
    packed.setflags(write=False)
    tv = load_tv_map(panel/'markers.snp')
    with (panel/'markers.snp').open() as stream:
        bp = np.fromiter((int(line.split()[3]) for line in stream),int)
    return dict(phased=phased,packed=packed,masks=plan['masks'],
                arrays={r['file']:r for r in read(folder/'arrays.tsv')},
                pos={c:dict(zip(bp[index],index)) for c,(_,index) in tv.items()},
                ranges={int(r['chrom']):(int(r['start']),int(r['end']))
                        for r in read(folder/'alignment.tsv')})


def population(source,pop):
    result = {}
    for c,pos in source['pos'].items():
        name = f'{pop}{c}.npz'
        path = source['phased']/name
        checked(path.read_bytes(),source['arrays'][name])
        with np.load(path) as z:
            use = z['tv'].astype(bool) & np.isin(z['bp'],list(pos))
            hap = z['hap'][use].astype(np.int8)
            require(hap.shape[1]>=SIZE+6 and hap.shape[2]==2, 'Founder supply')
            result[c] = (z['cm'][use],hap,(z['ac'][use]+.5)/81,
                         np.array([pos[b] for b in z['bp'][use]],int))
    require(len({a[1].shape[1] for a in result.values()})==1,'Population size')
    return result


def draw_roles(rng,count,masks):
    # Distinct donor sets for planted sequences, discovery backgrounds
    # and replication backgrounds. Each donor supplies two phased copies.
    donors = rng.choice(count,SIZE+6,replace=False)
    founders = donors[:6]
    backgrounds = donors[6:].reshape(2,SIZE//2)
    observations = rng.choice(masks,2*SIZE,replace=False).reshape(2,SIZE)
    return founders, backgrounds, observations


def chromosome(array,roles,packed,rng):
    cm,hap,p,cols = array
    founders,backgrounds,observations = roles
    donor = hap[:,founders,rng.integers(2,size=6)].T
    sides = []
    for ids,mask in zip(backgrounds,observations):
        h = hap[:,ids].reshape(len(cm),SIZE).T
        first = rng.permutation(SIZE)
        # Two cyclic permutations keep each incidental copy at frequency two.
        second = np.roll(first,int(rng.integers(1,SIZE)))
        dip = np.stack([h[first],h[second]],axis=1)
        sides.append((dip,rng.integers(2,size=SIZE),rng.integers(2,size=SIZE),
                      unpack_dosage(packed,mask,cols)!=3))
    return cm,donor,p,sides
