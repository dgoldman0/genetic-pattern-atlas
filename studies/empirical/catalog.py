"""Freeze two catalogues on independent historical samples. Never fit on the two search sets."""
from dataclasses import dataclass
import numpy as np

from records_io import PINS, ROOT, ROLES, bind, digest, plan, read, require, sha
from score import load_tv_map, unpack_dosage
from vertices import learn, transfer


@dataclass
class Matrix:
    xkeys: list
    ykeys: list
    x: np.ndarray      # branch by four cells by observation
    y: np.ndarray      # observation by distant pattern


def inputs(folder,selection):
    bind()
    roles = {name:np.array(group,int) for name,group in plan(selection)['roles'].items()}
    for name in ('panel.tsv','markers.snp','panel.npz'):
        pin = PINS['merged_45panel/'+name]
        path = folder/name
        require(path.stat().st_size==int(pin['bytes']) and digest(path)==pin['sha256'],name)
    with np.load(folder/'panel.npz') as z:
        require(z['genetic_id'].tolist()==[r['genetic_id'] for r in read(folder/'panel.tsv')],
                'Panel row order')
        require(str(z['snp_sha256'])==PINS['merged_45panel/markers.snp']['sha256'],'Map order')
        packed = z['packed_mat']
    packed.setflags(write=False)
    tv = load_tv_map(folder/'markers.snp')
    return roles,packed,tv


def calls(a):
    # Keep unambiguous single draws only. 1 is heterozygous, 3 is absent.
    return np.array([0,-1,1,-1],dtype=np.int8)[a]


def priorities(ref,net):
    """Score one marker at a time for coverage and dispersion among reference panels."""
    valid = (ref>=0).astype(float)
    ones = (ref==1).astype(float)
    n = valid.sum(0)
    prob = (ones.sum(0)+.5)/(n+1)
    group = np.eye(int(net.max())+1)[net].T
    count = group@valid
    smooth = (group@ones+10*prob)/(count+10)
    spread = (count*(smooth-prob)**2).sum(0)/np.maximum(n,1)
    minor = np.minimum(prob,1-prob)
    cover = n/len(ref)
    varying = np.where((minor>=.2)&(cover>=.30),spread*cover**2,-1)
    anchor = np.where((minor>=.04)&(minor<=.35)&(cover>=.30),cover*(1-minor),-1)
    return prob,varying,anchor


def direct(cm,offset,ref,net,odd):
    if not len(cm):
        return None
    prob,varying,anchor = priorities(ref,net)
    def best(a,b,values):
        score = np.where((cm>=offset+a)&(cm<offset+b),values,-1)
        return int(score.argmax()) if score.max()>=0 else None
    cols = ([best(0,2,varying),best(2,4,anchor),best(4,6,varying)] if odd
            else [best(0,3,varying),best(3,6,anchor)])
    if None in cols:
        return None
    return cols,(prob[cols]>=.5).astype(int)


def observed(data,major):
    if len(major)==3:
        left,x,right = data.T
        return np.array([(x==major[1])&(left==a)&(right==b)
                         for a in (0,1) for b in (0,1)],float)
    valid = (data>=0).all(1)
    return np.where(valid,(data[:,0]!=major[0])&(data[:,1]==major[1]),np.nan)


def sparse(ref,fit,subjects):
    n = (ref>=0).sum(0)
    p = ((ref==1).sum(0)+.5)/(n+1)
    use = (n>=80)&(p>=.025)&(p<=.975)
    model = learn(fit[:,use],p[use])
    if model is None:
        return None
    index = np.argsort(-np.nansum(model.membership,axis=(1,2)),kind='stable')
    fingerprint = sha(np.round(model.sequence[index],10).astype('<f8').tobytes())
    projected = {name:transfer(model,a[:,use],p[use])[index,:,0] for name,a in subjects.items()}
    return index,projected,fingerprint,int(use.sum())


def blocks(tv):
    for c in range(1,23):
        cm,cols = tv[c]
        for start in range(0,int(cm.max())-5,8):
            i,j = np.searchsorted(cm,[start,start+6])
            yield c,start,cm[i:j],cols[i:j]


def metadata(path,required):
    names = {}
    with path.open() as f:
        for i,line in enumerate(f):
            if i in required:
                marker,c,g,bp,a,b = line.split()
                names[i] = f'{marker}@{bp}[{a}/{b}]'
    require(len(names)==len(required),'Marker identity')
    return names


def construct(folder,selection,validation):
    roles,packed,tv = inputs(folder,selection)
    phases = ROLES[2:] if validation else ('discovery',)
    known = ROLES if validation else ROLES[:3]
    dosage = {r:np.zeros(4,dtype=np.int64) for r in known}
    coverage = {r:np.zeros(len(roles[r]),int) for r in phases}
    direct_x,direct_y,learned,details = {},{},{},[]
    used = set()
    for c,start,cm,cols in blocks(tv):
        k = (c,start)
        data = {}
        for r in known:
            raw = unpack_dosage(packed,roles[r][:,0],cols)
            dosage[r] += np.bincount(raw.ravel(),minlength=4)
            data[r] = calls(raw)
            if r in phases:
                coverage[r] += (data[r]>=0).sum(1)
        ref = data['reference']
        direct_result = direct(cm,start,ref,roles['reference'][:,2],c%2)
        entry = dict(chrom=c,start=start,markers=len(cm),direct='.',major='.',
                     fit_markers=0,templates=0,fingerprint='.')
        if direct_result is not None:
            which,major = direct_result
            entry['direct'] = tuple(int(j) for j in cols[which])
            entry['major'] = ','.join(str(2*x) for x in major)
            used.update(entry['direct'])
            dest = direct_x if c%2 else direct_y
            dest[k] = {r:observed(data[r][:,which],major) for r in phases}
        inferred = sparse(ref,data['catalog'],{r:data[r] for r in phases})
        if inferred is not None:
            index,learned[k],fp,count = inferred
            entry.update(fit_markers=count,templates=len(index),fingerprint=fp)
        details.append(entry)
    names = metadata(folder/'markers.snp',used)
    for entry in details:
        if entry['direct']!='.':
            entry['direct'] = ','.join(names[i] for i in entry['direct'])
    lx,ly = {},{}
    for k,patterns in learned.items():
        c,start = k
        if not c%2:
            ly[k] = {r:patterns[r][0] for r in phases}
            continue
        left,right = learned.get((c,start-8)),learned.get((c,start+8))
        if (start%24!=8 or left is None or right is None or
            len(left['discovery'])<2 or len(right['discovery'])<2):
            continue
        lx[k] = {r:np.nan_to_num(np.array([a*patterns[r][0]*b
                     for a in left[r][:2] for b in right[r][:2]])) for r in phases}
    mat,meta,stats = {},{},[]
    for r in known:
        total = sum(dosage[r])
        stats.append(dict(role=r,people=len(roles[r]),zero=dosage[r][0],heterozygous=dosage[r][1],
                          two=dosage[r][2],missing=dosage[r][3],slots=total))
        if r not in phases:
            continue
        n = len(roles[r])
        def matrix(a,b):
            x = np.array([v[r] for v in a.values()]).reshape(len(a),4,n)
            y = np.array([v[r] for v in b.values()]).reshape(len(b),n).T
            return Matrix(list(a),list(b),x,y)
        mat[r] = dict(observed=matrix(direct_x,direct_y),template=matrix(lx,ly))
        band = np.minimum(4,coverage[r]*5//(total//n))
        meta[r] = np.column_stack([roles[r][:,1:],band])
    return mat,meta,stats,details
