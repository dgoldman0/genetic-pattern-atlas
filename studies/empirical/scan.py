"""Discovery uses only the first sample. Tests reuse fixed groups and their discovery rates."""
import numpy as np

from search import DIRECTIONS, HIGH, scores


def support(count,total):
    ones = count.sum(axis=-1)
    size = total.sum(axis=-1)
    return ((total.min(axis=-1)>=12-1e-8)&(size>=80-1e-8)&
            (ones>=10-1e-8)&(size-ones>=10-1e-8))


def association(count,total):
    r = count/np.maximum(total,1e-12)
    forms = scores(count.T,total.T).T
    best = forms.argmax(axis=1)
    q = (count.sum(1)+.5)/(total.sum(1)+1)
    def z(group):
        direction = DIRECTIONS[group]
        v = (direction**2/np.maximum(total,1e-12)).sum(1)*q*(1-q)
        return np.round((direction*r).sum(1)/np.sqrt(v),9)
    return best+1,z(best),z(8)


def counts(m,order):
    flat = m.x.reshape(len(m.xkeys)*4,len(order))
    y = m.y[order]
    def aggregate(a):
        return (flat@a).reshape(len(m.xkeys),4,len(m.ykeys)).transpose(0,2,1)
    return aggregate(np.nan_to_num(y)),aggregate(np.isfinite(y).astype(float))


def vector(x):
    return ','.join(f'{n:.10f}' for n in x)


def select(m,order,method):
    """Up to one branch per odd chromosome, two partners on different even chromosomes."""
    y,n = counts(m,order)
    ix,iy = np.nonzero(support(y,n))
    info = dict(method=method,branches=len(m.xkeys),partners=len(m.ykeys),
                examined=len(m.xkeys)*len(m.ykeys),supported=len(ix),selected=0)
    if not len(ix):
        return [],info
    g,z,interaction = association(y[ix,iy],n[ix,iy])
    rank = np.argsort(-z,kind='stable')
    xchrom = np.array([k[0] for k in m.xkeys])[ix]
    ychrom = np.array([k[0] for k in m.ykeys])[iy]
    rows = []
    for c in np.unique(xchrom):
        options = rank[xchrom[rank]==c]
        top = options[0]
        extra = options[(ix[options]==ix[top])&(ychrom[options]!=ychrom[top])]
        for slot,j in enumerate([top]+list(extra[:1]),1):
            a,b = int(ix[j]),int(iy[j])
            yc,yp = m.ykeys[b]
            rows.append(dict(method=method,x=int(c),start=m.xkeys[a][1],slot=slot,
                             y=yc,pos=yp,group=int(g[j]),discovery=vector(y[a,b]),
                             mass=vector(n[a,b]),rank_score=f'{z[j]:.9f}',
                             interaction=f'{interaction[j]:.9f}'))
    info['selected'] = len(rows)
    return rows,info


def readvec(s):
    return np.fromstring(s,sep=',')


def rate_prediction(hits,total,high):
    def estimate(idx):
        return (hits[idx].sum()+.5)/(total[idx].sum()+1)
    return np.where(high,estimate(high),estimate(~high))


def gain(d,m,y,n,group):
    # Squared error on a binary outcome, or its expectation under the Y membership.
    def loss(a):
        return (y*(1-a)**2+(n-y)*a**2).sum()/n.sum()
    base = (d.sum()+.5)/(m.sum()+1)
    q = rate_prediction(d,m,HIGH[group-1])
    one = [rate_prediction(d,m,HIGH[g-1]) for g in (12,10)]
    def train_loss(a):
        return (d*(1-a)**2+(m-d)*a**2).sum()
    single = min(one,key=train_loss)
    design = np.array([[1,0,0],[1,0,1],[1,1,0],[1,1,1]],float)
    additive = np.clip(design @ np.linalg.solve(design.T@(m[:,None]*design),design.T@d),0,1)
    return loss(base)-loss(q),loss(single)-loss(q),loss(additive)-loss(q)


def confirm(m,order,proposals):
    if not proposals:
        return []
    lookup_x = {k:i for i,k in enumerate(m.xkeys)}
    lookup_y = {k:i for i,k in enumerate(m.ykeys)}
    a = [lookup_x[int(p['x']),int(p['start'])] for p in proposals]
    b = [lookup_y[int(p['y']),int(p['pos'])] for p in proposals]
    cells = m.x[a]
    partner = m.y[:,b].T[:,order]
    def dot(v):
        return np.einsum('ikj,ij->ik',cells,v)
    y,n = dot(np.nan_to_num(partner)),dot(np.isfinite(partner))
    ok = support(y,n)
    groups,_,iz = association(y,n)
    rows = []
    for i,p in enumerate(proposals):
        g = int(p['group'])
        d,t = readvec(p['discovery']),readvec(p['mass'])
        diff = DIRECTIONS[g-1] @ (d/t)
        if not ok[i]:
            rows.append(dict(**p,observed=vector(y[i]),total=vector(n[i]),valid=0,
                             fresh=0,fit=f'{diff:.9f}',test='.',joint='0',nonadditive='0',
                             baseline='.',single='.',additive='.'))
            continue
        rates = y[i]/n[i]
        direction = DIRECTIONS[g-1]
        gap = direction@rates
        q = (y[i].sum()+.5)/(n[i].sum()+1)
        z = gap/np.sqrt((direction**2/n[i]).sum()*q*(1-q))
        joint = max(0.,min(float(p['rank_score']),z))
        val = float(p['interaction'])
        nonadd = max(0.,min(abs(val),np.sign(val)*iz[i]))
        base,one,add = gain(d,t,y[i],n[i],g)
        rows.append(dict(**p,observed=vector(y[i]),total=vector(n[i]),valid=1,
                         fresh=int(groups[i]),fit=f'{diff:.9f}',test=f'{gap:.9f}',
                         joint=f'{joint:.9f}',nonadditive=f'{nonadd:.9f}',
                         baseline=f'{base:.10f}',single=f'{one:.10f}',additive=f'{add:.10f}'))
    return rows


def strata(meta,control):
    # Columns are normalized site, source network, assay, millennium, coverage fifth.
    cols = [2,4] if control=='technical' else [0,1,2,3,4]
    _,labels,counts = np.unique(meta[:,cols],axis=0,return_inverse=True,return_counts=True)
    labels = labels.ravel()
    return labels,np.argsort(labels,kind='stable'),int(counts[counts>1].sum())


def permute(rng,groups):
    labels,ordered,_ = groups
    result = np.empty(len(labels),int)
    result[ordered] = np.lexsort((rng.random(len(labels)),labels))
    return result
