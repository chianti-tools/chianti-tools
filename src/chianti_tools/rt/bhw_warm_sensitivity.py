"""M12.11.5 diagnostics: disjoint parent bins, signed power, explicit support.

No numerical emission/transport kernels are modified. A parent sums actual
child phase powers, not interpolated point emissivities. Unknown support
remains a separate volume, never interpreted as physical zero luminosity.
"""
import numpy as np
from .bhw_coarsen import coords,flatten

LINES=('OIII_5007','OIII_4363','FeXXVI_Lyalpha1','FeXXVI_Lyalpha2')
BASE=32

def parent_ids(side,ids,base=BASE):
    side=np.asarray(side);ids=np.asarray(ids)
    if side.shape!=ids.shape or side.ndim!=1 or side.dtype.kind not in 'iu' or ids.dtype.kind not in 'iu':
        raise ValueError('integer dyadic leaf keys required')
    if base<=0 or base&(base-1) or np.any(side<base) or np.any(side%base) or np.any(side&(side-1)) or np.any(ids<0) or np.any(ids>=side.astype(np.int64)**3):
        raise ValueError('leaf outside parent lattice')
    out=np.empty_like(ids,dtype=np.int64)
    for n in np.unique(side):
        m=side==n
        out[m]=flatten(coords(ids[m],int(n))//(int(n)//base),base)
    return out

def accumulate(parent,power,code,volume,npaths,base=BASE):
    parent=np.asarray(parent);power=np.asarray(power);code=np.asarray(code);volume=np.asarray(volume)
    if power.shape!=code.shape or power.shape!=(len(parent),3,len(LINES)) or volume.shape!=power.shape[:2] or np.any(parent<0) or np.any(parent>=base**3):
        raise ValueError('invalid dimensions or parent')
    if not np.all(np.isfinite(power)&(power>=0)) or not np.all(np.isfinite(volume)&(volume>=0)) or code.dtype.kind not in 'iu' or np.any(code<0) or np.any(code>=npaths) or np.any(power[code==0]) or np.any(power[volume==0]):
        raise ValueError('invalid power or support')
    p=np.zeros((base**3,3,len(LINES))); v=np.zeros(p.shape+(npaths,))
    np.add.at(p,parent,power)
    ledger=np.zeros((3,len(LINES),npaths))
    for phase in range(3):
        for j in range(len(LINES)):
            for k in range(npaths):
                m=code[:,phase,j]==k
                np.add.at(v[:,phase,j,k],parent[m],volume[m,phase])
                ledger[phase,j,k]=power[m,phase,j].sum()
    return p,v,ledger

def signed_summary(reference,candidate):
    a=np.asarray(reference);b=np.asarray(candidate)
    if a.shape!=b.shape or a.ndim!=1 or not np.all(np.isfinite(a)&(a>=0)) or not np.all(np.isfinite(b)&(b>=0)):
        raise ValueError('invalid matched powers')
    d=b-a; pos=np.maximum(d,0); neg=np.maximum(-d,0)
    order=np.lexsort((np.arange(len(d)),-pos))
    positive=pos.sum()
    top=[]
    for k in (1,10,100):
        top.append(float(pos[order[:k]].sum()/positive) if positive else None)
    return dict(reference=float(a.sum()),candidate=float(b.sum()),net=float(d.sum()),positive=float(positive),negative=float(neg.sum()),
                top_positive_fraction_1_10_100=top,top_parent_ids=[int(i) for i in order[:min(20,len(order))] if pos[i]>0])
