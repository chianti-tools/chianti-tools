"""Explicit ceiling sensitivity on frozen native populations; never a strict extension."""
import numpy as np
from .bhw_prepare import require
from .bhw_xray_lines import NE_MAX
from .bhw_hydrogenic_emission import LINES
from .bhw_hot_metal_ff import CHARGES
from .state import IonLayout

def ceiling_coefficients(t,ne,nodes,values):
    """Per-component last positive supported node, only above that node.
    Missing tables and interior gaps remain unavailable. No density clipping.
    """
    t,ne,nodes,values=map(lambda x:np.asarray(x,float),(t,ne,nodes,values))
    require(t.ndim==1 and ne.shape==t.shape and np.all(np.isfinite(t)&(t>0)&np.isfinite(ne)&(ne>=0))
            and nodes.ndim==1 and values.ndim==2 and len(nodes)==len(values)
            and np.all(np.isfinite(nodes)&(nodes>0)) and np.all(np.diff(nodes)>0)
            and np.all(np.isnan(values)|(np.isfinite(values)&(values>0))),'ceiling coefficient input')
    out=np.full((len(t),values.shape[1]),np.nan); endpoints=np.full(values.shape[1],np.nan)
    for j in range(values.shape[1]):
        ok=np.flatnonzero(np.isfinite(values[:,j]))
        if len(ok):
            k=ok[-1];endpoints[j]=nodes[k]
            m=(t>nodes[k])&(ne<=NE_MAX);out[m,j]=values[k,j]
    return out,endpoints

def state(d,ne_key,f_key):
    t,nh,ne,v,f,ab=[np.asarray(d[k],float) for k in ('temperature_K','nH_cm3',ne_key,'volume_cm3',f_key,'abundance_per_H')]
    l=IonLayout(tuple(map(int,d['atomic_numbers'])))
    require(t.ndim==1 and nh.shape==ne.shape==v.shape==t.shape and f.shape==(len(t),l.nstages)
            and ab.shape==(len(l.atomic_numbers),) and ab[0]==1 and np.all(ab>0)
            and all(np.isfinite(x).all() for x in (t,nh,ne,v,f,ab))
            and np.all(t>1e8) and np.all(nh>0) and np.all(ne>=0) and np.all(v>0) and np.all(f>=0),'frozen state')
    q=np.concatenate([ab[j]*np.arange(z+1) for j,z in enumerate(l.atomic_numbers)])
    for a,b in zip(l.offsets[:-1],l.offsets[1:]):require(np.allclose(f[:,a:b].sum(1),1,rtol=0,atol=2e-12),'fraction closure')
    require(np.allclose(ne,nh*(f@q),rtol=2e-10,atol=0),'electron closure')
    return t,nh,ne,v,f,ab,l

def coefficients(t,ne,tables,ions,rr):
    x=[];xe=[];r=[];re=[]
    for tab,meta in zip(tables,ions,strict=True):
        require(tab['label']==meta['label'],'ion identity')
        a=np.asarray(tab['coefficient'],float).reshape(-1,len(tab['components']))
        c,e=ceiling_coefficients(t,ne,tab['temperature_K'],a);x.append(c);xe.extend(e)
    for _,z,u,l in LINES:
        row=rr[f'Z{z}/A/RR/{u}-{l}'];require(row['process']=='RR','RR only')
        a=np.where(row['node_enabled'],row['coefficient'],np.nan)[:,None]
        c,e=ceiling_coefficients(t,ne,row['T_K'],a);r.append(c);re.extend(e)
    return np.concatenate(x,1),np.concatenate(r,1),np.asarray(xe),np.asarray(re)

def line_power(d,ne_key,f_key,tables,ions,rr):
    t,nh,ne,v,f,ab,l=state(d,ne_key,f_key)
    x,r,xe,re=coefficients(t,ne,tables,ions,rr)
    j=0;em=ne*nh*v
    for tab,meta in zip(tables,ions,strict=True):
        z,q=meta['Z'],meta['charge'];m=len(tab['components'])
        x[:,j:j+m]*=(em*ab[l.atomic_numbers.index(z)]*f[:,l.stage_index(z,q)])[:,None];j+=m
    for j,(_,z,*_) in enumerate(LINES):r[:,j]*=em*ab[l.atomic_numbers.index(z)]*f[:,l.stage_index(z,z)]
    return x,r,xe,re

def reduce(ids,v,p,n):
    ids,v,p=map(np.asarray,(ids,v,p))
    require(ids.shape==v.shape==(len(p),) and ids.dtype.kind in 'iu' and np.all((ids>=0)&(ids<n))
            and np.all(np.isfinite(v)&(v>0)) and np.all(np.isnan(p)|(np.isfinite(p)&(p>=0))),'aggregate')
    power=np.zeros((n,p.shape[1]));volume=np.zeros_like(power)
    for j in range(p.shape[1]):
        m=np.isfinite(p[:,j]);np.add.at(power[:,j],ids[m],p[m,j]);np.add.at(volume[:,j],ids[m],v[m])
    require(np.allclose(power.sum(0),np.nansum(p,0),rtol=2e-12,atol=0),'power conservation')
    return power,volume

def metal_continuum(d,table):
    """Residual bare-metal FF sensitivity; above 1e10 K cap coefficient only.
    Not total continuum; no H/He or partially stripped contribution is implied.
    """
    t,nh,ne,v,f,ab,l=state(d,'extended_ne_cm3','extended_fractions')
    x=table['log10_temperature_K'];a=table['coefficient_erg_cm3_s']
    require(np.array_equal(table['charges'],CHARGES) and a.shape==(len(x),8,3)
            and x[0]==9 and x[-1]==10 and np.all(np.diff(x)>0) and np.all(np.isfinite(a)&(a>0)),'metal table')
    p=np.zeros((len(t),3));lt=np.log10(np.minimum(t,1e10))
    for j,z in enumerate(CHARGES):
        em=ne*nh*v*ab[l.atomic_numbers.index(z)]*f[:,l.stage_index(z,z)]
        for k in range(3):p[:,k]+=em*np.exp(np.interp(lt,x,np.log(a[:,j,k])))
    return p
