"""Residual hot low-density CIE rate-balance engine, not a source of atomic data.

Only complete, explicitly supplied adjacent total-rate chains are solvable.
Each link is q -> q+1 ionization and q+1 -> q total recombination (RR+DR).
A modeled source must establish compatible density/distribution domains before
use; this numerical module does not qualify a physical dataset. No multi-electron
ionization, pairs, NEI, or extrapolation. Unknown fractions and ne remain NaN.
"""
from dataclasses import dataclass
import numpy as np
from scipy.special import logsumexp
from .state import IonLayout

TMIN=1e9

@dataclass(frozen=True)
class RateLink:
    Z:int
    q:int
    temperature_K:object
    ionization_cm3_s:object
    total_recombination_cm3_s:object
    node_enabled:object
    interval_enabled:object
    provenance:str
    distribution:str='Maxwell-Juttner'
    density_limit_cm3:float=100.
    def __post_init__(self):
        if (type(self.Z) is not int or type(self.q) is not int or not 1<=self.Z<=118
            or not 0<=self.q<self.Z or not self.provenance.strip()
            or self.distribution!='Maxwell-Juttner' or not np.isfinite(self.density_limit_cm3)
            or self.density_limit_cm3<=0):raise ValueError('link identity/domain')
        t,s,r=[np.array(v,float,copy=True) for v in (self.temperature_K,self.ionization_cm3_s,self.total_recombination_cm3_s)]
        n,i=[np.array(v,copy=True) for v in (self.node_enabled,self.interval_enabled)]
        if (t.ndim!=1 or not len(t) or not np.isfinite(t).all() or np.any(t<=0) or np.any(np.diff(t)<=0)
            or s.shape!=t.shape or r.shape!=t.shape or n.shape!=t.shape or i.shape!=(len(t)-1,)
            or n.dtype.kind!='b' or i.dtype.kind!='b'):raise ValueError('link table shape')
        valid=np.isfinite(s)&np.isfinite(r)&(s>0)&(r>0)
        if np.any(n&~valid) or np.any(i&~(n[:-1]&n[1:])):raise ValueError('enabled invalid rate or endpoints')
        for k,v in zip(('temperature_K','ionization_cm3_s','total_recombination_cm3_s','node_enabled','interval_enabled'),(t,s,r,n,i)):
            v.setflags(write=False);object.__setattr__(self,k,v)
    def logs(self,t,ne_upper):
        t,ne_upper=np.broadcast_arrays(np.asarray(t,float),np.asarray(ne_upper,float))
        a=np.full(t.shape,np.nan);b=a.copy();ts=self.temperature_K
        ok=np.isfinite(t)&(t>TMIN)&np.isfinite(ne_upper)&(ne_upper>=0)&(ne_upper<=self.density_limit_cm3)
        j=np.searchsorted(ts,t); k=np.minimum(j,len(ts)-1)
        exact=(j<len(ts))&(ts[k]==t)
        m=ok&exact&self.node_enabled[k]
        a[m]=np.log(self.ionization_cm3_s[k[m]]);b[m]=np.log(self.total_recombination_cm3_s[k[m]])
        if len(ts)>1:
            k=np.clip(j-1,0,len(ts)-2);m=ok&~exact&(j>0)&(j<len(ts))&self.interval_enabled[k]
            l=k[m];w=np.log(t[m]/ts[l])/np.log(ts[l+1]/ts[l])
            for y,v in ((a,self.ionization_cm3_s),(b,self.total_recombination_cm3_s)):
                y[m]=(1-w)*np.log(v[l])+w*np.log(v[l+1])
        return a,b

def solve(layout,abundance,temperature_K,nH_cm3,links):
    """Full chain per element only; electron closure only for all elements.

    Use fully stripped *upper bound* on electron density to conservatively
    enforce every link's low-density limit. This is not an electron solution.
    Only residual T>1e9 K is eligible. Returns (fractions, ne, element_supported).
    """
    if not isinstance(layout,IonLayout):raise ValueError('layout')
    t,nh=np.asarray(temperature_K,float),np.asarray(nH_cm3,float);ab=np.asarray(abundance,float)
    if (t.ndim!=1 or t.shape!=nh.shape or ab.shape!=(len(layout.atomic_numbers),)
       or not all(np.isfinite(v).all() for v in (t,nh,ab))
       or np.any(t<=0) or np.any(nh<=0) or np.any(ab<0) or ab[0]!=1):raise ValueError('state')
    index={}
    for p in links:
        key=(p.Z,p.q)
        if key in index or p.Z not in layout.atomic_numbers:raise ValueError('duplicate/foreign link')
        index[key]=p
    ne_upper=nh*(ab@np.asarray(layout.atomic_numbers))
    if not np.isfinite(ne_upper).all():raise ValueError('density overflow')
    f=np.full((len(t),layout.nstages),np.nan);mask=np.zeros((len(t),len(ab)),bool);ne=np.full(len(t),np.nan)
    for j,(Z,lo,hi) in enumerate(zip(layout.atomic_numbers,layout.offsets[:-1],layout.offsets[1:])):
        if any((Z,q) not in index for q in range(Z)):continue
        a,b=map(np.column_stack,zip(*(index[Z,q].logs(t,ne_upper) for q in range(Z))))
        m=np.all(np.isfinite(a)&np.isfinite(b),axis=1)
        if not m.any():continue
        logw=np.column_stack((np.zeros(m.sum()),np.cumsum(a[m]-b[m],axis=1)))
        logw-=logsumexp(logw,axis=1,keepdims=True)
        # check stationary adjacent flux equality in log space before exponentiation
        if not np.allclose(logw[:,:-1]+a[m],logw[:,1:]+b[m],rtol=0,atol=5e-10):raise ValueError('balance residual')
        v=np.exp(logw)
        if not np.allclose(v.sum(1),1,rtol=0,atol=1e-11):raise ValueError('normalization')
        f[m,lo:hi]=v;mask[m,j]=True
    allm=mask.all(1)
    weights=np.concatenate([a*np.arange(z+1) for z,a in zip(layout.atomic_numbers,ab)])
    ne[allm]=nh[allm]*(f[allm]@weights)
    if np.any(ne[allm]>ne_upper[allm]*(1+1e-12)):raise ValueError('electron closure')
    return f,ne,mask
