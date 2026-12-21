"""Conservative optically thin velocity bins, with explicit finite-window tails."""
import numpy as np
from scipy.special import ndtr
from .bhw_prepare import require

KB=1.380649e-16
AMU=1.66053906660e-24
C_KM_S=299792.458

def thermal_sigma(t,mass_amu):
    t=np.asarray(t,float)
    require(np.isfinite(t).all() and (t>0).all() and np.isfinite(mass_amu) and mass_amu>0,'thermal state')
    return np.sqrt(KB*t/(mass_amu*AMU))/1e5

def velocity_edges():
    """5 km/s central bins and logarithmic wings; nested 2:1 refinement."""
    pos=np.r_[np.arange(0.,1000.1,5.),np.geomspace(1000.,30000.,65)[1:]]
    return np.r_[-pos[:0:-1],pos]

def gaussian_bin(a,b):
    """Stable CDF difference including the positive far tail."""
    return np.where(a>=0,ndtr(-a)-ndtr(-b),ndtr(b)-ndtr(a))

def profile(velocity,sigma,power,edges):
    v,s,p,e=map(lambda x:np.asarray(x,float),(velocity,sigma,power,edges))
    require(v.ndim==1 and s.shape==p.shape==v.shape and e.ndim==1 and len(e)>1 and
            all(np.isfinite(x).all() for x in (v,s,p,e)) and (s>=0).all() and (p>=0).all()
            and (np.diff(e)>0).all(),'profile input')
    use=p>0;v,s,p=v[use],s[use],p[use]
    total=float(p.sum());n=len(e)-1
    def histogram(v,p):
        j=np.searchsorted(e,v,side='right')-1;j[v==e[-1]]=n-1
        good=(j>=0)&(j<n)
        return np.bincount(j[good],weights=p[good],minlength=n).astype(float),float(p[v<e[0]].sum()),float(p[v>e[-1]].sum())
    bulk,bl,br=histogram(v,p)
    g=s>0;out,l,r=histogram(v[~g],p[~g]);w=v[g];u=s[g];q=p[g]
    l+=float(np.dot(q,ndtr((e[0]-w)/u)));r+=float(np.dot(q,ndtr((w-e[-1])/u)))
    # Only bins intersecting +/- 9 sigma; omitted Gaussian mass < 2.3e-19.
    lo=np.clip(np.searchsorted(e,w-9*u,side='right')-1,0,n)
    hi=np.clip(np.searchsorted(e,w+9*u,side='left'),0,n)
    for i in range(0,len(w),512):
        sl=slice(i,i+512);a=lo[sl];b=hi[sl]
        k=a[:,None]+np.arange(max(0,int(np.max(b-a,initial=0))))
        ok=k<b[:,None];j=np.minimum(k,n-1)
        prob=gaussian_bin((e[j]-w[sl,None])/u[sl,None],(e[j+1]-w[sl,None])/u[sl,None])
        out+=np.bincount(j[ok],weights=(q[sl,None]*prob)[ok],minlength=n)
    residual=total-float(out.sum())-l-r
    require(abs(residual)<=2e-10*max(total,1e-300) and abs(total-bulk.sum()-bl-br)<=2e-10*max(total,1e-300),'profile luminosity closure')
    mu=float(np.dot(p/total,v)) if total else None
    vb=float(np.dot(p/total,(v-mu)**2)) if total else None
    vt=float(np.dot(p/total,s*s)) if total else None
    return dict(bulk=bulk,thermal=out,bulk_tails=[bl,br],thermal_tails=[l,r],roundoff_erg_s=residual,
                total_erg_s=total,centroid_km_s=mu,bulk_variance_km2_s2=vb,thermal_variance_km2_s2=vt,
                combined_variance_km2_s2=vb+vt if total else None)
