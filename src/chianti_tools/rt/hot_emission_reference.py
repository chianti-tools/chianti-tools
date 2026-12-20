"""D5e.5 independent *diagnostic* total RR and bolometric e-e references.

Badnell 2006 ApJS 167,334, table 1: initial ground-state total RR
(not line emissivity). No extrapolation or population changes.
"""
import numpy as np
from .bhw_prepare import require
from .relativistic_continuum import K_EV, REST_EV

Z_LIST=(1,2,6,7,8,10,12,14,16,26)
# Conservative comparison scope, not a theorem of relativistic accuracy.
T_CLASSICAL=.05*REST_EV/K_EV
CHANNELS=tuple((z,n) for z in Z_LIST for n in (0,1) if z>n)

def read_table(path):
    fits={}
    for line in path.read_text().splitlines():
        s=line.strip()
        if not s or s.startswith(('#','-','Z|')):continue
        p=[v.strip() for v in s.split('|')]
        require(len(p)==8,'Badnell field count')
        z,n=int(p[0]),int(p[1])
        a,b,t0,t1=map(float,p[2:6])
        require(bool(p[6])==bool(p[7]),'paired correction')
        c,t2=map(float,p[6:8]) if p[6] else (0.,0.)
        require(1<=z and 0<=n<z and (z,n) not in fits and
                np.isfinite([a,b,t0,t1,c,t2]).all() and min(a,t0,t1)>0 and t2>=0,'Badnell row')
        fits[z,n]=(a,b,t0,t1,c,t2)
    require(len(fits)==330 and set(CHANNELS)<=set(fits),'complete published fit table')
    return fits

def bounds(z,n):
    require((z,n) in CHANNELS,'unsupported ion')
    return 10.*(z-n)**2,1e7*(z-n)**2

def total_rr(t,z,n,fit):
    """Return rate and support mask; unknown entries use NaN, not zeros."""
    t=np.asarray(t,float);lo,hi=bounds(z,n)
    require(np.isfinite(t).all() and (t>0).all(),'invalid T')
    m=(t>=lo)&(t<=hi)&(t<=T_CLASSICAL)
    y=np.full(t.shape,np.nan);a,b,t0,t1,c,t2=fit
    x=t[m];b=b+c*np.exp(-t2/x)
    u,v=np.sqrt(x/t0),np.sqrt(x/t1)
    y[m]=np.exp(np.log(a)-np.log(u)-(1-b)*np.log1p(u)-(1+b)*np.log1p(v))
    require(np.isfinite(y[m]).all() and (y[m]>0).all(),'positive RR')
    return y,m

def ee_svensson(t):
    """Narayan & Yi 1995 Eq. (3.7) low-theta e-e bolometric fit only.
    No spectral inference. Restrict to hot checkpoint domain."""
    t=np.asarray(t,float)
    require(np.isfinite(t).all() and ((t>=1e8)&(t<=1e9)).all(),'outside benchmark domain')
    x=K_EV*t/REST_EV
    return 2.56e-22*x**1.5*(1+1.10*x+x*x-1.25*x**2.5)

def state_em(nh,ne,v,f,ab):
    nh,ne,v,f,ab=map(np.asarray,(nh,ne,v,f,ab))
    require(nh.ndim==1 and ne.shape==v.shape==nh.shape and f.shape==(len(nh),sum(z+1 for z in Z_LIST)) and ab.shape==(10,), 'state shape')
    require(all(np.isfinite(x).all() for x in (nh,ne,v,f,ab)) and (nh>0).all() and (ne>=0).all() and (v>0).all() and (f>=0).all() and (ab>0).all(),'invalid state')
    offset=0;charge=np.zeros(len(nh));em=[]
    for z,a in zip(Z_LIST,ab):
        block=f[:,offset:offset+z+1];offset+=z+1
        require(np.allclose(block.sum(1),1,rtol=0,atol=2e-12),'frozen charge closure')
        charge+=a*(block@np.arange(z+1))
        for n in (0,1):
            if z>n:em.append(nh*ne*v*a*block[:,z-n])
    require(np.allclose(ne,nh*charge,rtol=2e-10,atol=0),'frozen electron closure')
    return np.stack(em,axis=1)
