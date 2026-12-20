"""Residual native state capture and conditional pair-free e-e bounds.

No physical rate-chain approval is supplied by D5e6c. Therefore no point
populations, point electron density, or line luminosities are inferred.
The e-e bound is conditional on the ten-element composition, no pairs,
hydro T=electron T, and the accepted finite photon window.
"""
import numpy as np
from .bhw_prepare import require
from .relativistic_continuum import BANDS,TMAX

Z=(1,2,6,7,8,10,12,14,16,26)

def ceiling(ab):
    ab=np.asarray(ab,float)
    require(ab.shape==(10,) and np.isfinite(ab).all() and (ab>0).all() and ab[0]==1,'composition')
    return float(ab@np.array(Z))

def electron_inventory(mass,volume,mass_per_h,ab):
    """Exact mass-derived H-nucleus number and conditional total electron ceiling."""
    m,v=map(lambda x:np.asarray(x,float),(mass,volume))
    require(m.shape==v.shape and np.isfinite(m).all() and np.isfinite(v).all() and (m>=0).all() and (v>=0).all() and np.array_equal(m==0,v==0) and np.isfinite(mass_per_h) and mass_per_h>0,'mass volume')
    H=m/mass_per_h
    d=np.divide(H,v,out=np.full(v.shape,np.nan),where=v>0)
    return H,H*ceiling(ab),d

def evaluate(t,nh,v,ab,model):
    t,nh,v=map(lambda x:np.asarray(x,float),(t,nh,v))
    require(t.ndim==1 and t.shape==nh.shape==v.shape and all(np.isfinite(x).all() for x in (t,nh,v)) and (t>1e9).all() and (nh>0).all() and (v>0).all(),'residual state')
    ne=nh*ceiling(ab)
    upper=np.full((len(t),len(BANDS)),np.nan);status=np.zeros(upper.shape,np.uint8)
    eligible=t<=TMAX
    if eligible.any():
        for j,(lo,hi) in enumerate(BANDS):
            rate,s=model.band(t[eligible],lo,hi)
            s=np.asarray(s);rate=np.asarray(rate)
            require(rate.shape==s.shape==(int(eligible.sum()),) and np.isfinite(rate).all() and (rate>=0).all() and np.isin(s,[0,1,2]).all() and np.all(rate[s==0]==0),'coefficient support')
            idx=np.flatnonzero(eligible);u=rate*ne[eligible]**2*v[eligible]
            require(np.isfinite(u).all(),'power overflow')
            upper[idx[s>0],j]=u[s>0];status[idx,j]=s
    return dict(ne_upper_pairfree_cm3=ne,ne_lower_pairfree_cm3=np.zeros(len(t)),
                point_ne_cm3=np.full(len(t),np.nan),element_supported=np.zeros((len(t),10),bool),
                conditional_ee_window_upper_power_erg_s=upper,ee_window_status=status)

def aggregate(ids,phase,v,upper,status,size):
    ids,phase,v,upper,status=map(np.asarray,(ids,phase,v,upper,status))
    require(ids.shape==phase.shape==v.shape and ids.ndim==1 and ids.dtype.kind in 'iu' and phase.dtype.kind in 'iu' and np.all((ids>=0)&(ids<size)) and np.isin(phase,[0,1]).all() and np.all(np.isfinite(v)&(v>0)) and upper.shape==status.shape==(len(v),3) and np.isin(status,[0,1,2]).all() and np.array_equal(np.isnan(upper),status==0) and np.all(np.isfinite(upper[status>0])&(upper[status>0]>=0)),'aggregation inputs')
    power=np.zeros((size,2,3));volume=np.zeros((size,2,3,3))
    for j in range(3):
        for s in range(3):
            m=status[:,j]==s
            np.add.at(volume[:, :, j,s],(ids[m],phase[m]),v[m])
        m=status[:,j]>0
        np.add.at(power[:,:,j],(ids[m],phase[m]),upper[m,j])
    return power,volume
