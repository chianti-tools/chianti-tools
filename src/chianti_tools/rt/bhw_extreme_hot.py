"""D5a: conditional stripped electron-ion continuum ONLY, 1e9<T<=1e10 K.

No CIE extrapolation, no pair equilibrium, e-e continuum, bound processes,
or above-limit/source emission. All-ion electron pool is an explicit assumed
fully stripped closure, not a solved population. Prior D4 remains unchanged.
"""
import numpy as np
from .bhw_prepare import require
from .bhw_hot_metal_ff import CHARGES, BANDS, FF_CONSTANT, K_EV, RY_EV

TLO,THI=1e9,1e10
THERMAL_REST_K=5.92989658e9
REASONS=("warm_PIE","hot_CIE","conditional_residual_1e9_1e10","above_1e10","cold","source")

def temperature(t,eligible=False):
    t=np.asarray(t,float)
    require(t.ndim==1 and np.isfinite(t).all() and (t<=THI).all() and
            ((t>TLO) if eligible else (t>=TLO)).all(),"extreme domain")
    return t

class ExtremeCoefficients:
    def __init__(self,models,endpoint,nodes=1025):
        require(tuple(m.z for m in models)==CHARGES and nodes>=33,"charge/grid")
        self.models=models;self.logt=np.linspace(9,10,nodes)
        self.values=self.direct(10**self.logt,8)
        endpoint=np.asarray(endpoint,float)
        require(endpoint.shape==self.values[0].shape and np.all(endpoint>0),"D3 endpoint")
        self.endpoint_relative=float(np.max(abs(self.values[0]/endpoint-1)))
        require(self.endpoint_relative<2e-12,"D3 coefficient endpoint drift")
        t=10**((self.logt[:-1]+self.logt[1:])/2)
        exact=self.direct(t,16);inter=self.evaluate(t)
        err=np.max(np.abs(inter/exact-1),axis=(0,2))
        self.gates={}
        for i,m in enumerate(models):
            g=m.g[(m.g>=np.log10(RY_EV*m.z**2/(K_EV*THI)))&
                  (m.g<=np.log10(RY_EV*m.z**2/(K_EV*TLO)))]
            require(len(g)>=4,"reference nodes")
            bol=float(np.max(np.abs(m.integral(g,np.full(len(g),-16.),np.full(len(g),2.),16)/
                                    np.interp(g,m.ref[:,0],m.ref[:,1])-1)))
            independent=max(abs(m.band(np.array([t]),b,16)[0]/m.independent_band(t,b)-1)
                            for t in np.geomspace(TLO,THI,5) for b in BANDS)
            self.gates[str(m.z)]=dict(bolometric_relative=bol,midpoint_relative=float(err[i]),independent_quadrature_relative=float(independent))
            require(bol<.015 and err[i]<2e-4 and independent<2e-6,"extreme charge numerical gate")
    def direct(self,t,order):
        t=temperature(t)
        return np.stack([np.column_stack([FF_CONSTANT*np.sqrt(t)*m.z**2*m.band(t,b,order)
                                          for b in BANDS]) for m in self.models],axis=1)
    def evaluate(self,t):
        t=temperature(t);out=np.empty((len(t),len(CHARGES),len(BANDS)))
        for i in range(len(CHARGES)):
            for j in range(len(BANDS)):
                out[:,i,j]=np.exp(np.interp(np.log10(t),self.logt,np.log(self.values[:,i,j])))
        require(np.isfinite(out).all() and (out>0).all(),"positive coefficient")
        return out

def electron_factors(ab):
    ab=np.asarray(ab,float);require(ab.shape==(10,) and np.isfinite(ab).all() and (ab>0).all() and ab[0]==1,"abundance")
    hhe=1+2*ab[1];full=hhe+ab[2:]@np.array(CHARGES)
    return hhe,full

def residual_metal_power(model,t,nh,vol,ab):
    t=temperature(t,eligible=True);nh,vol,ab=map(lambda x:np.asarray(x,float),(nh,vol,ab))
    require(nh.shape==vol.shape==t.shape and np.isfinite(nh).all() and np.isfinite(vol).all() and (nh>0).all() and (vol>0).all(),"residual states")
    _,full=electron_factors(ab)
    p=(full*nh**2*vol)[:,None,None]*ab[None,2:,None]*model.evaluate(t)
    require(np.isfinite(p).all() and (p>=0).all(),"conditional power")
    return p

def classify(t,source):
    t=np.asarray(t,float);s=np.asarray(source,bool)
    require(t.shape==s.shape and np.isfinite(t).all() and (t>0).all(),"temperature")
    return np.where(s,5,np.where(t<1e4,4,np.where(t<=1e8,0,np.where(t<=TLO,1,np.where(t<=THI,2,3))))).astype(np.uint8)

def reason_volumes(d):
    pv=np.asarray(d['phase_volume_cm3'],float);v=np.asarray(d['phase_term_volume_cm3'],float)
    require(pv.ndim==2 and pv.shape[1]==5 and v.shape==(4,len(pv)) and
            np.isfinite(pv).all() and np.isfinite(v).all() and (pv>=0).all() and (v>=0).all(),"D4 phase arrays")
    require(np.array_equal(v[0],pv[:,0]) and np.array_equal(v[1],v[2]) and
            np.allclose(v[1]+v[3],pv[:,2],rtol=2e-8,atol=0),"D4 disjoint partition")
    out=np.stack((v[0],v[1],v[3],pv[:,3],pv[:,1],pv[:,4]),axis=1)
    require(np.allclose(out.sum(1),pv.sum(1),rtol=2e-8,atol=0),"reason closure")
    return out

def conditional(d,metal,ab):
    """Add only the residual metal power and extra electrons on prior residual H/He."""
    reason=reason_volumes(d);v=reason[:,2];p=np.asarray(d['power_erg_s'],float);metal=np.asarray(metal,float)
    require(p.shape==(4,len(v),3) and metal.shape==(len(v),3) and np.isfinite(metal).all() and (metal>=0).all()
            and np.all(metal[v==0]==0) and np.all(p[3,v==0]==0),"conditional support")
    hhe,full=electron_factors(ab)
    correction=p[3]*(full/hhe-1)
    require(np.array_equal(d['conditional_power_erg_s'],p.sum(0)),"D4 conditional power closure")
    total=d['conditional_power_erg_s']+correction+metal
    require(np.isfinite(total).all() and (total>=0).all(),"conditional total")
    return correction,total
