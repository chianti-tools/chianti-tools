"""Metal-only electron-ion continuum of the frozen native hot CIE phase.

Bare nuclei only: the charge-dependent van Hoof merged tables describe an
unscreened Coulomb field. Partially stripped ions are NOT qualified here.
No H/He, warm PIE, residual K1a, e-e, pair, free-bound or nonthermal term.
"""
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from scipy.integrate import quad
from .bhw_prepare import require,digest
from .bhw_hot_ff import MergedGaunt,rows,EXPECTED,BANDS,K_EV,RY_EV,FF_CONSTANT

CHARGES=(6,7,8,10,12,14,16,26)
TMIN,TMAX=1e8,1e9

def locate(root,name):
    matches=list(Path(root).rglob(name))
    require(len(matches)==1,f"expected one {name}, got {len(matches)}")
    return matches[0]

def anchors(root):
    return {n:digest(locate(root,n)) for n in EXPECTED}

class ChargeGaunt(MergedGaunt):
    """Strict reader for the candidate charge-specific, original tables."""
    def __init__(self,root,z):
        require(z in CHARGES,"unsupported metal nuclear charge")
        self.z=z
        p,q=[locate(root,f"gauntff_{kind}_Z{z:02d}.dat") for kind in ("merged","freqint")]
        self.paths=(p,q);self.hashes={v.name:digest(v) for v in self.paths}
        a,b=rows(p),rows(q)
        require(a[:2]==[["20140510"],["81","146"]] and
                [float(v[0]) for v in a[2:5]]==[-6,-16,.2] and int(a[5][0])==z,"spectral grid header")
        self.g=np.linspace(-6,10,81);self.u=np.linspace(-16,13,146)
        v=np.array(a[6:],float)
        require(v.shape==(146,81) and np.isfinite(v).all() and (v>0).all(),"spectral values")
        self.fn=RegularGridInterpolator((self.u,self.g),np.log(v),bounds_error=True)
        require(b[0]==["20141008"] and int(b[1][0])==161 and
                float(b[2][0])==-6 and float(b[3][0])==.1 and int(b[4][0])==z,"integrated grid header")
        self.ref=np.array(b[5:],float)
        require(self.ref.shape==(161,2) and np.allclose(self.ref[:,0],np.linspace(-6,10,161),rtol=0,atol=1e-10)
                and np.isfinite(self.ref).all() and (self.ref[:,1]>0).all(),"integrated values")
    def bolometric_error(self):
        # Published integrated table, compared only at common spectral gamma nodes.
        g=self.g[(self.g>=np.log10(RY_EV*self.z**2/(K_EV*TMAX)))&
                 (self.g<=np.log10(RY_EV*self.z**2/(K_EV*TMIN)))]
        require(len(g)>=4,"bolometric reference nodes")
        return float(np.max(np.abs(self.integral(g,np.full(len(g),-16.),np.full(len(g),2.),16)/
                                   np.interp(g,self.ref[:,0],self.ref[:,1])-1)))
    def independent_band(self,t,b):
        gamma=np.log10(RY_EV*self.z**2/(K_EV*t))
        lo,hi=np.log10(np.array(b[1:])/(K_EV*t))
        def fun(u):
            x=10**u
            return np.log(10)*x*np.exp(-x+float(self.fn([[u,gamma]])[0]))
        return quad(fun,lo,hi,points=self.u[(self.u>lo)&(self.u<hi)],epsabs=1e-14,epsrel=1e-10)[0]

def temperature(t,eligible=False):
    t=np.asarray(t,float)
    require(t.ndim==1 and np.isfinite(t).all() and (t<=TMAX).all() and
            ((t>TMIN) if eligible else (t>=TMIN)).all(),"outside native CIE temperature domain")
    return t

class MetalCoefficients:
    def __init__(self,models,nodes=1025):
        require(tuple(m.z for m in models)==CHARGES and nodes>=33,"metal charge models/grid")
        self.models=models
        self.logt=np.linspace(8,9,nodes)
        self.values=self.direct(10**self.logt,8)
        mid=10**((self.logt[:-1]+self.logt[1:])/2)
        exact=self.direct(mid,16)
        err=np.max(np.abs(self.coefficient(mid)/exact-1),axis=(0,2))
        self.gates={}
        for i,m in enumerate(models):
            bol=m.bolometric_error()
            independent=max(abs(m.band(np.array([t]),b,16)[0]/m.independent_band(t,b)-1)
                            for t in np.geomspace(TMIN,TMAX,5) for b in BANDS)
            self.gates[str(m.z)]=dict(bolometric_relative=bol,midpoint_relative=float(err[i]),independent_quadrature_relative=independent)
            require(bol<.015 and err[i]<2e-4 and independent<2e-6,f"charge {m.z} numerical gates")
    def direct(self,t,order):
        t=temperature(t)
        return np.stack([np.column_stack([FF_CONSTANT*np.sqrt(t)*m.z**2*m.band(t,b,order)
                                          for b in BANDS]) for m in self.models],axis=1)
    def coefficient(self,t):
        t=temperature(t)
        out=np.empty((len(t),len(CHARGES),len(BANDS)))
        for i in range(len(CHARGES)):
            for j in range(len(BANDS)):
                out[:,i,j]=np.exp(np.interp(np.log10(t),self.logt,np.log(self.values[:,i,j])))
        require(np.isfinite(out).all() and (out>0).all(),"invalid metal coefficient")
        return out

def metal_components(coeff,t,nh,ne,f,vol,layout,ab):
    """Return per-cell per-metal known power [erg/s] and bare/omitted q² EM [cm^-3].

    Electron density is supplied by the frozen all-charge CIE checkpoint.
    The closure calculation is validation only. Only native hot rows may enter.
    """
    t=temperature(t,eligible=True)
    nh,ne,f,vol,ab=map(lambda v:np.asarray(v,float),(nh,ne,f,vol,ab))
    require(tuple(layout.atomic_numbers)==(1,2)+CHARGES,"unexpected frozen layout")
    n=len(t)
    require(nh.shape==ne.shape==vol.shape==(n,) and f.shape==(n,layout.nstages)
            and ab.shape==(len(CHARGES)+2,),"state shape")
    require(all(np.isfinite(v).all() for v in (nh,ne,f,vol,ab)) and
            (nh>0).all() and (ne>=0).all() and (vol>0).all() and
            (ab>0).all() and ab[0]==1 and (f>=0).all() and (f<=1+2e-12).all(),"invalid state")
    a=np.repeat(ab,[z+1 for z in layout.atomic_numbers])
    q=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers])
    for l,r in zip(layout.offsets[:-1],layout.offsets[1:]):
        require(np.allclose(f[:,l:r].sum(1),1,rtol=0,atol=2e-12),"charge normalization")
    require(np.allclose(ne,nh*(f@(a*q)),rtol=2e-10,atol=0),"electron closure")
    em=(ne*nh*vol)[:,None]*ab[None,2:]
    bare=np.column_stack([f[:,layout.stage_index(z,z)] for z in CHARGES])*em
    partial=np.column_stack([f[:,layout.offsets[i]+1:layout.offsets[i+1]-1]@(np.arange(1,z)**2)
                             for i,z in enumerate(layout.atomic_numbers) if z>2])*em
    power=bare[:,:,None]*coeff.coefficient(t)
    weighted=bare*np.array(CHARGES)**2
    require(all(np.isfinite(v).all() and (v>=0).all() for v in (power,weighted,partial)),"invalid metal outputs")
    return power,weighted,partial
