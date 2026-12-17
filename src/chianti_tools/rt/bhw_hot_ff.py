"""Conditional fully ionized H/He electron-ion hot-plasma continuum.
van Hoof et al. 2014, 2015 merged relativistic tables; no hot PIE solve.
Gas electron T is assumed equal to supplied hydro T; no pair, e-e, metal,
line, Compton, nonthermal, or optically thick treatment.
"""
from pathlib import Path
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from .bhw_prepare import require,digest
from .bhw_pie_emission import BANDS,K_EV,RY_EV,FF_CONSTANT

TMIN=1e8
TMAX=1e10   # authors' plasma-model scope; no pair production treatment
EXPECTED={
"gauntff_merged_Z01.dat":"d13d222d6c8e747015cdd936627418d7c1a5c736bb5191019c62ce46295e40a6",
"gauntff_merged_Z02.dat":"c3eaf211736f36907afd39bede52eb875d6ee1303118c42c366312b0237615b2",
"gauntff_freqint_Z01.dat":"0a6ce4bab6e694c919a19b23d913fc42376a401ea198f0ab6b7a0778290dc786",
"gauntff_freqint_Z02.dat":"b97496459423f4fc12ca6c100bdeb9455f2d13f4abdb37da494032464066fd53"}

def rows(path):
    return [s.split("#",1)[0].split() for s in path.read_text().splitlines() if s.split("#",1)[0].strip()]

class MergedGaunt:
    def __init__(self,root,z):
        require(z in (1,2),"only H and He")
        self.z=z;root=Path(root)
        p=root/f"gauntff_merged_Z{z:02d}.dat";q=root/f"gauntff_freqint_Z{z:02d}.dat"
        require(all(digest(f)==EXPECTED[f.name] for f in (p,q)),"unregistered merged Gaunt data")
        a=rows(p);b=rows(q)
        require(a[:2]==[["20140510"],["81","146"]] and float(a[2][0])==-6 and float(a[3][0])==-16
                and float(a[4][0])==.2 and int(a[5][0])==z,"spectral grid header")
        self.g=np.linspace(-6,10,81);self.u=np.linspace(-16,13,146)
        values=np.array(a[6:],float)
        require(values.shape==(146,81) and np.isfinite(values).all() and (values>0).all(),"spectral Gaunt values")
        self.fn=RegularGridInterpolator((self.u,self.g),np.log(values),bounds_error=True)
        require(b[0]==["20141008"] and int(b[1][0])==161 and float(b[2][0])==-6 and float(b[3][0])==.1 and int(b[4][0])==z,"integrated grid header")
        integ=np.array(b[5:],float)
        require(integ.shape==(161,2) and np.allclose(integ[:,0],np.linspace(-6,10,161),rtol=0,atol=1e-10)
                and np.isfinite(integ).all() and (integ[:,1]>0).all(),"integrated Gaunt values")
        self.ref=integ
    def integral(self,g,low,high,order):
        """Integrate exp(-u) g_ff du; split at log-u table nodes."""
        g,low,high=np.broadcast_arrays(np.asarray(g,float),np.asarray(low,float),np.asarray(high,float))
        require(g.ndim==1 and np.isfinite(g).all() and np.all((g>=self.g[0])&(g<=self.g[-1])) and
            np.all((low>=self.u[0])&(high<=self.u[-1])&(high>low)),"Gaunt domain: no extrapolation")
        nodes,weights=np.polynomial.legendre.leggauss(order)
        out=np.zeros(len(g))
        for a,b in zip(self.u[:-1],self.u[1:]):
            l=np.maximum(low,a);r=np.minimum(high,b);ix=np.flatnonzero(r>l)
            if not len(ix):continue
            w=(r[ix]-l[ix])/2;u=(r[ix]+l[ix])[:,None]/2+w[:,None]*nodes
            linear=10**u
            v=np.exp(self.fn(np.stack((u,np.broadcast_to(g[ix,None],u.shape)),axis=-1)))
            out[ix]+=w*np.sum(weights*np.log(10)*linear*np.exp(-linear)*v,axis=1)
        require(np.isfinite(out).all() and (out>0).all(),"positive band integral")
        return out
    def band(self,t,band,order=8):
        t=np.asarray(t,float);g=np.log10(RY_EV*self.z**2/(K_EV*t))
        return self.integral(g,np.log10(band[1]/(K_EV*t)),np.log10(band[2]/(K_EV*t)),order)
    def check_reference(self):
        # At spectral gamma nodes in the hot temperature domain, compare published bolometric table.
        g=self.g[(self.g>=np.log10(RY_EV*self.z**2/(K_EV*TMAX)))&(self.g<=np.log10(RY_EV*self.z**2/(K_EV*TMIN)))]
        require(len(g)>5,"reference nodes")
        v=self.integral(g,np.full(len(g),-16.),np.full(len(g),2.),16)
        ref=np.interp(g,self.ref[:,0],self.ref[:,1])
        return float(np.max(np.abs(v/ref-1)))

class HotContinuum:
    def __init__(self,root,he_per_H):
        self.he=float(he_per_H);require(np.isfinite(self.he) and 0<self.he<1,"He abundance")
        self.models=[MergedGaunt(root,z) for z in (1,2)]
        self.logt=np.linspace(8,10,4097);t=10**self.logt
        self.coeff=np.column_stack([self.direct(t,b,8) for b in BANDS])
        # Independent bolometric reference and finer quadrature off-node checks.
        bol=[m.check_reference() for m in self.models]
        test=10**((self.logt[::32][:-1]+self.logt[1::32][:len(self.logt[::32])-1])/2)
        exact=np.column_stack([self.direct(test,b,16) for b in BANDS])
        interp=self.coefficient(test)
        error=float(np.max(np.abs(interp/exact-1)))
        self.gates=dict(max_bolometric_reference_relative=max(bol),max_offnode_quadrature_interpolation_relative=error)
        require(max(bol)<.015 and error<2e-4,"hot continuum numerical gates")
    def direct(self,t,band,order):
        t=np.asarray(t,float)
        require(np.isfinite(t).all() and (t>=TMIN).all() and (t<=TMAX).all(),"hot T outside qualified candidate domain")
        h,he=[m.band(t,band,order) for m in self.models]
        # H+ and He++ only; electrons from H/He only, metallic ions omitted.
        return FF_CONSTANT*np.sqrt(t)*(1+2*self.he)*(h+4*self.he*he)
    def coefficient(self,t):
        t=np.asarray(t,float)
        require(np.isfinite(t).all() and (t>=TMIN).all() and (t<=TMAX).all(),"no hot T extrapolation")
        return np.column_stack([np.interp(np.log10(t),self.logt,self.coeff[:,j]) for j in range(len(BANDS))])
    def emissivity(self,t,nh):
        nh=np.asarray(nh,float);require(nh.shape==np.shape(t) and np.isfinite(nh).all() and (nh>0).all(),"hot density")
        v=self.coefficient(t)*nh[:,None]**2
        require(np.isfinite(v).all() and (v>0).all(),"hot emissivity")
        return v
