"""Strict tabulated low-density CIE, for previously excluded native hot gas.

Not simultaneous CPI, NEI, thermal balance, or a complete hot plasma spectrum.
Never extrapolate a charge chain or overwrite warm PIE products.
"""
from pathlib import Path
import numpy as np
from .bhw_prepare import require, digest
from .state import IonLayout
from .bhw_hot_ff import BANDS, TMIN, TMAX, FF_CONSTANT

class HotCIE:
    def __init__(self, path, layout, abundance):
        self.path=Path(path); self.sha256=digest(path); self.layout=layout
        self.ab=np.asarray(abundance,float)
        require(self.ab.shape==(len(layout.atomic_numbers),) and np.isfinite(self.ab).all()
                and (self.ab>0).all() and self.ab[0]==1,"CIE abundance")
        raw=self.path.read_text().splitlines()
        nt,nz=map(int,raw[0].split()[:2])
        self.logt=np.array(raw[1].split(),float)
        require(nt>=2 and len(self.logt)==nt and nz>=max(layout.atomic_numbers)
                and np.isfinite(self.logt).all() and (np.diff(self.logt)>0).all(),"CIE table grid")
        rows={}
        for line in raw[2:]:
            s=line.strip()
            if not s: continue
            if s.startswith(("-1","%","#",";")): break
            # CHIANTI uses I3,I3, nE10.3; also accept complete whitespace records.
            try:
                z,stage=map(int,line[:6].split())
                require(len(line[6:].rstrip())>=10*(nt-1)+1,"short fixed charge chain")
                vals=[float(line[6+10*k:16+10*k].replace("D","E")) for k in range(nt)]
                require(not line[6+10*nt:].strip(),"extra charge chain fields")
            except (ValueError,RuntimeError):
                parts=s.split()
                require(len(parts)==nt+2,"incomplete charge chain record")
                z,stage=map(int,parts[:2]); vals=[float(x.replace("D","E")) for x in parts[2:]]
            x=np.asarray(vals,float)
            require(1<=z<=nz and 1<=stage<=z+1 and (z,stage) not in rows
                    and np.isfinite(x).all() and (x>=0).all() and (x<=1).all(),"invalid CIE row")
            rows[z,stage]=x
        self.frac=np.empty((nt,layout.nstages)); self.weights=np.empty(layout.nstages)
        errors=[]
        for j,z in enumerate(layout.atomic_numbers):
            sl=slice(layout.offsets[j],layout.offsets[j+1])
            require(all((z,q+1) in rows for q in range(z+1)),f"missing CIE stage Z={z}")
            f=np.column_stack([rows[z,q+1] for q in range(z+1)])
            total=f.sum(axis=1); err=float(np.max(abs(total-1))); errors.append(err)
            require(err<=2e-3,"charge chain does not sum to unity (rounding tolerance)")
            self.frac[:,sl]=f/total[:,None]
            self.weights[sl]=self.ab[j]*np.arange(z+1)
        self.max_node_rounding=max(errors)
        self.bounds=(float(10**self.logt[0]),float(10**self.logt[-1]))

    def support(self,t):
        t=np.asarray(t,float)
        return np.isfinite(t)&(t>TMIN)&(t<=TMAX)&(t>=self.bounds[0])&(t<=self.bounds[1])

    def evaluate(self,t,nh):
        t,nh=np.asarray(t,float),np.asarray(nh,float)
        require(t.ndim==1 and t.shape==nh.shape and self.support(t).all()
                and np.isfinite(nh).all() and (nh>0).all(),"CIE domain: no extrapolation")
        f=np.column_stack([np.interp(np.log10(t),self.logt,x) for x in self.frac.T])
        require(np.isfinite(f).all() and (f>=0).all(),"CIE fractions")
        for a,b in zip(self.layout.offsets[:-1],self.layout.offsets[1:]):
            require(np.allclose(f[:,a:b].sum(1),1,rtol=0,atol=2e-14),"CIE normalization")
        ne=nh*(f@self.weights)
        require(np.isfinite(ne).all() and (ne>=0).all() and (ne<=nh*sum(z*a for z,a in zip(self.layout.atomic_numbers,self.ab))*(1+2e-14)).all(),"CIE electrons")
        return f,ne

class CIEContinuum:
    """H+ and He++ relativistic e-ion contributions, CIE electron pool.
    He+, metal e-ion, e-e, pair and other emission deliberately absent.
    """
    def __init__(self,hot,cie):
        self.hot=hot; self.cie=cie
        t=10**hot.logt
        self.coeff=np.stack([np.column_stack([FF_CONSTANT*np.sqrt(t)*z**2*m.band(t,b,8)
                           for b in BANDS]) for z,m in enumerate(hot.models,1)])
        full=(self.coeff[0]+hot.he*self.coeff[1])*(1+2*hot.he)
        require(np.allclose(full,hot.coeff,rtol=2e-14,atol=0),"fully ionized K1a continuum parity")

    def evaluate(self,t,nh,f,ne):
        require(self.cie.support(t).all(),"CIE continuum domain")
        lay=self.cie.layout
        ions=np.column_stack([nh*f[:,lay.stage_index(1,1)],
                             nh*self.cie.ab[lay.atomic_numbers.index(2)]*f[:,lay.stage_index(2,2)]])
        c=np.stack([np.column_stack([np.interp(np.log10(t),self.hot.logt,x)
                                     for x in coeff.T]) for coeff in self.coeff],axis=1)
        out=ne[:,None]*np.einsum("bi,bij->bj",ions,c)
        require(np.isfinite(out).all() and (out>=0).all(),"CIE H/He continuum")
        return out
