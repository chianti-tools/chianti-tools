"""CHIANTI 11.0.2 bolometric continuum thermal factors (M12.5g).

Mao et al. 2017 A&A 599 A10: final bound sequence N=Z-q+1.
Sutherland 1998 MNRAS 300 321: log10(q**2 Ry/kT), not natural log.
No spectral continuum or relativistic extension is implied.
"""
from pathlib import Path
from types import MappingProxyType
from dataclasses import dataclass, replace
import hashlib
import numpy as np
from scipy.interpolate import CubicSpline
from .thermal_losses import _temperature, _K, _EV
from .electron_rates import _SYMBOLS

RY_EV = 13.605693122994

def _digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

class ChiantiContinuumLosses:
    """Strict central Mao and Sutherland reader, with explicit validity masks.

    Central table precision is retained; per-ion fblf is a separate audit.
    Neutral free-free has no electron-ion Coulomb contribution in this model.
    """
    def __init__(self, root):
        self.root = Path(root)
        if (self.root/'VERSION').read_text().strip() != '11.0.2':
            raise ValueError('require CHIANTI 11.0.2')
        d = self.root/'continuum'; p=d/'gffint.dat'; m=d/'rrloss_mao_2017_pars.dat'
        lines=p.read_text().splitlines()
        a=np.array([[float(x) for x in s.split()] for s in lines[4:45]])
        if a.shape!=(41,5) or not np.isfinite(a).all() or not np.allclose(a[:,0],np.linspace(-4,4,41),atol=1e-12,rtol=0) or np.any(a[:,1]<=0) or any(s.strip().strip('-') for s in lines[45:]):
            raise ValueError('invalid Sutherland integrated table')
        self.nodes=a[:,0].copy(); self.factors=a[:,1].copy(); self._spline=CubicSpline(self.nodes,self.factors,extrapolate=False)
        rows=np.loadtxt(m,ndmin=2); records={}
        if rows.shape!=(255,10) or not np.isfinite(rows).all():raise ValueError('invalid Mao central table')
        for row in rows:
            seq,z=map(int,row[:2]);q=z-seq+1
            if tuple(row[:2])!=(seq,z) or not 1<=seq<=min(10,z) or not 1<=z<=30 or (z,q) in records or row[2]<=0 or row[5]<0 or row[7]<0 or row[-1]<0:raise ValueError('invalid Mao record')
            records[z,q]=tuple(row[2:])
        self.mao_records=MappingProxyType(records)
        self.source_sha256=MappingProxyType({str(x.relative_to(self.root)):_digest(x) for x in (self.root/'VERSION',p,m,d/'rrloss_mao_2017_ref.txt')})
        self.nodes.setflags(write=False);self.factors.setflags(write=False)
        # The supplied nonrelativistic file contains 11 coefficients, not 16.
        def polynomial_file(name,shape):
            path=d/name; lines=path.read_text().splitlines(); end=next(i for i,line in enumerate(lines) if line.strip()=='-1')
            arr=np.array([[float(v) for v in line.split()] for line in lines[:end]])
            if arr.size!=np.prod(shape) or not np.isfinite(arr).all():raise ValueError('invalid Itoh coefficients')
            arr=arr.reshape(shape);arr.setflags(write=False);return arr
        nr='itoh_integrated_gaunt_nonrel.txt';rel='itoh_integrated_gaunt.txt'
        self.itoh_nonrel=polynomial_file(nr,(11,));self.itoh_rel=polynomial_file(rel,(11,11))
        self.source_sha256=MappingProxyType(dict(self.source_sha256)|{str((d/n).relative_to(self.root)):_digest(d/n) for n in (nr,rel)})

    def mao_factor(self,z,q,temperature_K,*,temperature_scope="warm"):
        """Dimensionless thermal energy per capture / kT, strict ADAS grid.

        Fit grid: Z**2 * (10..1e7) K (Mao et al. 2017).
        """
        t=_temperature(temperature_K,temperature_scope)
        if np.any((t<10*z*z)|(t>1e7*z*z)):raise ValueError('outside Mao fit grid')
        a0,b0,c0,a1,b1,a2,b2,_=self.mao_records[z,q]
        x=np.log(_K*t/_EV)
        # evaluate log of positive terms without large intermediate products
        l1=np.logaddexp(0,np.log(a1)-b1*x) if a1 else np.zeros_like(x)
        l2=np.logaddexp(0,np.log(a2)-b2*x) if a2 else np.zeros_like(x)
        f=np.exp(np.log(a0)-b0*x-c0*x*x+l2-l1)
        if not np.isfinite(f).all() or np.any(f<=0):raise ValueError('invalid Mao loss factor')
        return f

    def fblf_parameters(self,z,q):
        """Audit per-ion file in the supplied ChiantiPy 7f10.3 convention.

        Return central-order parameters, not an automatic replacement.
        """
        name=f'{_SYMBOLS[z]}_{q+1}';p=self.root/_SYMBOLS[z]/name/(name+'.fblf')
        line=p.read_text().splitlines()[1]
        a0,a1,a2,b0,b1,b2,c0=[float(line[i:i+10]) for i in range(0,70,10)]
        a=np.array([a0,b0,c0,a1,b1,a2,b2]);
        if not np.isfinite(a).all():raise ValueError('nonfinite fblf')
        return a,_digest(p)

    def gaunt_factor(self,layout,temperature_K,*,outside='raise',method='sutherland',temperature_scope='warm'):
        """Sutherland log10 Coulomb coordinate. Explicit clip or strict bounds."""
        if outside not in ('raise','clip'):raise ValueError('invalid Gaunt boundary policy')
        if method not in ('sutherland','itoh_nonrel','itoh_rel'):raise ValueError('invalid Gaunt method')
        t=_temperature(temperature_K,temperature_scope);q=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers]);g=np.ones((len(t),len(q)));mask=np.zeros_like(g,dtype=bool)
        charge=q[q>0][None,:];x=np.log10(RY_EV*_EV*charge**2/(_K*t[:,None]))
        if method=='sutherland':
            bad=(x<-4)|(x>4);value=self._spline(np.clip(x,-4,4))
        elif method=='itoh_nonrel':
            bad=(x<-3)|(x>2);value=np.polynomial.polynomial.polyval((np.clip(x,-3,2)+.5)/2.5,self.itoh_nonrel)
        else:
            # Diagnostic only: relativistic Gaunt factors do not qualify the
            # underlying nonrelativistic ionization/recombination model.
            logt=np.broadcast_to(np.log10(t[:,None]),x.shape);qq=np.broadcast_to(charge,x.shape)
            bad=(logt<6)|(logt>8.5)|(qq<1)|(qq>28)
            value=np.polynomial.polynomial.polyval2d((np.clip(qq,1,28)-14.5)/13.5,(np.clip(logt,6,8.5)-7.25)/1.25,self.itoh_rel)
        mask[:,q>0]=bad
        if outside=='raise' and bad.any():raise ValueError('outside integrated Gaunt fit range')
        g[:,q>0]=value
        if not np.isfinite(g).all() or np.any(g<=0):raise ValueError('invalid interpolated Gaunt factor')
        return g,mask

    def apply_mao(self,coefficients,*,unavailable='derivative',temperature_scope='warm'):
        """Return a replacement RR ledger and node-wise Mao selection mask.

        Uncovered or out-of-grid nodes retain the derivative prescription only
        under explicit unavailable='derivative'; otherwise reject. TR-omitted
        stages remain omitted, even if a Mao factor is available.
        """
        if unavailable not in ('derivative','raise'):raise ValueError('invalid Mao coverage policy')
        c=coefficients;t=_temperature(c.temperature_K,temperature_scope);loss=c.rr_loss.copy();used=np.zeros_like(loss,dtype=bool)
        for z in c.layout.atomic_numbers:
            for q in range(1,z+1):
                j=c.layout.stage_index(z,q)
                if c.missing_moment[j,0]:continue
                ok=(t>=10*z*z)&(t<=1e7*z*z)&((z,q) in self.mao_records)
                if unavailable=='raise' and not ok.all():raise ValueError(f'Mao unavailable for {(z,q)}')
                if ok.any():
                    loss[ok,j]=_K*t[ok]*c.rr_rate[ok,j]*self.mao_factor(z,q,t[ok],temperature_scope=temperature_scope);used[ok,j]=True
        loss.setflags(write=False);used.setflags(write=False)
        return replace(c,rr_loss=loss,source_sha256=MappingProxyType(dict(c.source_sha256)|dict(self.source_sha256))),used
