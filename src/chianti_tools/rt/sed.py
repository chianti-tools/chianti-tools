"""Source spectra in eV and erg s^-1 eV^-1; no radiation transport.

Integrals are exact for the declared piecewise interpolant, not for an
unknown underlying spectrum. Outside tabulated support the spectrum is zero.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import hashlib
import numpy as np
from .state import _array

EV_ERG = 1.602176634e-12
H_ERG_S = 6.62607015e-27
C_CM_S = 2.99792458e10
HC_EV_A = H_ERG_S*C_CM_S*1e8/EV_ERG
RYD_EV = 13.605693122994


def _power_integral(p, log_ratio):
    """Integral of exp(p*x) dx from 0 to log_ratio."""
    p, log_ratio = np.broadcast_arrays(p, log_ratio)
    out = np.array(log_ratio, copy=True)
    np.divide(np.expm1(p*log_ratio), p, out=out, where=p!=0)
    return out


@dataclass(frozen=True)
class SED:
    """Finite, nonnegative absolute luminosity spectrum.

    loglog uses power laws between positive samples; intervals touching zero
    use linear interpolation. linear uses linear interpolation in energy.
    The source is zero outside its tabulated support (no extrapolation).
    """
    energy_eV: np.ndarray
    luminosity_erg_s_eV: np.ndarray
    interpolation: str = 'loglog'
    provenance: str = ''

    def __post_init__(self):
        e = _array(self.energy_eV, 1, 'energy_eV')
        l = _array(self.luminosity_erg_s_eV, 1, 'luminosity_erg_s_eV')
        if e.size < 2 or e.shape != l.shape or e[0]<=0 or np.any(np.diff(e)<=0) or np.any(l<0):
            raise ValueError('require increasing positive energies and matching nonnegative luminosities')
        if self.interpolation not in ('linear','loglog'):
            raise ValueError('interpolation must be linear or loglog')
        object.__setattr__(self,'energy_eV',e)
        object.__setattr__(self,'luminosity_erg_s_eV',l)

    @classmethod
    def from_table(cls, path, *, format='energy_LE', interpolation='loglog'):
        """Read a two-column ASCII spectrum; units Hz, Angstrom or eV, CGS luminosity."""
        a = np.loadtxt(path, ndmin=2)
        if a.shape[1]!=2 or not np.all(np.isfinite(a)):
            raise ValueError('expected two finite columns')
        x,y = a.T
        if format=='log_nu_log_nuLnu':
            e=10.**x*H_ERG_S/EV_ERG; l=10.**y/e
        elif format=='nu_Lnu':
            e=x*H_ERG_S/EV_ERG; l=y*EV_ERG/H_ERG_S
        elif format=='lambda_Llambda':
            e=HC_EV_A/x; l=y*x/e
        elif format=='energy_LE':
            e=x; l=y
        elif format=='energy_photon':
            e=x; l=y*x*EV_ERG
        else:
            raise ValueError('unknown SED format')
        idx=np.argsort(e)
        return cls(e[idx],l[idx],interpolation, f'{format}; sha256={hashlib.sha256(Path(path).read_bytes()).hexdigest()}')

    @classmethod
    def from_shape(cls, path, *, format='nu_nuFnu', ionizing_luminosity_erg_s,
                   emin_eV=RYD_EV, emax_eV=1000*RYD_EV,
                   count_header=True, interpolation='loglog'):
        """Read a relative spectral shape and normalize its energy luminosity.

        ``nu_nuFnu``: Hz and frequency times flux density; ``nu_Fnu``:
        Hz and differential flux density; ``energy_FE``: eV and differential
        energy flux; ``energy_photon``: eV and differential photon flux.
        Flux amplitude is arbitrary. No distance or redshift is assumed.
        By default require a leading integer row count and normalize over
        1--1000 Ryd. The entire curve is scaled, not just the ionizing band.
        """
        raw = Path(path).read_bytes()
        from io import StringIO
        lines = [line.split('#', 1)[0].strip() for line in raw.decode().splitlines()]
        lines = [line for line in lines if line]
        count = int(lines.pop(0)) if count_header else None
        a = np.loadtxt(StringIO('\n'.join(lines)), ndmin=2)
        if (a.shape[1] != 2 or len(a) < 2 or not np.all(np.isfinite(a))
                or (count is not None and count != len(a))):
            raise ValueError('invalid spectral shape or sample count')
        x, y = a.T
        if np.any(x <= 0) or np.any(y < 0):
            raise ValueError('positive coordinates and nonnegative shape required')
        if format == 'nu_nuFnu':
            e = x*H_ERG_S/EV_ERG; l = y/e
        elif format == 'nu_Fnu':
            e = x*H_ERG_S/EV_ERG; l = y*EV_ERG/H_ERG_S
        elif format == 'energy_FE':
            e = x; l = y
        elif format == 'energy_photon':
            e = x; l = y*x*EV_ERG
        else:
            raise ValueError('unknown spectral shape format')
        idx = np.argsort(e)
        shape = cls(e[idx], l[idx], interpolation,
                    f'relative {format}; sha256={hashlib.sha256(raw).hexdigest()}')
        return shape.with_ionizing_luminosity(ionizing_luminosity_erg_s,
                                             emin_eV=emin_eV, emax_eV=emax_eV)

    def with_ionizing_luminosity(self, luminosity_erg_s, *,
                                emin_eV=RYD_EV, emax_eV=1000*RYD_EV):
        """Return a shape-preserving normalization (default 1--1000 Ryd).

        Only represented spectral support contributes; no extrapolation.
        """
        return self.normalized('ionizing_luminosity', luminosity_erg_s,
                               emin_eV=emin_eV, emax_eV=emax_eV)

    @classmethod
    def from_starburst99(cls,path,*,age_myr=None,component='stellar',interpolation='loglog'):
        """Select a Starburst99 age; multi-age files require explicit age."""
        hist=SEDHistory.from_starburst99(path,component=component,interpolation=interpolation)
        if age_myr is None:
            if len(hist.ages_myr)!=1: raise ValueError('specify age_myr for multi-age spectra')
            age_myr=hist.ages_myr[0]
        return hist.at_age(age_myr)

    @classmethod
    def powerlaw(cls,emin_eV,emax_eV,index,*,luminosity_erg_s=1.):
        """Finite-band L_E proportional to E**index, normalized to band luminosity."""
        e=np.array([emin_eV,emax_eV],float)
        return cls(e,(e/e[0])**index).normalized('bolometric',luminosity_erg_s)

    @classmethod
    def broken_powerlaw(cls,edges_eV,indices,*,luminosity_erg_s=1.):
        """Continuous piecewise power law, one L_E index per interval."""
        e=np.asarray(edges_eV,float); p=np.asarray(indices,float)
        if e.ndim!=1 or p.shape!=(len(e)-1,) or len(e)<2 or np.any(e<=0) or np.any(np.diff(e)<=0): raise ValueError('invalid broken powerlaw grid')
        l=np.exp(np.r_[0,np.cumsum(p*np.diff(np.log(e)))])
        return cls(e,l).normalized('bolometric',luminosity_erg_s)

    @classmethod
    def blackbody(cls,temperature_K,*,emin_eV=1e-3,emax_eV=1e4,n=4096,luminosity_erg_s=1.):
        """Sample a Planck shape; normalize over the supplied finite band."""
        if not np.isfinite(temperature_K) or temperature_K<=0: raise ValueError('positive temperature required')
        e=np.geomspace(emin_eV,emax_eV,n); x=e/(8.617333262145e-5*temperature_K)
        with np.errstate(over='ignore',under='ignore'):
            l=e**3*np.exp(-x)/(-np.expm1(-x))
        return cls(e,l).normalized('bolometric',luminosity_erg_s)

    def evaluate(self,energy_eV):
        """Evaluate the declared interpolant, zero outside support."""
        x=np.asarray(energy_eV,float)
        if not np.all(np.isfinite(x)) or np.any(x<=0): raise ValueError('positive finite energy required')
        e=self.energy_eV; l=self.luminosity_erg_s_eV
        i=np.clip(np.searchsorted(e,x,side='right')-1,0,len(e)-2)
        a,b=e[i],e[i+1]; u,v=l[i],l[i+1]
        t=np.clip((x-a)/(b-a),0,1); out=(1-t)*u+t*v
        if self.interpolation=='loglog':
            ok=(u>0)&(v>0)
            lu=np.log(np.where(ok,u,1)); lv=np.log(np.where(ok,v,1))
            w=np.clip(np.log(x/a)/np.log(b/a),0,1)
            out=np.where(ok,np.exp(lu+(lv-lu)*w),out)
        return np.where((x>=e[0])&(x<=e[-1]),out,0.)

    def _integral(self,lo=None,hi=None,photon=False):
        e=self.energy_eV
        lo=e[0] if lo is None else float(lo); hi=e[-1] if hi is None else float(hi)
        if not np.isfinite(lo) or not np.isfinite(hi) or lo<0 or hi<=lo: raise ValueError('invalid integration band')
        lo=max(lo,e[0]); hi=min(hi,e[-1])
        if hi<=lo: return 0.
        x=np.r_[lo,e[(e>lo)&(e<hi)],hi]; a,b=x[:-1],x[1:]
        u,v=self.evaluate(a),self.evaluate(b); d=b-a; r=np.log1p(d/a)
        if photon:
            # Linear interpolation: integral (u+s*(E-a))/E dE.
            # Stable evaluation of d-a*log(1+d/a) for narrow intervals.
            z=d/a; small=z<1e-4
            rem=np.where(small,a*z*z*(.5-z/3+z*z/4),d-a*r)
            val=u*r+(v-u)*rem/d
        else: val=(u+v)*d/2
        if self.interpolation=='loglog':
            idx=np.clip(np.searchsorted(e,a,side="right")-1,0,len(e)-2)
            base=self.luminosity_erg_s_eV
            ok=(base[idx]>0)&(base[idx+1]>0)&(u>0)&(v>0); p=(np.log(np.where(ok,v,1))-np.log(np.where(ok,u,1)))/r
            val=np.where(ok,u*(1 if photon else a)*_power_integral(p+(0 if photon else 1),r),val)
        total=float(np.sum(val))/(EV_ERG if photon else 1)
        if not np.isfinite(total) or total<0: raise ValueError('nonfinite integral')
        return total

    def bolometric_luminosity(self):
        """Integrated luminosity over tabulated support, erg/s."""
        return self._integral()

    def ionizing_luminosity(self,emin_eV=13.6,emax_eV=None):
        """Band energy luminosity, erg/s."""
        if emax_eV is None and emin_eV>=self.energy_eV[-1]: return 0.
        return self._integral(emin_eV,emax_eV)

    def photon_rate(self,emin_eV=None,emax_eV=None):
        """Band photon luminosity, photons/s."""
        if emax_eV is None and emin_eV is not None and emin_eV>=self.energy_eV[-1]: return 0.
        return self._integral(emin_eV,emax_eV,True)

    def normalized(self,mode,value,*,emin_eV=13.6,emax_eV=None):
        """Return a new SED with explicit normalization, never modify original."""
        value=float(value)
        if not np.isfinite(value) or value<0: raise ValueError('nonnegative finite normalization required')
        if mode=='scale': denom=1.
        elif mode=='bolometric': denom=self.bolometric_luminosity()
        elif mode=='ionizing_luminosity': denom=self.ionizing_luminosity(emin_eV,emax_eV)
        elif mode=='photon_rate': denom=self.photon_rate(emin_eV,emax_eV)
        else: raise ValueError('unknown normalization mode')
        if denom<=0: raise ValueError('cannot normalize zero luminosity band')
        return SED(self.energy_eV,self.luminosity_erg_s_eV*(value/denom),self.interpolation,self.provenance+f'; {mode}={value}; band={emin_eV},{emax_eV}')


@dataclass(frozen=True)
class SEDHistory:
    """Spectra on a common energy grid, with explicit age in Myr."""
    ages_myr: np.ndarray
    spectra: tuple[SED,...]

    def __post_init__(self):
        a=_array(self.ages_myr,1,'ages_myr'); s=tuple(self.spectra)
        if len(s)!=len(a) or a[0]<0 or np.any(np.diff(a)<=0) or any(not isinstance(v,SED) for v in s): raise ValueError('invalid age history')
        if any(not np.array_equal(v.energy_eV,s[0].energy_eV) or v.interpolation!=s[0].interpolation for v in s): raise ValueError('history requires common energy grid and interpolation')
        object.__setattr__(self,'ages_myr',a); object.__setattr__(self,'spectra',s)

    @classmethod
    def from_starburst99(cls,path,*,component='stellar',interpolation='loglog'):
        """Read five-column Starburst99 spectrum1, including repeated age blocks."""
        col={'total':2,'stellar':3,'nebular':4}[component] if component in ('total','stellar','nebular') else None
        if col is None: raise ValueError('invalid Starburst99 component')
        rows=[]; started=False
        for line in Path(path).read_text().splitlines():
            words=line.split()
            if not words: continue
            try: float(words[0])
            except ValueError:
                if started: raise ValueError('unexpected nonnumeric line in spectrum')
                continue
            started=True
            if len(words)!=5: raise ValueError('expected five Starburst99 columns')
            rows.append([float(v) for v in words])
        a=np.array(rows,float)
        if a.ndim!=2 or not np.all(np.isfinite(a)) or np.any(a[:,1]<=0): raise ValueError('invalid Starburst99 data')
        ages=np.unique(a[:,0]); spectra=[]; sha=hashlib.sha256(Path(path).read_bytes()).hexdigest()
        for age in ages:
            b=a[a[:,0]==age]; e=HC_EV_A/b[:,1]; idx=np.argsort(e)
            spectra.append(SED(e[idx],(10.**b[:,col]*b[:,1]/e)[idx],interpolation,f'Starburst99 {component}; age_yr={age}; sha256={sha}'))
        return cls(ages/1e6,tuple(spectra))

    def at_age(self,age_myr,*,interpolation='linear'):
        """Interpolate luminosity samples in age; never extrapolate."""
        t=float(age_myr); a=self.ages_myr
        if interpolation not in ('linear','log'): raise ValueError('invalid age interpolation')
        if not np.isfinite(t) or t<a[0] or t>a[-1]: raise ValueError('age outside tabulated range')
        i=int(np.searchsorted(a,t))
        if a[i]==t: return self.spectra[i]
        u,v=self.spectra[i-1:i+1]; w=(t-a[i-1])/(a[i]-a[i-1]); x,y=u.luminosity_erg_s_eV,v.luminosity_erg_s_eV
        l=(1-w)*x+w*y
        if interpolation=='log':
            ok=(x>0)&(y>0); l=np.where(ok,np.exp((1-w)*np.log(np.where(ok,x,1))+w*np.log(np.where(ok,y,1))),l)
        return SED(u.energy_eV,l,u.interpolation,f'age={t} Myr; {interpolation}; {u.provenance}; {v.provenance}')
