"""Local Compton energy exchange; no scattering transport or thermal roots.

Radiation weights are integrals of 4*pi*J_E dE, not net vector flux.
The XSTAR coheat convention is photon gain, normalized by sigma_T and
incident photon energy; gas gain is its negative. See XSTAR manual thermal
balance and the supplied superwind reference. No redistribution of photons.
"""
from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import hashlib
import numpy as np
from .state import RadiationField, _array
from .sed import SED, EV_ERG
from .sources import PC_CM
from .cooling import _readonly
from .thermal import KB_ERG_K, ThermalDiagnostics, fixed_temperature_diagnostics

SIGMA_T = 6.6524587321e-25
REST_EV = 510998.95
REST_ERG = REST_EV * EV_ERG
__all__ = ['ComptonRadiation','XstarComptonKernel','ComptonRates','compton_rates',
           'ComptonThermalDiagnostics','compton_thermal_diagnostics']

@dataclass(frozen=True)
class ComptonRadiation:
    """Positive photon energies and cell-major integrated angular energy weights.

    Each weight has units erg cm^-2 s^-1. Energies can be quadrature nodes or
    discrete monochromatic components. From-group conversion is approximate.
    """
    energy_eV: np.ndarray
    energy_intensity_erg_cm2_s: np.ndarray
    method: str = 'discrete'
    represented_band_eV: tuple | None = None
    excluded_sed_fraction: float | None = None
    quadrature_order: int | None = None
    source_provenance: str = ''

    def __post_init__(self):
        e = _array(self.energy_eV, 2, 'energy_eV')
        w = _array(self.energy_intensity_erg_cm2_s, 2, 'energy_intensity')
        if e.shape != w.shape or np.any(e <= 0) or np.any(w < 0):
            raise ValueError('matching positive energies and nonnegative weights required')
        object.__setattr__(self,'energy_eV',e)
        object.__setattr__(self,'energy_intensity_erg_cm2_s',w)

    @classmethod
    def from_field(cls, field: RadiationField):
        """Explicit mean-photon-energy approximation; requires energy moments.

        The energy-weighted photon energy needed by Thomson is not fixed by
        photon and energy moments alone. This is not exact for broad groups.
        """
        if not isinstance(field,RadiationField) or field.energy_intensity_erg_cm2_s is None:
            raise ValueError('require RadiationField with energy moments')
        p=field.photon_intensity_cm2_s; w=field.energy_intensity_erg_cm2_s
        mid=np.sqrt(field.energy_edges_eV[:-1]*field.energy_edges_eV[1:])
        e=np.divide(w,p*EV_ERG,out=np.broadcast_to(mid,p.shape).copy(),where=p>0)
        return cls(e,w,'group_mean_photon_energy_approximation',
                   tuple(field.energy_edges_eV[[0,-1]]))

    @classmethod
    def from_sed(cls, sed: SED, distance_pc, *, band_eV=None, split_energies_eV=(), order=16):
        """Optically thin radial source, Gauss-Legendre in log photon energy.

        Default integrates entire represented SED (not ionizing band only).
        Optional band is an explicit truncation. Extra knots may include the
        XSTAR energy grid. No extrapolation of the input SED.
        """
        if not isinstance(sed,SED): raise TypeError('expected SED')
        r=_array(distance_pc,1,'distance_pc')
        if np.any(r<=0) or isinstance(order,bool) or not isinstance(order,(int,np.integer)) or not 2<=order<=128:
            raise ValueError('positive distance and integer quadrature order 2..128 required')
        lo,hi=sed.energy_eV[[0,-1]]
        if band_eV is not None:
            a,b=map(float,band_eV)
            if not np.isfinite([a,b]).all() or not 0<a<b: raise ValueError('invalid band')
            lo,hi=max(lo,a),min(hi,b)
        if not lo<hi: raise ValueError('band does not overlap SED')
        split=np.asarray(split_energies_eV,float)
        if split.ndim!=1 or np.any(~np.isfinite(split)) or np.any(split<=0):raise ValueError('invalid split energies')
        knots=np.unique(np.r_[lo,hi,sed.energy_eV[(sed.energy_eV>lo)&(sed.energy_eV<hi)],split[(split>lo)&(split<hi)]])
        x,w=np.polynomial.legendre.leggauss(order)
        a,b=np.log(knots[:-1]),np.log(knots[1:]); half=(b-a)/2
        e=np.exp((a+b)[:,None]/2+half[:,None]*x).ravel()
        lum=sed.evaluate(e)*e*(half[:,None]*w).ravel()
        flux=lum[None,:]/(4*np.pi*(r[:,None]*PC_CM)**2)
        full=sed.bolometric_luminosity(); band=sed.ionizing_luminosity(lo,hi)
        excluded=max(0.,min(1.,1.-band/full)) if full>0 else None
        return cls(np.broadcast_to(e,flux.shape),flux,'sed_log_gauss_legendre',
                   (float(lo),float(hi)),excluded,int(order),sed.provenance)

class XstarComptonKernel:
    """Original coheat.dat; bilinear signed values on logarithmic axes."""
    def __init__(self,path):
        raw=Path(path).read_bytes()
        from io import BytesIO
        a=np.loadtxt(BytesIO(raw),ndmin=2)
        if a.shape!=(10201,6) or not np.isfinite(a).all():raise ValueError('invalid coheat table dimensions')
        if not np.array_equal(a[:,:2],np.array([(i,j) for i in range(1,102) for j in range(1,102)])):
            raise ValueError('invalid coheat index order')
        m=a.reshape(101,101,6); t=m[:,0,2]; e=m[0,:,4]
        if (np.any(t<=0) or np.any(e<=0) or np.any(np.diff(t)<=0) or np.any(np.diff(e)<=0)
            or not np.array_equal(m[:,:,2],np.broadcast_to(t[:,None],(101,101)))
            or not np.array_equal(m[:,:,4],np.broadcast_to(e,(101,101)))
            or not np.allclose(m[:,:,2]*m[:,:,3],1,rtol=2e-3,atol=0)):
            raise ValueError('invalid coheat axes or inverse temperature')
        self.theta=_readonly(t); self.epsilon=_readonly(e); self.kernel=_readonly(m[:,:,5]); self.sha256=hashlib.sha256(raw).hexdigest()

    @property
    def energy_eV(self): return _readonly(self.epsilon*REST_EV)

    def evaluate(self,theta,epsilon,*,outside='raise'):
        """Return photon-gain kernel. Explicit clip reproduces legacy bounds."""
        t,e=np.broadcast_arrays(np.asarray(theta,float),np.asarray(epsilon,float))
        if not np.isfinite(t).all() or not np.isfinite(e).all() or np.any(t<=0) or np.any(e<=0):raise ValueError('invalid dimensionless coordinates')
        if outside not in ('raise','clip'):raise ValueError('unknown XSTAR boundary policy')
        bad=(t<self.theta[0])|(t>self.theta[-1])|(e<self.epsilon[0])|(e>self.epsilon[-1])
        if outside=='raise' and np.any(bad):raise ValueError('XSTAR coordinates outside table')
        def index(v,axis):
            x=np.log(np.clip(v,axis[0],axis[-1])); g=np.log(axis)
            i=np.clip(np.searchsorted(g,x,side='right')-1,0,len(g)-2)
            return i,(x-g[i])/(g[i+1]-g[i])
        i,f=index(t,self.theta); j,g=index(e,self.epsilon); k=self.kernel
        return (1-g)*((1-f)*k[i,j]+f*k[i+1,j])+g*((1-f)*k[i,j+1]+f*k[i+1,j+1])

@dataclass(frozen=True)
class ComptonRates:
    """Gas gain positive; heating/cooling are positive/negative spectral parts.

    These are not individual microscopic scattering probabilities. Thomson
    temperature is a reference moment even when backend is XSTAR.
    """
    backend: str
    radiation_method: str
    heating: np.ndarray
    cooling: np.ndarray
    net_power: np.ndarray
    thomson_temperature_K: np.ndarray
    energy_intensity: np.ndarray
    outside_fraction: np.ndarray
    represented_band_eV: tuple | None = None
    excluded_sed_fraction: float | None = None
    quadrature_order: int | None = None
    source_provenance: str = ''
    kernel_sha256: str | None = None


def compton_rates(temperature_K,electron_density_cm3,radiation: ComptonRadiation,*,backend='thomson',kernel=None,outside='raise',thomson_max_dimensionless=0.01):
    """Local signed thermal exchange, erg cm^-3 s^-1.

    Thomson requires theta and active epsilon <= explicit limit (default .01).
    XSTAR clipping is opt-in; affected incident energy fraction is returned.
    Empty radiation nodes do not trigger bounds checks. Dark T_C is NaN.
    """
    if not isinstance(radiation,ComptonRadiation):raise TypeError('expected ComptonRadiation')
    t=_array(temperature_K,1,'temperature_K'); ne=_array(electron_density_cm3,1,'electron_density')
    e=radiation.energy_eV; w=radiation.energy_intensity_erg_cm2_s
    if t.shape!=ne.shape or len(t)!=len(e) or np.any(t<=0) or np.any(ne<0):raise ValueError('invalid plasma dimensions or values')
    theta=KB_ERG_K*t[:,None]/REST_ERG; eps=e/REST_EV; active=w>0
    if backend=='thomson':
        if not np.isfinite(thomson_max_dimensionless) or not 0<thomson_max_dimensionless<=.1:raise ValueError('invalid Thomson validity limit')
        if np.any(active & ((theta>thomson_max_dimensionless)|(eps>thomson_max_dimensionless))):raise ValueError('outside Thomson approximation; use XSTAR or explicit band')
        if outside!='raise':raise ValueError('Thomson has no clipping policy')
        gain=eps-4*theta; bad=np.zeros_like(active)
    elif backend=='xstar':
        if not isinstance(kernel,XstarComptonKernel):raise TypeError('require XstarComptonKernel')
        bad=active & ((theta<kernel.theta[0])|(theta>kernel.theta[-1])|(eps<kernel.epsilon[0])|(eps>kernel.epsilon[-1]))
        if outside not in ('raise','clip'):raise ValueError('unknown XSTAR boundary policy')
        if outside=='raise' and np.any(bad):raise ValueError('active spectrum outside XSTAR table')
        gain=-kernel.evaluate(theta,eps,outside='clip')
    else:raise ValueError('unknown Compton backend')
    flux=w.sum(axis=1); factor=ne*SIGMA_T
    h=factor*np.sum(w*np.maximum(gain,0),axis=1); c=factor*np.sum(w*np.maximum(-gain,0),axis=1)
    tc=np.divide(np.sum(w*e,axis=1)*EV_ERG,4*KB_ERG_K*flux,out=np.full_like(flux,np.nan),where=flux>0)
    frac=np.divide(np.sum(w*bad,axis=1),flux,out=np.zeros_like(flux),where=flux>0)
    if not all(np.isfinite(x).all() for x in (h,c,h-c,flux,frac,tc[flux>0])):raise ValueError('nonrepresentable Compton diagnostic')
    return ComptonRates(backend,radiation.method,*map(_readonly,(h,c,h-c,tc,flux,frac)),
                        radiation.represented_band_eV,radiation.excluded_sed_fraction,
                        radiation.quadrature_order,radiation.source_provenance,
                        kernel.sha256 if backend=='xstar' else None)

@dataclass(frozen=True)
class ComptonThermalDiagnostics:
    """M12.5b ledger plus explicitly selected non-overlapping Compton exchange."""
    base: ThermalDiagnostics
    compton: ComptonRates
    total_heat: np.ndarray
    total_cooling: np.ndarray
    net_power: np.ndarray
    heating_time_s: np.ndarray
    cooling_time_s: np.ndarray
    net_time_s: np.ndarray


def compton_thermal_diagnostics(result,cooling_table,radiation,**options):
    """Evaluate Compton exchange at the same converged state as FS10/GF2012."""
    base=fixed_temperature_diagnostics(result,cooling_table)
    c=compton_rates(result.equilibrium.state.temperature_K,base.cooling.electron_density_cm3,radiation,**options)
    h=base.total_heat+c.heating; loss=base.cooling.total_power+c.cooling; net=h-loss
    if not all(np.isfinite(x).all() for x in (h,loss,net)):raise ValueError('nonrepresentable thermal diagnostic')
    def times(p):
        with np.errstate(over='ignore',divide='ignore',invalid='ignore'):
            return np.divide(base.thermal_energy_density,p,out=np.full_like(p,np.inf),where=p>0)
    return ComptonThermalDiagnostics(base,c,*map(_readonly,(h,loss,net,times(h),times(loss),times(abs(net)))))
