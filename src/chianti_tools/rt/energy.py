"""Conservative source energy groups; not a cross-section quadrature."""
from dataclasses import dataclass
import numpy as np
from .state import _array
from .sed import EV_ERG, SED

@dataclass(frozen=True)
class EnergyGrid:
    """Positive increasing group boundaries in eV."""
    edges_eV: np.ndarray
    def __post_init__(self):
        e=_array(self.edges_eV,1,'edges_eV')
        if len(e)<2 or e[0]<=0 or np.any(np.diff(e)<=0): raise ValueError('invalid energy edges')
        object.__setattr__(self,'edges_eV',e)

    @classmethod
    def logarithmic(cls,emin_eV,emax_eV,ngroups,*,thresholds_eV=()):
        """Insert supplied thresholds strictly inside the requested band."""
        if isinstance(ngroups,bool) or not isinstance(ngroups,(int,np.integer)) or ngroups<1: raise ValueError('positive integer group count required')
        if not 0<emin_eV<emax_eV: raise ValueError('invalid energy band')
        return cls(np.geomspace(emin_eV,emax_eV,ngroups+1)).with_thresholds(thresholds_eV)

    def with_thresholds(self,thresholds_eV):
        t=np.asarray(thresholds_eV,float)
        if t.ndim!=1 or np.any(~np.isfinite(t)) or np.any(t<=0): raise ValueError('invalid thresholds')
        e=self.edges_eV
        return EnergyGrid(np.unique(np.r_[e,t[(t>e[0])&(t<e[-1])]]))

    def bin(self,sed):
        """Integrate luminosity and photon number independently in every group."""
        if not isinstance(sed,SED): raise TypeError('expected SED')
        return GroupedSED(self,np.array([sed.ionizing_luminosity(a,b) for a,b in zip(self.edges_eV[:-1],self.edges_eV[1:])]),np.array([sed.photon_rate(a,b) for a,b in zip(self.edges_eV[:-1],self.edges_eV[1:])]))

@dataclass(frozen=True)
class GroupedSED:
    """Source luminosities per group, not local radiation intensities."""
    grid: EnergyGrid
    luminosity_erg_s: np.ndarray
    photon_rate_s: np.ndarray
    def __post_init__(self):
        if not isinstance(self.grid,EnergyGrid): raise TypeError('expected EnergyGrid')
        l=_array(self.luminosity_erg_s,1,'luminosity_erg_s'); q=_array(self.photon_rate_s,1,'photon_rate_s')
        if l.shape!=q.shape or len(l)!=len(self.grid.edges_eV)-1 or np.any(l<0) or np.any(q<0) or np.any((l==0)!=(q==0)): raise ValueError('invalid group luminosities')
        mean=np.divide(l,q*EV_ERG,out=np.zeros_like(l),where=q>0); e=self.grid.edges_eV
        if np.any((q>0)&((mean<e[:-1]*(1-1e-10))|(mean>e[1:]*(1+1e-10)))): raise ValueError('group mean outside energy bounds')
        object.__setattr__(self,'luminosity_erg_s',l); object.__setattr__(self,'photon_rate_s',q)
    @property
    def mean_energy_eV(self):
        """Mean photon energy; NaN for empty groups."""
        return np.divide(self.luminosity_erg_s,self.photon_rate_s*EV_ERG,out=np.full_like(self.photon_rate_s,np.nan),where=self.photon_rate_s>0)
