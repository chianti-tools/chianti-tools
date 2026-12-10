"""Isotropic point-source geometry and optically thin diagnostics only."""
from dataclasses import dataclass
import numpy as np
from .sed import SED, C_CM_S, RYD_EV
from .energy import EnergyGrid
from .state import RadiationField,_array
PC_CM=3.0856775814913673e18

@dataclass(frozen=True)
class PointSource:
    """Stationary isotropic source; position in pc; absolute SED luminosity."""
    sed: SED
    position_pc: tuple=(0.,0.,0.)
    def __post_init__(self):
        if not isinstance(self.sed,SED): raise TypeError('expected SED')
        p=_array(self.position_pc,1,'position_pc')
        if p.shape!=(3,): raise ValueError('expected three coordinates')
        object.__setattr__(self,'position_pc',tuple(p))
    def _radius(self,positions_pc):
        p=np.asarray(positions_pc,float)
        if p.ndim!=2 or p.shape[1]!=3 or not np.all(np.isfinite(p)): raise ValueError('positions must be finite (ncell,3)')
        r=np.linalg.norm(p-np.asarray(self.position_pc),axis=1)*PC_CM
        if np.any(r<=0) or not np.all(np.isfinite(r)): raise ValueError('point source singularity or invalid radius')
        return r
    def thin_field(self,positions_pc,grid: EnergyGrid,*,include_energy=False):
        """Optically thin group photon intensity; optional energy moment.

        By default no extra cell-by-group array is allocated. With
        include_energy=True, spectral rates use the group energy moment for
        primary excess energy, while cross sections remain midpoint samples.
        """
        r=self._radius(positions_pc); groups=grid.bin(self.sed)
        area=4*np.pi*r[:,None]**2
        energy=groups.luminosity_erg_s[None,:]/area if include_energy else None
        return RadiationField(grid.edges_eV,groups.photon_rate_s[None,:]/area,energy)
    def ionization_parameters(self,positions_pc,hydrogen_density_cm3,*,hydrogen_threshold_eV=13.6,xi_band_eV=(RYD_EV,1000*RYD_EV)):
        """Return optically thin U (dimensionless) and xi (erg cm/s)."""
        r=self._radius(positions_pc); n=np.broadcast_to(np.asarray(hydrogen_density_cm3,float),r.shape)
        if np.any(n<=0) or not np.all(np.isfinite(n)): raise ValueError('positive finite hydrogen density required')
        return self.sed.photon_rate(hydrogen_threshold_eV)/(4*np.pi*r*r*n*C_CM_S),self.sed.ionizing_luminosity(*xi_band_eV)/(r*r*n)
