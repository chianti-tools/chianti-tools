"""M12.4i.5: mean-electron KM93 Auger deposition through FS10.

Each accepted fine-structure component is approximated by N_A electrons
of kinetic energy E_A/N_A per absorption (expectation values, not an
actual cascade spectrum). Rejected components never enter deposition.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .fs10 import FS10PrimaryKernels, FS10PreparedRates, _readonly
from .auger_energy import AugerEnergyKernels, AugerEnergyRates
from .spectral import _native, _fit
from .state import RadiationField
from .sed import EV_ERG


@dataclass(frozen=True)
class FS10AugerPreparedRates:
    """Separate per-ion primary and mean-Auger FS10 powers (erg/s/ion)."""
    primary: FS10PreparedRates
    auger: FS10PreparedRates


@dataclass(frozen=True)
class AugerDepositionLedger:
    """Final-state kinetic powers and partitions; not net thermal balance."""
    energy: AugerEnergyRates
    primary: object
    auger: object

    @property
    def remaining_power(self):
        """Signed relaxation remainder, not available heat."""
        return self.energy.remaining_power


class FS10AugerKernels(FS10PrimaryKernels):
    """Opt-in primary + mean-energy Auger deposition on identical branches.

    The per-component mean energy is evaluated before fine-structure
    averaging. FS10 x-node powers are reused in nonlinear feedback; no
    extra photon thresholds are needed for the fixed Auger energies.
    max_output_bytes limits the two retained prepared rate arrays plus
    one combined array (not total process RSS).
    """
    def __init__(self,data,kinetic,deposition,*,library=None,max_output_bytes=256*1024**2):
        if not isinstance(kinetic,AugerEnergyKernels):
            raise TypeError('require qualified Auger energy kernels')
        if any(kinetic.relaxation.source_sha256.get(k)!=v for k,v in data.source_sha256.items()):
            raise ValueError('Auger deposition atomic source mismatch')
        super().__init__(data,kinetic.relaxation.branches,deposition,library=library,max_output_bytes=max_output_bytes)
        self.kinetic=kinetic
        mid=np.sqrt(self.edges[:-1])*np.sqrt(self.edges[1:]);lib=_native(library)
        shells=[]
        for key,c in kinetic.choices.items():
            if c.accepted_eV is None or c.accepted_eV==0: continue
            if c.mean_electrons is None or c.mean_electrons<=0:
                raise ValueError('positive Auger energy requires positive multiplicity')
            z,q,n,l,s=key;v=kinetic.relaxation.vacancies[key]
            p=next(p for nn,ll,p in data._partial[z,q] if (nn,ll)==(n,l))
            sig=_fit(lib,mid,p,95,l)*v.statistical_weight
            deposited=deposition.node_energy(c.accepted_eV/c.mean_electrons)*c.mean_electrons
            if not np.isfinite(deposited).all() or np.any(deposited<0) or np.any(deposited[...,:5].sum(axis=-1)>c.accepted_eV*(1+2e-14)):
                raise ValueError('invalid Auger deposition budget')
            idx=np.flatnonzero(sig>0)
            shells.append((self.base.layout.stage_index(z,q),idx,_readonly(sig[idx]),_readonly(deposited)))
        self.auger_shells=tuple(shells)

    def auger_rates(self,field):
        """Per-ion accepted kinetic power and FS10 channels at all x nodes."""
        if not isinstance(field,RadiationField) or not np.array_equal(field.energy_edges_eV,self.edges):
            raise ValueError('Auger deposition requires matching photon grid')
        p=field.photon_intensity_cm2_s;nc=len(p);ns=self.base.layout.nstages;nx=len(self.deposition.ionized_fraction)
        if 8*nc*ns*(1+nx*6)>self.max_output_bytes:
            raise ValueError('FS10 output exceeds limit; process bounded cell batches')
        kinetic=(p@self.kinetic.auger_eV_cm2.T)*EV_ERG
        channels=np.zeros((nc,nx,ns,6))
        for stage,idx,sigma,dep in self.auger_shells:
            # Bounded photon-group temporary, independent of all-stage arrays.
            events=np.zeros(nc)
            for start in range(0,len(idx),512):
                j=idx[start:start+512];events+=p[:,j]@sigma[start:start+512]
            channels[:,:,stage,:]+=events[:,None,None]*dep[None,:,:]*EV_ERG
        if not np.isfinite(kinetic).all() or not np.isfinite(channels).all() or np.any(channels<0) or np.any(channels[...,:5].sum(axis=-1)>kinetic[:,None,:]*(1+2e-12)):
            raise ValueError('Auger grouped energy budget invalid')
        return FS10PreparedRates(_readonly(kinetic),_readonly(channels))

    def rates(self,field):
        if not isinstance(field,RadiationField):raise TypeError('require radiation field')
        nc=len(field.photon_intensity_cm2_s);ns=self.base.layout.nstages;nx=len(self.deposition.ionized_fraction)
        if 3*8*nc*ns*(1+nx*6)>self.max_output_bytes:
            raise ValueError('combined FS10 output exceeds limit; process bounded cell batches')
        return FS10AugerPreparedRates(super().rates(field),self.auger_rates(field))

    def feedback(self,state,rates):
        """Apply identical target correction to the sum of electron sources."""
        if not isinstance(rates,FS10AugerPreparedRates):raise TypeError('require combined prepared rates')
        return super().feedback(state,FS10PreparedRates(rates.primary.primary_power+rates.auger.primary_power,rates.primary.channel_power+rates.auger.channel_power))

    def ledger(self,state,field,rates,*,threads=1,library=None):
        """Separate primary/Auger partitions and signed relaxation ledger."""
        p=super().feedback(state,rates.primary);a=super().feedback(state,rates.auger)
        e=self.kinetic.volume_rates(state,field,threads=threads,library=library)
        if not np.allclose(a.band_power_erg_cm3_s.sum(axis=1),e.auger_power,rtol=2e-12,atol=0) or not np.allclose(p.band_power_erg_cm3_s.sum(axis=1),e.relaxation.primary_power,rtol=2e-12,atol=0):
            raise ValueError('inconsistent primary/Auger energy ledger')
        return AugerDepositionLedger(e,p,a)
