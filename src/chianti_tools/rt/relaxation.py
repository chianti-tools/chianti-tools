"""M12.4i.3: ionic potential and known fluorescence energy kernels.

Kaastra & Mewe (1993), A&AS 97, 443 (tables 2, 3); Verner & Yakovlev
(1995), A&AS 109, 125; CHIANTI 11.0.2 ground-state ionization potentials.
No Auger kinetic-energy prescription, fluorescence transport, or heating.
"""
from __future__ import annotations
from dataclasses import dataclass
from math import fsum
from pathlib import Path
from types import MappingProxyType
import hashlib
import numpy as np
from .state import IonLayout, PlasmaState, RadiationField, _array, _integer
from .electron_rates import _CM_EV, _numbers, _records
from .sed import EV_ERG
from .auger import AugerProbabilities, PhotoTransitionKernels
from .fluorescence import FluorescenceYields
from .spectral import PhotoCrossSections, _native, _fit, _check, _threads


class IonizationPotentials:
    """CHIANTI 11.0.2 successive ground-state ionization potentials [eV].

    Read only VERSION and ip/chianti.ip. The initial charge is stage-1;
    missing stages raise rather than extrapolate. No raw rate fits needed.
    """
    def __init__(self, root):
        root = Path(root)
        if (root/'VERSION').read_text().strip() != '11.0.2':
            raise ValueError('require CHIANTI 11.0.2 ionization potentials')
        path = root/'ip/chianti.ip'
        values = {}
        for line in _records(path):
            v = _numbers(line)
            if len(v) < 3:
                raise ValueError('invalid ionization potential row')
            z, st = map(int, v[:2]); q = st-1
            if v[0] != z or v[1] != st or not 1 <= z <= 118 or not 0 <= q < z or v[2] <= 0 or (z,q) in values:
                raise ValueError('invalid/duplicate ionization potential')
            values[z,q] = float(v[2]*_CM_EV)
        self.values_eV = MappingProxyType(values)
        self.sha256 = hashlib.sha256(path.read_bytes()).hexdigest()

    def energy_eV(self, Z, q, final_charge):
        """Ground-state potential-energy increase from q to final_charge."""
        z,q,u = map(_integer, (Z,q,final_charge))
        if not 1 <= z <= 118 or not 0 <= q <= u <= z:
            raise ValueError('invalid charge interval')
        return fsum(self.values_eV[z,k] for k in range(q,u))


@dataclass(frozen=True)
class VacancyEnergy:
    """One active Verner/KM93 mapping component, before cross-section weighting.

    The key is (Z,q,n,l,KM93 shell). Missing fluorescence is None, not zero.
    Ionic energy includes the explicit single-ionization fallback if selected.
    """
    statistical_weight: float
    verner_threshold_eV: float
    ionic_potential_eV: float
    fluorescence_eV: float | None
    missing_auger: bool

    @property
    def remaining_eV(self):
        """Signed difference before Auger kinetic energy; None if incomplete."""
        if self.missing_auger or self.fluorescence_eV is None:
            return None
        return self.verner_threshold_eV-self.ionic_potential_eV-self.fluorescence_eV


@dataclass(frozen=True)
class RelaxationEnergyRates:
    """Cell-local powers (erg cm^-3 s^-1) and event rates (cm^-3 s^-1).

    Known fluorescence is only the contribution of supplied records. Ionic
    potential includes any explicit single-ionization approximation. The
    signed remainder is a diagnostic, not Auger kinetic power or heat.
    """
    absorption_events: np.ndarray
    primary_power: np.ndarray
    binding_power: np.ndarray
    ionic_potential_power: np.ndarray
    known_fluorescence_power: np.ndarray
    missing_auger_events: np.ndarray
    missing_fluorescence_events: np.ndarray
    incomplete_events: np.ndarray

    @property
    def remaining_power(self):
        return self.binding_power-self.ionic_potential_power-self.known_fluorescence_power

    @property
    def absorbed_power(self):
        return self.primary_power+self.binding_power


@dataclass(frozen=True)
class RelaxationEnergyKernels:
    """Source-independent group kernels sharing the accepted Auger branches.

    Energies are in eV cm^2, missing-data cross sections in cm^2. The
    ionic potential kernel is constructed directly from the charge-transition
    cross sections. Fluorescence uses the identical statistical fine-structure
    weights. No independently renormalized shell or fluorescence yields.
    Use prepare() to validate inputs and construct the kernels.
    """
    branches: PhotoTransitionKernels
    binding_eV_cm2: np.ndarray
    ionic_potential_eV_cm2: np.ndarray
    known_fluorescence_eV_cm2: np.ndarray
    missing_auger_sigma_cm2: np.ndarray
    missing_fluorescence_sigma_cm2: np.ndarray
    incomplete_sigma_cm2: np.ndarray
    vacancies: object
    source_sha256: object

    def __post_init__(self):
        if not isinstance(self.branches, PhotoTransitionKernels):
            raise TypeError('require Auger branches')
        sigma = self.branches.base.sigma_cm2
        for name in ('binding_eV_cm2','ionic_potential_eV_cm2','known_fluorescence_eV_cm2','missing_auger_sigma_cm2','missing_fluorescence_sigma_cm2','incomplete_sigma_cm2'):
            a = _array(getattr(self,name),2,name)
            if a.shape != sigma.shape or np.any(a<0):
                raise ValueError(f'invalid {name}')
            if np.any(a[np.asarray(self.layout.offsets[1:])-1]):
                raise ValueError('bare stage must have zero kernel')
            object.__setattr__(self,name,a)
        u,a,f = self.incomplete_sigma_cm2,self.missing_auger_sigma_cm2,self.missing_fluorescence_sigma_cm2
        if np.any(u>sigma*(1+2e-14)) or np.any(a>u*(1+2e-14)) or np.any(f>u*(1+2e-14)) or np.any(u>(a+f)*(1+2e-14)):
            raise ValueError('inconsistent missing coverage cross sections')
        object.__setattr__(self,'vacancies',MappingProxyType(dict(self.vacancies)))
        object.__setattr__(self,'source_sha256',MappingProxyType(dict(self.source_sha256)))

    @property
    def layout(self): return self.branches.layout

    @property
    def grid(self): return self.branches.base.grid

    @property
    def remaining_eV_cm2(self):
        """Signed diagnostic; incomplete and mixed-source budgets need not close."""
        return self.binding_eV_cm2-self.ionic_potential_eV_cm2-self.known_fluorescence_eV_cm2

    @classmethod
    def prepare(cls,data,auger,fluorescence,potentials,layout,grid,*,missing_auger='raise',missing_fluorescence='raise',library=None):
        """Build on the same edge-aligned V95 grid as Auger branching.

        ``missing_auger='single'`` is the existing explicit approximation.
        ``missing_fluorescence='partial'`` returns known contribution only,
        with per-group missing cross sections. Default is strict rejection
        of active unlisted multi-electron vacancies. Single-electron ions
        cannot fluoresce after photoionization to the bare nucleus.
        """
        if not isinstance(data,PhotoCrossSections) or not isinstance(auger,AugerProbabilities) or not isinstance(fluorescence,FluorescenceYields) or not isinstance(potentials,IonizationPotentials) or not isinstance(layout,IonLayout):
            raise TypeError('invalid relaxation inputs')
        if missing_fluorescence not in ('raise','partial'):
            raise ValueError('invalid fluorescence missing-data policy')
        branches=auger.kernels(data,layout,grid,missing=missing_auger,library=library)
        shape=branches.base.sigma_cm2.shape
        binding,ion,fl,ma,mf,union=(np.zeros(shape) for _ in range(6))
        edges=grid.edges_eV; nodes=np.sqrt(edges[:-1])*np.sqrt(edges[1:]); lib=_native(library)
        vacancies={}
        for z in layout.atomic_numbers:
            for q in range(z):
                i=layout.stage_index(z,q)
                # Require the entire supplied ground-state charge chain.
                energies=[potentials.energy_eV(z,q,u) for u in range(q+1,z+1)]
                ion[i]=branches.adjacent_sigma_cm2[i]*energies[0]
                for n,l,p in data._partial[z,q]:
                    sigma=_fit(lib,nodes,p,95,l)
                    if not np.any(sigma): continue
                    binding[i]+=sigma*p[0]
                    for s,w in auger._shells(n,l):
                        key=(z,q,s); fullkey=(z,q,n,l,s)
                        ps=auger.rows.get(key)
                        am=ps is None and z-q>1
                        em=energies[0] if ps is None else fsum(float(pr)*e for pr,e in zip(ps,energies))
                        if key in fluorescence.by_vacancy:
                            ef=fluorescence.mean_energy_eV(*key)
                        elif z-q==1:
                            ef=0.
                        else:
                            ef=None
                        fm=ef is None
                        if fm and missing_fluorescence=='raise':
                            raise ValueError(f'missing active fluorescence shell {fullkey}; explicit missing_fluorescence="partial" required')
                        weighted=w*sigma
                        if not fm: fl[i]+=weighted*ef
                        if am: ma[i]+=weighted
                        if fm: mf[i]+=weighted
                        if am or fm: union[i]+=weighted
                        vacancies[fullkey]=VacancyEnergy(w,p[0],em,ef,am)
        for k,(z,q,u) in enumerate(branches.upward_jumps):
            ion[layout.stage_index(z,q)]+=branches.jump_sigma_cm2[k]*potentials.energy_eV(z,q,u)
        # Reproduce the accepted primary-energy kernel without subtraction
        # near a threshold; compare the sum of positive energy components.
        base=branches.base
        if not np.allclose(binding+base.primary_excess_erg_cm2/EV_ERG,base.sigma_cm2*nodes,rtol=2e-14,atol=0):
            raise ValueError('binding and primary kernels inconsistent')
        if {k for k,v in vacancies.items() if v.missing_auger}!=set(branches.missing_shells):
            raise ValueError('Auger coverage differs from branching')
        provenance={**data.source_sha256,'table2':auger.sha256,'table3':fluorescence.sha256,'chianti.ip':potentials.sha256,
                    'missing_auger':missing_auger,'missing_fluorescence':missing_fluorescence}
        return cls(branches,binding,ion,fl,ma,mf,union,vacancies,provenance)

    def volume_rates(self,state,field,*,threads=1,library=None):
        """Contract against supplied state/field using existing native loops.

        No cell-by-stage-by-group intermediate. Only the primary kinetic term
        needs the energy moment; vacancy terms use group photon counts.
        """
        if not isinstance(state,PlasmaState) or state.layout!=self.layout:
            raise ValueError('plasma layout mismatch')
        if not isinstance(field,RadiationField) or not np.array_equal(field.energy_edges_eV,self.grid.edges_eV):
            raise ValueError('radiation grid mismatch')
        nc=state.temperature_K.size; ns,ng=self.binding_eV_cm2.shape
        if field.photon_intensity_cm2_s.shape!=(nc,ng) or state.fractions.shape!=(nc,ns) or state.hydrogen_density_cm3.shape!=(nc,) or state.abundance_per_H.shape!=(len(self.layout.atomic_numbers),):
            raise ValueError('plasma or radiation dimensions changed')
        lib=_native(library); t=_threads(threads); z=np.asarray(self.layout.atomic_numbers,dtype=np.int32)
        def pair(sigma,energy):
            a=np.empty(nc); b=np.empty(nc)
            _check(lib.ct_rt_volume_rates(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,field.photon_intensity_cm2_s,sigma,energy*EV_ERG,a,b,t))
            return a,b
        absorption,primary=self.branches.base.volume_rates(state,field,threads=threads,library=library)
        ma,ion=pair(self.missing_auger_sigma_cm2,self.ionic_potential_eV_cm2)
        mf,fl=pair(self.missing_fluorescence_sigma_cm2,self.known_fluorescence_eV_cm2)
        incomplete,binding=pair(self.incomplete_sigma_cm2,self.binding_eV_cm2)
        return RelaxationEnergyRates(absorption,primary,binding,ion,fl,ma,mf,incomplete)
