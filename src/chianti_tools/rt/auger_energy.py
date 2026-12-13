"""Explicit KM93 mean Auger-energy prescriptions (M12.4i.4).

No individual-electron spectrum, deposition or thermal coupling. A candidate
is usable only with complete vacancy data and a nonnegative budget. Rejected
components retain their original signed diagnostics; no clipping or fallback.
"""
from __future__ import annotations
from dataclasses import dataclass
from types import MappingProxyType
from math import fsum
import numpy as np
from .auger import AugerProbabilities
from .relaxation import RelaxationEnergyKernels
from .spectral import PhotoCrossSections, _native, _fit, _check, _threads
from .state import _array, PlasmaState, RadiationField
from .sed import EV_ERG


@dataclass(frozen=True)
class AugerEnergyChoice:
    """Per fine-structure component, in eV per absorption event.

    candidate_eV may be negative; residual_eV is the signed mixed-source
    remainder after the candidate. accepted_eV is None for rejected data.
    """
    candidate_eV: float | None
    mean_electrons: float | None
    residual_eV: float | None
    accepted_eV: float | None
    reason: str


def _choice(v, record, probabilities, bound, prescription):
    count = (fsum(j*float(p) for j,p in enumerate(probabilities))
             if probabilities is not None else (0. if bound==1 else None))
    budget = v.remaining_eV
    if prescription=='energy_balance':
        candidate=budget if bound>1 else 0.
    elif record is not None:
        candidate=(record.auger_energy_eV if prescription=='tabulated'
                   else record.corrected_auger_energy_eV)
    else:
        candidate=0. if bound==1 else None
    residual=None if budget is None or candidate is None else budget-candidate
    if budget is None or candidate is None or count is None:
        reason='incomplete'
    elif candidate<0:
        reason='negative_candidate'
    elif candidate>0 and count==0:
        reason='no_auger_electrons'
    elif residual<0:
        reason='over_budget'
    else:
        reason='accepted'
    return AugerEnergyChoice(candidate,count,residual,candidate if reason=='accepted' else None,reason)


@dataclass(frozen=True)
class AugerEnergyRates:
    """Selected kinetic power and rejected event rate, plus unchanged ledger."""
    relaxation: object
    auger_power: np.ndarray
    rejected_events: np.ndarray
    rejected_binding_power: np.ndarray

    @property
    def remaining_power(self):
        """Signed unassigned energy, including incomplete/rejected channels."""
        return self.relaxation.remaining_power-self.auger_power


@dataclass(frozen=True)
class AugerEnergyKernels:
    """Nonnegative *accepted* mean kinetic-energy kernel, not a spectrum.

    Strict rejection by default. Explicit invalid='partial' excludes rejected
    components from kinetic power while retaining their event and binding
    budgets. Their energies remain unresolved, not physically zero.
    """
    relaxation: RelaxationEnergyKernels
    prescription: str
    invalid: str
    choices: object
    auger_eV_cm2: np.ndarray
    rejected_sigma_cm2: np.ndarray
    rejected_binding_eV_cm2: np.ndarray

    def __post_init__(self):
        shape=self.relaxation.binding_eV_cm2.shape
        for name in ('auger_eV_cm2','rejected_sigma_cm2','rejected_binding_eV_cm2'):
            a=_array(getattr(self,name),2,name)
            if a.shape!=shape or np.any(a<0): raise ValueError('invalid energy kernel')
            object.__setattr__(self,name,a)
        object.__setattr__(self,'choices',MappingProxyType(dict(self.choices)))

    @classmethod
    def prepare(cls,data,auger,relaxation,*,prescription='tabulated',invalid='raise',library=None):
        """Select a prescription without altering accepted charge branches.

        energy_balance assigns the entire nonnegative available budget to
        Auger electrons only when mean multiplicity is positive. This is an
        explicit mixed-source approximation, not a physical cascade result.
        """
        if prescription not in ('tabulated','km93_corrected','energy_balance') or invalid not in ('raise','partial'):
            raise ValueError('invalid Auger energy prescription or policy')
        if not isinstance(data,PhotoCrossSections) or not isinstance(auger,AugerProbabilities) or not isinstance(relaxation,RelaxationEnergyKernels):
            raise TypeError('invalid Auger energy inputs')
        if auger.sha256!=relaxation.source_sha256['table2'] or any(relaxation.source_sha256.get(k)!=v for k,v in data.source_sha256.items()):
            raise ValueError('atomic source mismatch')
        shape=relaxation.binding_eV_cm2.shape
        energy,rejected,binding=(np.zeros(shape) for _ in range(3)); choices={}
        edges=relaxation.grid.edges_eV;nodes=np.sqrt(edges[:-1])*np.sqrt(edges[1:]);lib=_native(library)
        for z in relaxation.layout.atomic_numbers:
            for q in range(z):
                i=relaxation.layout.stage_index(z,q)
                for n,l,p in data._partial[z,q]:
                    sigma=_fit(lib,nodes,p,95,l)
                    if not np.any(sigma):continue
                    for s,w in auger._shells(n,l):
                        key=z,q,n,l,s;v=relaxation.vacancies[key]
                        c=_choice(v,auger.records.get((z,q,s)),auger.rows.get((z,q,s)),z-q,prescription)
                        choices[key]=c
                        if c.accepted_eV is None:
                            if invalid=='raise':raise ValueError(f'Auger energy rejected {key}: {c.reason}')
                            rejected[i]+=w*sigma;binding[i]+=w*sigma*p[0]
                        else:energy[i]+=w*sigma*c.accepted_eV
        if set(choices)!=set(relaxation.vacancies):raise ValueError('vacancy mapping mismatch')
        return cls(relaxation,prescription,invalid,choices,energy,rejected,binding)

    def volume_rates(self,state,field,*,threads=1,library=None):
        r=self.relaxation.volume_rates(state,field,threads=threads,library=library)
        lib=_native(library); t=_threads(threads); z=np.asarray(state.layout.atomic_numbers,dtype=np.int32)
        nc=state.temperature_K.size;ns,ng=self.auger_eV_cm2.shape
        def pair(sigma,energy):
            a=np.empty(nc);b=np.empty(nc)
            _check(lib.ct_rt_volume_rates(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,field.photon_intensity_cm2_s,sigma,energy*EV_ERG,a,b,t))
            return a,b
        events,power=pair(self.rejected_sigma_cm2,self.auger_eV_cm2)
        _,binding=pair(self.rejected_sigma_cm2,self.rejected_binding_eV_cm2)
        return AugerEnergyRates(r,power,events,binding)
