"""Source-independent Auger charge-transition branching (M12.4 candidate).

Kaastra & Mewe (1993), A&AS 97, 443, table 2; Verner & Yakovlev (1995),
A&AS 109, 125. Use the V95 subshell model consistently for both total
absorption and branching. Probabilities count the total electrons ejected,
including the primary photoelectron. No 95-percent empirical cap, no SED
cache, no fabricated Auger energy deposition. The p-shell fine-structure
split uses statistical weights 1:2, an explicit approximation.
"""
from __future__ import annotations
from dataclasses import dataclass
import hashlib
from pathlib import Path
from types import MappingProxyType
import numpy as np
from .state import RadiationField, _array, _integer
from .spectral import PhotoCrossSections, SpectralKernels, _native, _fit, _check, _threads


@dataclass(frozen=True)
class AugerRecord:
    """Published KM93 table 2 energy metadata for one jj-resolved vacancy.

    ``q`` is the initial ionic charge (stage minus one). ``threshold_eV``
    is the Lotz threshold used by KM93, not the Verner cross-section edge.
    ``auger_energy_eV`` is the mean total kinetic energy of all Auger
    electrons per primary vacancy, excluding the primary photoelectron.
    ``epsilon_milli`` is the signed integer in the original record.
    These values are diagnostic metadata, not a deposited-energy model.
    """
    Z: int
    q: int
    shell: int
    threshold_eV: float
    auger_energy_eV: float
    epsilon_milli: int

    @property
    def epsilon(self):
        """Dimensionless signed discrepancy, KM93 equation (6)."""
        return self.epsilon_milli / 1000.0

    @property
    def corrected_auger_energy_eV(self):
        """Unclipped KM93 equation (7) diagnostic; may be negative.

        Not a physical energy if negative; never used in branching or heat.
        """
        return self.auger_energy_eV - self.epsilon * self.threshold_eV


class AugerProbabilities:
    """Read the fixed-width Kaastra & Mewe table; normalize rounding only.

    Missing shell data are not silently interpreted as zero Auger probability.
    For active unlisted shells with >1 bound electron, select an explicit
    ``missing='single'`` approximation or the default strict rejection.
    No probability mass beyond the remaining bound-electron count is allowed.
    ``rows`` retains the existing normalized probability arrays. ``records``
    exposes immutable :class:`AugerRecord` metadata under the same keys.
    """
    def __init__(self,path):
        path=Path(path);rows={};records={};maxerr=0.
        for line in path.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith(('#','%')): continue
            if len(line)<76: raise ValueError('short Auger probability record')
            z,q,s=int(line[:2]),int(line[2:5])-1,int(line[5:7]); key=(z,q,s)
            try:
                threshold=float(line[7:14]);energy=float(line[14:21]);epsilon=int(line[21:25])
            except ValueError as exc:
                raise ValueError(f'invalid Auger energy metadata {key}') from exc
            if not np.isfinite(threshold) or threshold<=0 or not np.isfinite(energy) or energy<0:
                raise ValueError(f'invalid Auger energy metadata {key}')
            p=np.array([int(line[26+5*j:31+5*j]) for j in range(10)],dtype=float)
            if not 1<=z<=30 or not 0<=q<z or not 1<=s<=7 or key in rows or np.any(p<0) or np.any(p[z-q:]!=0): raise ValueError(f'invalid Auger record {key}')
            total=p.sum();err=abs(total-1e4)/1e4;maxerr=max(maxerr,err)
            if err>0.001: raise ValueError(f'Auger probability sum outside rounding tolerance: {key}')
            p/=total;p.setflags(write=False);rows[key]=p
            records[key]=AugerRecord(z,q,s,threshold,energy,epsilon)
        if not rows: raise ValueError('no Auger probabilities')
        self.records=MappingProxyType(records);self.rows=MappingProxyType(rows);self.sha256=hashlib.sha256(path.read_bytes()).hexdigest();self.max_rounding_error=maxerr

    @staticmethod
    def _shells(n,l):
        # jj-resolved probabilities but LS-resolved V95 cross sections.
        return {(1,0):((1,1.),),(2,0):((2,1.),),(2,1):((3,1/3),(4,2/3)),
                (3,0):((5,1.),),(3,1):((6,1/3),(7,2/3))}.get((n,l),((0,1.),))

    def kernels(self,data,layout,grid,*,missing='raise',library=None):
        """Construct single and multi-electron photo-transition cross sections.

        The opacity and primary excess kernel are the accepted M12.3
        subshell-only model. ``missing='single'`` explicitly assigns all
        unknown active shell probability to single ionization and records
        every such approximation. A bare or one-electron ion cannot Auger.
        The same group grid and shell cross sections are used for all terms.
        """
        if not isinstance(data,PhotoCrossSections) or missing not in ('raise','single'): raise ValueError('invalid cross sections or missing-data policy')
        base=data.kernels(layout,grid,model='subshell',library=library)
        edges=grid.edges_eV; nodes=np.sqrt(edges[:-1])*np.sqrt(edges[1:]); ng=len(nodes)
        adjacent=np.zeros_like(base.sigma_cm2); branches={}; unknown=set();lib=_native(library)
        for z in layout.atomic_numbers:
            for q in range(z):
                i=layout.stage_index(z,q);n_bound=z-q
                for n,l,p in data._partial[z,q]:
                    sigma=_fit(lib,nodes,p,95,l)
                    if not np.any(sigma): continue
                    for shell,w in self._shells(n,l):
                        probability=self.rows.get((z,q,shell))
                        if probability is None:
                            if n_bound>1:
                                unknown.add((z,q,n,l,shell))
                                if missing=='raise': raise ValueError(f'missing active Auger shell {(z,q,n,l,shell)}; explicit missing="single" required')
                            adjacent[i]+=w*sigma
                            continue
                        adjacent[i]+=w*probability[0]*sigma
                        for j,pj in enumerate(probability[1:],2):
                            if pj>0:
                                key=(z,q,q+j)
                                if key not in branches: branches[key]=np.zeros(ng)
                                branches[key]+=w*pj*sigma
        keys=tuple(sorted(branches));jumps=np.array([branches[k] for k in keys]) if keys else np.empty((0,ng))
        return PhotoTransitionKernels(base,adjacent,keys,jumps,tuple(sorted(unknown)),self.sha256)


@dataclass(frozen=True)
class PhotoTransitionKernels:
    """Photon absorption partitioned into charge transitions, not energy yield."""
    base: SpectralKernels
    adjacent_sigma_cm2: np.ndarray
    upward_jumps: tuple
    jump_sigma_cm2: np.ndarray
    missing_shells: tuple
    auger_sha256: str

    def __post_init__(self):
        if not isinstance(self.base,SpectralKernels) or self.base.model!='subshell': raise ValueError('require same subshell absorption model')
        a=_array(self.adjacent_sigma_cm2,2,'adjacent cross sections')
        j=np.array(self.jump_sigma_cm2,dtype=float,copy=True,order='C');j.setflags(write=False)
        if a.shape!=self.base.sigma_cm2.shape or j.shape!=(len(self.upward_jumps),a.shape[1]) or np.any(a<0) or np.any(j<0) or not np.isfinite(j).all(): raise ValueError('invalid branch cross sections')
        total=a.copy();seen=set()
        for k,(z,q,u) in enumerate(self.upward_jumps):
            if (z,q,u) in seen or not 0<=q<u-1<z: raise ValueError('invalid jump')
            seen.add((z,q,u));i=self.base.layout.stage_index(z,q);total[i]+=j[k]
        if not np.allclose(total,self.base.sigma_cm2,rtol=2e-14,atol=0): raise ValueError('Auger branches do not conserve absorption')
        object.__setattr__(self,'adjacent_sigma_cm2',a);object.__setattr__(self,'jump_sigma_cm2',j)

    @property
    def layout(self): return self.base.layout

    def rates(self,field,*,threads=1,library=None):
        """Return adjacent and sparse upward jump frequencies [s^-1/ion]."""
        if not isinstance(field,RadiationField) or not np.array_equal(field.energy_edges_eV,self.base.grid.edges_eV): raise ValueError('radiation grid mismatch')
        sigma=np.ascontiguousarray(np.concatenate((self.adjacent_sigma_cm2,self.jump_sigma_cm2),axis=0))
        nc=field.photon_intensity_cm2_s.shape[0];ns=self.layout.nstages;ng=sigma.shape[1]
        if field.photon_intensity_cm2_s.shape!=(nc,ng) or sigma.shape[0]!=ns+len(self.upward_jumps): raise ValueError('branch/radiation dimensions changed')
        rate=np.empty((nc,len(sigma)));unused=np.empty_like(rate)
        lib=_native(library)
        _check(lib.ct_rt_spectral_rates(nc,len(sigma),ng,field.photon_intensity_cm2_s,sigma,np.zeros_like(sigma),rate,unused,_threads(threads)))
        return np.ascontiguousarray(rate[:,:ns]),np.ascontiguousarray(rate[:,ns:])

    def solve(self,table,temperature_K,hydrogen_density_cm3,abundance_per_H,field,*,threads=1,library=None):
        """Combined equilibrium with these actual spectral charge branches."""
        from .equilibrium import solve_equilibrium
        if table.layout!=self.layout: raise ValueError('rate-table layout mismatch')
        c,recomb=table.evaluate_balance(temperature_K);a,j=self.rates(field,threads=threads,library=library)
        return solve_equilibrium(self.layout,temperature_K,hydrogen_density_cm3,abundance_per_H,c,recomb,photoionization_s=a,
            upward_jumps=self.upward_jumps,jump_rates_s=j if self.upward_jumps else None,threads=threads,library=library)
