"""M12.7f: scoped fixed-hydro-temperature replay on original radial shells.

Reduced complete legacy rate chains; no inference of missing Si/S/Fe rates.
The unsolved suffix can transmit using archived populations, explicitly a
prescribed continuation, NOT a globally converged PIE solution.
"""
from dataclasses import dataclass
import operator
import numpy as np
from .state import IonLayout, PlasmaState
from .radial_transport import SphericalShellGrid
from .radial_native import transport_moments_native
from .radial_branches_f import solve_branch_radial_f, OpacityRoundingAudit
from .legacy_rates import LegacyElectronRates
from .superwind_rt import normalized_error
from .native import electron_density

FULL=IonLayout((1,2,6,7,8,10,12,14,16,26))
SUPPORTED=IonLayout((1,2,6,7,8,10,12))
OMITTED=(14,16,26)
TMIN,TMAX=1e4,1e8

def reduced_state(state):
    if state.layout!=FULL: raise ValueError('expected original ten-element layout')
    ind=[FULL.stage_index(z,q) for z in SUPPORTED.atomic_numbers for q in range(z+1)]
    ai=[FULL.atomic_numbers.index(z) for z in SUPPORTED.atomic_numbers]
    return PlasmaState(SUPPORTED,state.temperature_K,state.hydrogen_density_cm3,
                       state.abundance_per_H[ai],state.fractions[:,ind])

def coverage(state,max_solved_shells):
    if isinstance(max_solved_shells,(bool,np.bool_)):raise ValueError('invalid shell cap')
    n=operator.index(max_solved_shells)
    if n<1:raise ValueError('invalid shell cap')
    t=state.temperature_K
    warm=(t>=TMIN)&(t<=TMAX)&(state.hydrogen_density_cm3>0)
    # Never skip an unsupported intervening absorber.
    gaps=np.flatnonzero(~warm);stop=min(n,len(t),int(gaps[0]) if len(gaps) else len(t))
    return warm,np.arange(len(t))<stop

def replay(prepared,source,grid,archived,provider,max_solved_shells,*,threads=1,library=None):
    if not isinstance(provider,LegacyElectronRates):raise TypeError('explicit legacy rate provider required')
    if prepared.layout!=SUPPORTED or archived.layout!=FULL or grid.nshells!=len(archived.temperature_K):
        raise ValueError('incompatible profile or layout')
    if any(provider.coverage(SUPPORTED).values()):raise ValueError('unexpected missing supported rate')
    s=reduced_state(archived); warm,solved=coverage(s,max_solved_shells); n=int(solved.sum())
    if not n:raise ValueError('no contiguous eligible illuminated prefix')
    T=s.temperature_K;nh=s.hydrogen_density_cm3;ab=s.abundance_per_H
    # Exact original temperature nodes: no rate interpolation or flooring.
    rates=provider.prepare_table(SUPPORTED,np.unique(np.r_[TMIN,T[:n],TMAX]))
    subgrid=SphericalShellGrid(grid.faces_cm[:n+1])
    rounding=OpacityRoundingAudit(n)
    r=solve_branch_radial_f(prepared,subgrid,source,T[:n],nh[:n],ab,rates,threads=1,library=library,rounding_audit=rounding)
    if not r.valid_plasma.all() or not np.array_equal(r.state.temperature_K,T[:n]):raise ValueError('invalid solved prefix')
    op=prepared.energy.opacity
    q,l=source.photon_rate_s,source.luminosity_erg_s
    k0=op.opacity(s,threads=threads)
    base=transport_moments_native(grid,k0,q,l,threads=threads,library=library)
    # Same reduced species and source on both paths. Continue through
    # original outer cells, retaining archived populations there.
    k=k0.copy();k[:n]=r.opacity_cm1
    hybrid=transport_moments_native(grid,k,q,l,threads=threads,library=library)
    err=max(normalized_error(hybrid.photon.face[:n+1],r.radiation.photon.face,q),
            normalized_error(hybrid.energy.face[:n+1],r.radiation.energy.face,l))
    closure=max(float(np.max(abs(m.closure))) for x in (base,hybrid,r.radiation) for m in (x.photon,x.energy))
    if err>2e-12 or closure>1e-12:raise ValueError('causal continuation or moment closure')
    f=np.full_like(s.fractions,np.nan);f[:n]=r.fractions
    ne=np.full(len(T),np.nan);ne[:n]=r.electron_density_cm3
    heat=np.full(len(T),np.nan);heat[:n]=r.energy.heat_erg_s/grid.volumes_cm3[:n]
    residual=np.full(len(T),np.nan);residual[:n]=r.stationarity_residual
    charge=np.full(len(T),np.nan);charge[:n]=r.relative_charge_error
    ne_old=electron_density(s,threads=threads,library=library)
    norm=max(float(np.max(abs(r.fractions[:,lo:hi].sum(axis=1)-1))) for lo,hi in zip(SUPPORTED.offsets[:-1],SUPPORTED.offsets[1:]))
    ledger=float(np.max(abs(r.energy.shell_energy_relative_closure)))
    if max(norm,ledger)>1e-10 or np.max(abs(residual[:n]))>1e-8 or np.max(abs(charge[:n]))>1e-8:
        raise ValueError('coupled numerical residual')
    arrays=dict(faces_cm=grid.faces_cm,volume_cm3=grid.volumes_cm3,temperature_K=T,
                hydrogen_density_cm3=nh,atomic_numbers=np.array(SUPPORTED.atomic_numbers),
                omitted_atomic_numbers=np.array(OMITTED),abundance_per_H=ab,
                temperature_eligible=warm,solved=solved,archived_fractions=s.fractions,pie_fractions=f,
                archived_reduced_ne_cm3=ne_old,pie_ne_cm3=ne,heat_erg_cm3_s=heat,
                stationarity=residual,charge_error=charge,
                opacity_rounded_terms=np.pad(rounding.count,(0,len(T)-n)),
                ionic_density_rounded_terms=np.pad(rounding.density_count,(0,len(T)-n)),
                ionic_density_rounding_log10_bound=np.pad(np.where(np.isfinite(rounding.density_log10_bound),rounding.density_log10_bound,np.nan),(0,len(T)-n),constant_values=np.nan),
                ionic_charge_rounding_log10_bound=np.pad(np.where(np.isfinite(rounding.charge_log10_bound),rounding.charge_log10_bound,np.nan),(0,len(T)-n),constant_values=np.nan),
                opacity_rounding_log10_bound=np.pad(np.where(np.isfinite(rounding.log10_bound),rounding.log10_bound,np.nan),(0,len(T)-n),constant_values=np.nan),energy_edges_eV=prepared.grid.edges_eV,
                incident_Q=q,incident_L=l,archived_face_Q=base.photon.face.sum(axis=1),
                archived_face_L=base.energy.face.sum(axis=1),composite_face_Q=hybrid.photon.face.sum(axis=1),
                composite_face_L=hybrid.energy.face.sum(axis=1),prefix_escaped_group_Q=r.radiation.photon.escaped,
                prefix_escaped_group_L=r.radiation.energy.escaped,
                composite_escaped_group_Q=hybrid.photon.escaped,composite_escaped_group_L=hybrid.energy.escaped)
    ion=prepared.grid.edges_eV[:-1]>=13.6
    def maxbound(x):return float(x.max()) if np.isfinite(x).any() else None
    row=dict(ionic_density_rounded_terms=int(rounding.density_count.sum()),
             ionic_density_rounding_affected_shells=int(np.sum(rounding.density_count>0)),
             ionic_density_rounding_max_log10_bound=maxbound(rounding.density_log10_bound),
             ionic_charge_rounding_max_log10_bound=maxbound(rounding.charge_log10_bound),
             opacity_rounded_terms=int(rounding.count.sum()),opacity_rounding_affected_shells=int(np.sum(np.isfinite(rounding.log10_bound))),
             opacity_rounding_max_log10_bound=maxbound(rounding.log10_bound),
             cells=len(T),eligible=int(warm.sum()),solved=n,full_domain_coupled=n==len(T),
             solved_volume_fraction=float(grid.volumes_cm3[:n].sum()/grid.volumes_cm3.sum()),
             solved_hydrogen_mass_fraction=float((nh[:n]@grid.volumes_cm3[:n])/(nh@grid.volumes_cm3)),
             outer_solved_radius_cm=float(grid.faces_cm[n]),groups=len(q),
             max_fraction_difference=float(np.max(abs(f[:n]-s.fractions[:n]))),
             max_stationarity=float(np.max(abs(residual[:n]))),max_charge_error=float(np.max(abs(charge[:n]))),
             normalization_error=norm,energy_ledger_error=ledger,photon_energy_closure=closure,prefix_parity=err,
             archived_ionizing_escape=float(base.photon.escaped[ion].sum()/q[ion].sum()),
             composite_ionizing_escape=float(hybrid.photon.escaped[ion].sum()/q[ion].sum()),
             prefix_ionizing_escape=float(r.radiation.photon.escaped[ion].sum()/q[ion].sum()),
             prefix_deposition_heat_erg_s=float(r.energy.heat_erg_s.sum()),
             missing_branch_events_s=float(r.missing_branch_events_s.sum()),
             rate_provenance=r.rate_provenance,omitted_elements=list(OMITTED))
    return row,arrays
