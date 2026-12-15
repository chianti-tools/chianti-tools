"""M12.7b direct, fixed-temperature, adjacent-only multi-element radial PIE.

Uses accepted prepared Verner midpoint opacity and native charge-neutral
equilibrium/march. Every primary photon absorption is explicitly approximated
as one adjacent ionization. No claim of physical branching or thermal balance.
"""
from dataclasses import dataclass
import numpy as np
from .state import IonLayout, _array
from .energy import EnergyGrid, GroupedSED
from .radial_opacity import PreparedIonicOpacity
from .radial_transport import SphericalShellGrid
from .radial_native import NativeRadialResult, transport_moments_native, _integer
from .equilibrium import solve_equilibrium
from .electron_rates import ElectronRateTable

OMITTED_CHANNELS = ("multi_electron_Auger_branches", "secondary_ionization",
                    "charge_exchange", "diffuse_recombination_radiation",
                    "scattering", "thermal_balance")

@dataclass(frozen=True)
class MultiElementRadialResult:
    layout: IonLayout
    temperature_K: np.ndarray
    hydrogen_density_cm3: np.ndarray
    abundance_per_H: np.ndarray
    valid_plasma: np.ndarray
    fractions: np.ndarray
    electron_density_cm3: np.ndarray
    opacity_cm1: np.ndarray
    photoionization_s: np.ndarray
    primary_absorbed_photons_s: np.ndarray
    relative_balance_residual: np.ndarray  # lower stage of each adjacent pair; bare/vacuum NaN
    relative_charge_error: np.ndarray     # vacuum NaN
    iterations: np.ndarray
    radiation: NativeRadialResult
    opacity_model: str
    atomic_source_sha256: tuple
    rate_provenance: str
    omitted_channels: tuple = OMITTED_CHANNELS
    approximation: str = "one_adjacent_ionization_per_primary_absorption"

def solve_multielement_radial(prepared, shells, source, temperature_K,
                              hydrogen_density_cm3, abundance_per_H,
                              rates, *, assume_single_ionization=False,
                              tolerance=1e-8, damping=0.5, max_iterations=1024,
                              threads=1, max_output_bytes=512*1024**2, library=None):
    """Causal shell-local opacity/adjacent equilibrium fixed point.
    
    rates is an ElectronRateTable on the exact prepared layout. Its provenance
    is retained (no inference of physical completeness). Evaluate only within
    table support, incl. vacuum. Positive abundances required for included
    elements (omit absent elements); H=1. All ions in each included element
    must have explicit coefficients. Temperature unchanged. The source must
    already be binned on the exact prepared spectral edges.
    
    Start each shell transparent, solve the accepted native local equilibrium,
    then damp opacity until the *undamped* candidate passes independent
    stationarity using its own mean radiation. Final native whole-grid march
    rechecks stationarity, charge and primary absorption. No partial results,
    hidden floors, fallback or guarantee of uniqueness/convergence for all inputs.
    Native output cap excludes Python work arrays.
    """
    if assume_single_ionization is not True:
        raise ValueError("explicitly opt in to adjacent-only primary ionization")
    if not isinstance(prepared, PreparedIonicOpacity) or not isinstance(shells, SphericalShellGrid) or not isinstance(source, GroupedSED):
        raise TypeError("expected prepared opacity, spherical grid and grouped source")
    if not isinstance(rates, ElectronRateTable) or rates.layout != prepared.layout:
        raise ValueError("rate table must match prepared ion layout")
    if not np.array_equal(source.grid.edges_eV, prepared.grid.edges_eV):
        raise ValueError("source spectral edges must exactly match prepared grid")
    grid = SphericalShellGrid(shells.faces_cm)
    source = GroupedSED(EnergyGrid(source.grid.edges_eV), source.luminosity_erg_s, source.photon_rate_s)
    layout=prepared.layout; n=grid.nshells; ni=layout.nstages; ng=source.photon_rate_s.size
    t=_array(temperature_K,1,"temperature"); nh=_array(hydrogen_density_cm3,1,"hydrogen density")
    a=_array(abundance_per_H,1,"abundances")
    if t.shape!=(n,) or nh.shape!=(n,) or a.shape!=(len(layout.atomic_numbers),) or np.any(t<=0) or np.any(nh<0) or np.any(a<=0) or a[0]!=1:
        raise ValueError("invalid shell data or composition; positive included abundances and H=1 required")
    if isinstance(tolerance,(bool,np.bool_)) or not np.isfinite(tolerance) or not 1e-10<=tolerance<=1e-6:
        raise ValueError("invalid tolerance")
    if isinstance(damping,(bool,np.bool_)) or not np.isfinite(damping) or not 0<damping<=1:
        raise ValueError("invalid damping")
    nit=_integer(max_iterations,"max_iterations",1,10000)
    threads=_integer(threads,"threads",1,1024)
    cap=_integer(max_output_bytes,"max_output_bytes",0,2**63-1)
    if 8*(6*ng+2*n+n*ng+2*((n+1)*ng+2*n*ng))>cap:
        raise ValueError("native radial outputs exceed max_output_bytes")
    C,A=rates.evaluate_balance(t); sigma=prepared.sigma_cm2
    lower=np.array([k for lo,hi in zip(layout.offsets[:-1],layout.offsets[1:]) for k in range(lo,hi-1)])
    upper=lower+1
    abundance=np.repeat(a,np.diff(layout.offsets))
    charge=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers])*abundance
    if not np.isfinite(C).all() or not np.isfinite(A).all():
        raise ValueError("nonrepresentable electron rates")
    f=np.full((n,ni),np.nan); ne=np.zeros(n); k=np.zeros((n,ng)); it=np.zeros(n,int)
    valid=nh>0; q=source.photon_rate_s.copy(); L=source.luminosity_erg_s.copy()
    def density(i,row):
        d=(nh[i]*abundance)*row
        if not np.isfinite(d).all() or np.any((row>0)&(d==0)):
            raise ValueError("unrepresentable ionic density")
        return d
    def opacity(i,row):
        d=density(i,row); species=d[:,None]*sigma
        if not np.isfinite(species).all() or np.any((d[:,None]>0)&(sigma>0)&(species==0)):
            raise ValueError("unrepresentable species opacity")
        total=species.sum(axis=0)
        if not np.isfinite(total).all(): raise ValueError("nonrepresentable opacity")
        return total
    def gamma(i,op,incident):
        tau=op*grid.widths_cm[i]
        if not np.isfinite(tau).all() or np.any((op>0)&(tau==0)):
            raise ValueError("unrepresentable optical depth")
        phi=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
        flux=(incident*phi)*(grid.widths_cm[i]/grid.volumes_cm3[i])
        return from_flux(flux,incident)
    def from_flux(flux,incident):
        terms=sigma*flux
        if not np.isfinite(terms).all() or np.any((sigma>0)&(incident>0)&(terms==0)):
            raise ValueError("unrepresentable positive photo rate")
        total=terms.sum(axis=1)
        if not np.isfinite(total).all(): raise ValueError("nonrepresentable total photo rate")
        return total
    def balance(i,row,e,g):
        # Normalize each adjacent pair, not the dominant population of the element.
        coll=e*C[i,lower]; d=e*A[i,upper]
        if e>0 and (np.any((C[i,lower]>0)&(coll==0)) or np.any(d==0)):
            raise ValueError("unrepresentable electron transition rate")
        u=g[lower]+coll
        if not np.isfinite(u).all() or not np.isfinite(d).all():
            raise ValueError("unrepresentable transition rate")
        if e==0 and not np.any(g): # test conventional dark branch even at zero electrons
            u=C[i,lower]; d=A[i,upper]
        scale=np.maximum(u,d)
        up=row[lower]*np.divide(u,scale,out=np.zeros_like(u),where=scale>0)
        dn=row[upper]*np.divide(d,scale,out=np.zeros_like(d),where=scale>0)
        if np.any((row[lower]>0)&(u>0)&(up==0)) or np.any((row[upper]>0)&(d>0)&(dn==0)):
            raise ValueError("unrepresentable transition balance")
        denom=np.maximum(up,dn)
        res=np.divide(up-dn,denom,out=np.zeros_like(up),where=denom>0)
        en=nh[i]*np.sum(row*charge)
        ce=abs(en-e)/max(en,e) if max(en,e)>0 else 0.
        if not np.isfinite(ce) or not np.isfinite(res).all(): raise ValueError("invalid balance")
        return res,ce
    for i in range(n):
        if valid[i]:
            guess=np.zeros(ng)
            for j in range(1,nit+1):
                g=gamma(i,guess,q)
                eq=solve_equilibrium(layout,t[i:i+1],nh[i:i+1],a,C[i],A[i],
                    photoionization_s=g,tolerance=1e-13,threads=threads,library=library)
                row=eq.state.fractions[0]; e=eq.electron_density_cm3[0]
                op=opacity(i,row)
                res,ce=balance(i,row,e,gamma(i,op,q))
                if max(np.max(np.abs(res)),ce)<=tolerance*.01:
                    f[i]=row;ne[i]=e;k[i]=op;it[i]=j;break
                guess=(1-damping)*guess+damping*op
            else:
                raise ValueError(f"coupled adjacent balance did not converge at shell {i}")
        tr=transport_moments_native(SphericalShellGrid(grid.faces_cm[i:i+2]),k[i:i+1],q,L,
                                    threads=threads,full=False,max_output_bytes=cap,library=library)
        q=tr.photon.escaped; L=tr.energy.escaped
    rad=transport_moments_native(grid,k,source.photon_rate_s,source.luminosity_erg_s,
                                 threads=threads,max_output_bytes=cap,library=library)
    if any(np.max(np.abs(m.closure))>1e-12 for m in (rad.photon,rad.energy)):
        raise ValueError("direct moment closure failure")
    g=np.empty((n,ni)); absorbed=np.zeros((n,ni)); res=np.full((n,ni),np.nan); ce=np.full(n,np.nan)
    for i in range(n):
        flux=rad.photon.mean_flux[i]
        g[i]=from_flux(flux,rad.photon.face[i])
        if not valid[i]: continue
        res[i,lower],ce[i]=balance(i,f[i],ne[i],g[i])
        if max(np.max(np.abs(res[i,lower])),ce[i])>tolerance:
            raise ValueError(f"final adjacent balance failure at shell {i}")
        # Independent density * sigma * mean flux * volume species ledger.
        part=(density(i,f[i])[:,None]*(sigma*flux))*grid.volumes_cm3[i]
        total=part.sum(axis=0); actual=rad.photon.absorbed[i]
        err=np.divide(np.abs(total-actual),np.maximum(total,actual),out=np.zeros_like(total),where=np.maximum(total,actual)>0)
        if not np.isfinite(part).all() or not np.isfinite(err).all() or np.any(err>1e-10):
            raise ValueError(f"primary photon partition fails at shell {i}")
        absorbed[i]=part.sum(axis=1)
        if not np.isfinite(absorbed[i]).all(): raise ValueError("nonrepresentable absorbed photon rate")
    for arr in (valid,f,ne,k,g,absorbed,res,ce,it): arr.setflags(write=False)
    return MultiElementRadialResult(layout,t,nh,a,valid,f,ne,k,g,absorbed,res,ce,it,rad,
        prepared.model,prepared.source_sha256,rates.provenance)
