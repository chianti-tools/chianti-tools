"""Fixed-hydro-T native-leaf PIE with factorized common unattenuated SED.

No thermal balance, attenuation, evolving hydro, density floors or interpolation
of the populations. Only the electron coefficients are interpolated in T.
"""
from dataclasses import dataclass
import hashlib
import math
from pathlib import Path
import numpy as np
from .bhw_prepare import require, digest
from .state import RadiationField, PlasmaState
from .equilibrium import solve_equilibrium
from .coupled import reaction_residual
from .fs10 import ION_EV
from .sed import EV_ERG
from .spectral import PhotoCrossSections, MAX_ENERGY_EV, _native, _fit
from .energy import EnergyGrid
from .radial_energy import PreparedRadialEnergy
from .radial_branches import PreparedBranchRadial

RATE_OUTSIDE = 16
TOL = 1e-9

@dataclass(frozen=True)
class FactorizedRadiation:
    layout: object
    adjacent: np.ndarray
    jumps: tuple
    jump: np.ndarray
    channels: np.ndarray  # (x, stage, ionizing channel), unit dilution
    deposition: object
    missing_absorption: np.ndarray
    total_absorption: np.ndarray
    provenance: dict

    def rates(self, dilution):
        d=np.asarray(dilution,float)
        require(d.ndim==1 and np.all(np.isfinite(d)&(d>0)), 'positive finite dilution required')
        return d[:,None]*self.adjacent, d[:,None]*self.jump

    def secondary(self,state,dilution):
        """Same FS10 target correction as accepted detailed solver, no cell-stage-x tensor."""
        require(state.layout==self.layout,'radiation layout mismatch')
        a=np.repeat(state.abundance_per_H,np.diff(self.layout.offsets))
        n=state.fractions*a  # per H; cancels in target correction
        x=state.fractions[:,1]
        nominal,xx=self.deposition.interpolate_nodes(
            np.einsum('cs,xsk->cxk',n,self.channels,optimize=True),x)
        nominal*=np.asarray(dilution)[:,None]
        freq=np.zeros_like(n); y=self.deposition.reference_helium_per_H
        targets=[(0,1-xx)]
        if 2 in self.layout.atomic_numbers:
            targets.extend([(self.layout.stage_index(2,0),y*(1-xx)),
                            (self.layout.stage_index(2,1),y*xx)])
        for k,(j,ref) in enumerate(targets):
            den=np.maximum(n[:,j],ref)*ION_EV[k]*EV_ERG
            freq[:,j]=np.divide(nominal[:,k],den,out=np.zeros(len(n)),where=(den>0)&(n[:,j]>0))
        require(np.isfinite(freq).all() and np.all(freq>=0),'invalid factorized secondary rate')
        return freq

    def missing_fraction(self,state):
        n=state.fractions*np.repeat(state.abundance_per_H,np.diff(self.layout.offsets))
        total=n@self.total_absorption
        missing=n@self.missing_absorption
        require(np.all(missing<=total*(1+2e-12)), 'missing Auger absorption exceeds total')
        return np.divide(missing,total,out=np.zeros(len(n)),where=total>0)


def prepare_radiation(agn,layout,atomic_root,chianti_root,library,ngroups):
    """Use the supported V95 range, not an extension to the hard SED tail."""
    data=PhotoCrossSections(atomic_root)
    lo=max(float(agn.sed.energy_eV[0]),float(data.thresholds(layout,model='subshell').min()))
    hi=min(float(agn.sed.energy_eV[-1]),MAX_ENERGY_EV)
    grid=EnergyGrid.logarithmic(lo,hi,ngroups,thresholds_eV=agn.normalization_band_eV)
    energy=PreparedRadialEnergy(atomic_root,layout,grid,mode='detailed',model='subshell',
                               chianti_root=chianti_root,library=library)
    p=PreparedBranchRadial(atomic_root,energy,allow_missing_auger_single=True)
    b=p.branches; g=p.grid.bin(agn.sed)
    field=RadiationField(p.grid.edges_eV,g.photon_rate_s[None,:],g.luminosity_erg_s[None,:])
    adj,jump=b.rates(field,threads=1,library=library)
    rates=energy.bands.rates(field)
    channels=(rates.primary.channel_power+rates.auger.channel_power)[0,:,:,:3].copy()
    # Exact same missing-shell weights as the accepted coverage audit.
    nodes=np.sqrt(p.grid.edges_eV[:-1])*np.sqrt(p.grid.edges_eV[1:])
    missing=np.zeros(layout.nstages); lib=_native(library)
    for z,q,n,l,shell in b.missing_shells:
        coeff=next(v for nn,ll,v in data._partial[z,q] if (nn,ll)==(n,l))
        weight=dict(p.probabilities._shells(n,l))[shell]
        missing[layout.stage_index(z,q)]+=weight*float(g.photon_rate_s@_fit(lib,nodes,coeff,95,l))
    total=b.base.sigma_cm2@g.photon_rate_s
    reconstructed=adj[0].copy()
    for i,(z,q,_) in enumerate(b.upward_jumps):reconstructed[layout.stage_index(z,q)]+=jump[0,i]
    require(np.allclose(reconstructed,total,rtol=2e-12,atol=0),'factorized absorption/event closure')
    spec=agn.sed; L=spec.ionizing_luminosity(lo,hi); Q=spec.photon_rate(lo,hi)
    require(math.isclose(math.fsum(g.luminosity_erg_s),L,rel_tol=2e-11) and
            math.isclose(math.fsum(g.photon_rate_s),Q,rel_tol=2e-11),'supported group moment closure')
    provenance=dict(energy=dict(energy.provenance),groups=len(g.photon_rate_s),nominal_groups=ngroups,
        band_eV=[lo,hi],L_supported=L,Q_supported=Q,
        L_below_threshold=spec.ionizing_luminosity(spec.energy_eV[0],lo),
        Q_below_threshold=spec.photon_rate(spec.energy_eV[0],lo),
        L_above_cap=spec.ionizing_luminosity(hi,spec.energy_eV[-1]),
        Q_above_cap=spec.photon_rate(hi,spec.energy_eV[-1]),
        missing_shells=[list(x) for x in b.missing_shells],
        outside_spectral_policy='no rates above 100 keV; lower band has no supported shell threshold',
        missing_branch_policy='single (accepted approximation)',
        secondary_policy=dict(ionized_outside=energy.bands.deposition.ionized_outside,
              high_energy=energy.bands.deposition.high_energy,
              x_nodes=energy.bands.deposition.ionized_fraction.tolist(),
              electron_energy_range_eV=energy.bands.deposition.energy_eV[[0,-1]].tolist(),
              target_reference_helium_per_H=energy.bands.deposition.reference_helium_per_H))
    return FactorizedRadiation(layout,adj[0],b.upward_jumps,jump[0],channels,energy.bands.deposition,
                                missing,total,provenance),b,energy.bands,field


def rate_domain(root,layout,lo=1e4,hi=1e8):
    """Intersect the provisional hydro window with every available TR table.
    No substitution of RR+DR outside a present total-rate table.
    """
    from .electron_rates import _SYMBOLS,_records,_numbers
    limits=[]
    for z in layout.atomic_numbers:
        for q in range(1,z+1):
            name=f'{_SYMBOLS[z]}_{q+1}'
            p=Path(root)/_SYMBOLS[z]/name/(name+'.trparams')
            if p.is_file():
                lines=_records(p); v=np.asarray([_numbers(x) for x in lines[1:]])
                require(v.shape==(int(lines[0]),2) and len(v)>=2 and np.all(v>0) and
                        np.all(np.diff(v[:,0])>0),'invalid TR coverage')
                t0,t1=map(float,v[[0,-1],0]); lo=max(lo,t0);hi=min(hi,t1)
                limits.append(dict(Z=z,q=q,lo=t0,hi=t1))
    require(lo<hi,'no common supported rate interval')
    return float(lo),float(hi),limits


def scope_flags(old,t,lo,hi):
    flags=np.asarray(old,dtype=np.uint8).copy()
    require(not np.any(flags&~np.uint8(15)),'unexpected G flag')
    t=np.asarray(t,float)
    require(t.shape==flags.shape and np.all(np.isfinite(t)&(t>0)),'invalid hydro temperature')
    flags[(flags==0)&((t<lo)|(t>hi))]|=RATE_OUTSIDE
    return flags


@dataclass
class PopulationResult:
    fractions: np.ndarray
    electron_density: np.ndarray
    stationarity: np.ndarray
    charge_error: np.ndarray
    feedback_error: np.ndarray
    steps: np.ndarray
    missing_auger_fraction: np.ndarray
    cx_outside: int
    cx_invalid: int


def solve_batch(table,t,nh,abund,dilution,rad,cx,*,threads=1,library=None,maxiter=100):
    """Direct stationary solve, per-cell active-set feedback iteration.
    Accepted native CX closure; secondary rates contracted over common shape.
    Unsupported coefficients and nonconvergence raise, never fabricate fractions.
    """
    t=np.asarray(t,float);nh=np.asarray(nh,float);dilution=np.asarray(dilution,float)
    abund=np.asarray(abund,float); lay=table.layout
    require(lay==rad.layout and t.shape==nh.shape==dilution.shape and t.ndim==1 and len(t)>0 and
            np.all(np.isfinite(nh)&(nh>0)), 'batch dimensions or density')
    c,a=table.evaluate_balance(t);g,j=rad.rates(dilution)
    if cx is None:
        keys=();k=None;outside=invalid=0
    else:
        keys,k,_,di=cx.evaluate(lay,t,outside='zero',invalid='zero',return_diagnostics=True)
        outside=int(np.count_nonzero(~di['within_fit_range']));invalid=int(np.count_nonzero(di['invalid_fit']))
        if not keys:k=None
    n=len(t); f=np.empty_like(g);ne=np.empty(n);res=np.empty(n);err=np.empty(n);re=np.empty(n)
    steps=np.zeros(n,np.int32); current=np.zeros_like(g);active=np.arange(n)
    for step in range(1,maxiter+1):
        ix=active
        sol=solve_equilibrium(lay,t[ix],nh[ix],abund,c[ix],a[ix],photoionization_s=g[ix],
               upward_jumps=rad.jumps,jump_rates_s=j[ix] if rad.jumps else None,
               charge_exchange_reactions=keys,charge_exchange_cm3_s=k[ix] if keys else None,
               secondary_ionization_s=current[ix],tolerance=1e-11,threads=threads,library=library)
        actual=rad.secondary(sol.state,dilution[ix])
        stat=reaction_residual(sol.state,sol.electron_density_cm3,c[ix],a[ix],g[ix]+actual,
                              rad.jumps,j[ix],keys,k[ix] if keys else None)
        scale=g[ix]+sol.electron_density_cm3[:,None]*c[ix]+np.maximum(current[ix],actual)
        rate=np.divide(np.abs(actual-current[ix]),scale,out=np.zeros_like(scale),where=scale>0).max(axis=1)
        require(np.array_equal(sol.state.temperature_K,t[ix]) and sol.state.temperature_origin=='hydro',
                'hydro temperature changed')
        charge=sol.relative_charge_error
        good=(stat<=TOL)&(rate<=TOL)&(charge<=2e-10)
        done=ix[good];f[done]=sol.state.fractions[good];ne[done]=sol.electron_density_cm3[good]
        res[done]=stat[good];re[done]=rate[good];err[done]=charge[good];steps[done]=step
        active=ix[~good]
        if not len(active):break
        current[active]=.5*current[active]+.5*actual[~good]
    require(not len(active),f'PIE feedback did not converge: {len(active)} cells; first batch index {active[0] if len(active) else -1}')
    state=PlasmaState(lay,t,nh,abund,f,temperature_origin='hydro')
    require(np.all(ne>0) and np.isfinite(ne).all(),'invalid electron density')
    return PopulationResult(f,ne,res,err,re,steps,rad.missing_fraction(state),outside,invalid)


def compare_populations(a,b,layout):
    f,g=a.fractions,b.fractions
    tv=max(float(np.max(np.abs(f[:,l:u]-g[:,l:u]).sum(axis=1)*.5)) for l,u in zip(layout.offsets[:-1],layout.offsets[1:]))
    ne=float(np.max(np.abs(a.electron_density/b.electron_density-1)))
    return dict(max_element_TV=tv,max_relative_ne=ne)


def write_population_chunk(path, start, flags, t, nh, result, selected):
    """Row aligned sparse output; only supported rows have populations.
    Unsolved rows retain masks, never receive CIE/zero/neutral placeholders.
    """
    path=Path(path);selected=np.asarray(selected,dtype=np.int64)
    require(np.array_equal(selected,np.flatnonzero(flags==0)),'population row identity')
    require(len(result.fractions)==len(selected),'population row count')
    require(not path.exists(),"refuse overwrite population chunk")
    tmp=path.with_suffix('.tmp')
    with tmp.open('xb') as handle:
        np.savez(handle,start=np.int64(start),flags=flags,row=selected+start,
            temperature_K=t[selected],hydrogen_density_cm3=nh[selected],fractions=result.fractions,
            electron_density_cm3=result.electron_density,stationarity=result.stationarity,
            charge_error=result.charge_error,feedback_error=result.feedback_error,
            steps=result.steps,missing_auger_fraction=result.missing_auger_fraction)
    tmp.rename(path)
    return digest(path)

def empty_population(layout):
    empty=lambda:np.empty(0)
    return PopulationResult(np.empty((0,layout.nstages)),empty(),empty(),empty(),empty(),
                            np.empty(0,np.int32),empty(),0,0)
