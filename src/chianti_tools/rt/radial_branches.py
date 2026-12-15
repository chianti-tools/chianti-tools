"""M12.7c fixed-T causal radial coupling of resolved branches and FS10 feedback.

Existing M12.4/M12.6 atomic/deposition models are reused unchanged.
The direct radiation field is not coupled to diffuse or fluorescent emission.
Heat is deposition power, not net thermal equilibrium.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np
from .radial_energy import PreparedRadialEnergy, RadialEnergyResult, _TABLE2
from .radial_native import transport_moments_native, NativeRadialResult, _integer
from .radial_transport import SphericalShellGrid
from .state import PlasmaState, RadiationField, _array
from .energy import EnergyGrid, GroupedSED
from .electron_rates import ElectronRateTable
from .spectral import PhotoCrossSections
from .auger import AugerProbabilities
from .coupled import solve_coupled_equilibrium, reaction_residual, audit_auger_coverage
from .equilibrium import solve_equilibrium
from .fs10 import ION_EV
from .sed import EV_ERG

class PreparedBranchRadial:
    """Bind branch and deposition kernels to the identical prepared opacity.

    Use PreparedRadialEnergy(mode='fs10' or 'detailed', model='subshell').
    The accepted missing Auger policy ('single') is an approximation and
    must be explicitly acknowledged. Detailed requires the frozen IP file.
    """
    def __init__(self, atomic_root, energy, *, allow_missing_auger_single=False):
        if allow_missing_auger_single is not True:
            raise ValueError("explicitly acknowledge missing Auger single-ionization policy")
        if not isinstance(energy,PreparedRadialEnergy) or energy.mode not in ('fs10','detailed') or energy.bands is None:
            raise ValueError("require prepared FS10 or detailed subshell energy")
        root=Path(atomic_root);data=PhotoCrossSections(root);ap=AugerProbabilities(root/'auger/table2')
        if ap.sha256!=_TABLE2 or tuple(sorted(data.source_sha256.items()))!=energy.opacity.source_sha256:
            raise ValueError("unqualified branching atomic identity")
        # The detailed model already owns exactly the corresponding branches.
        branches=(energy.bands.kinetic.relaxation.branches if energy.mode=='detailed'
                  else ap.kernels(data,energy.opacity.layout,energy.grid,missing='single',library=energy.library))
        if branches.auger_sha256!=ap.sha256 or branches.layout!=energy.opacity.layout or not np.array_equal(branches.base.grid.edges_eV,energy.grid.edges_eV) or not np.array_equal(branches.base.sigma_cm2,energy.opacity.sigma_cm2):
            raise ValueError("branch and transport kernels mismatch")
        if energy.mode=='fs10':
            # The local feedback API requires exact same base object. Reuse
            # the same immutable cross sections and reconstruct branch metadata.
            from .auger import PhotoTransitionKernels
            branches=PhotoTransitionKernels(energy.bands.base,branches.adjacent_sigma_cm2,
                   branches.upward_jumps,branches.jump_sigma_cm2,branches.missing_shells,branches.auger_sha256)
        if energy.bands.base is not branches.base:raise ValueError("deposition and branches differ")
        self.energy=energy;self.branches=branches;self.data=data;self.probabilities=ap
    @property
    def grid(self):return self.energy.grid
    @property
    def layout(self):return self.branches.layout

@dataclass(frozen=True)
class BranchRadialResult:
    state: PlasmaState  # vacuum internal placeholders: use valid_plasma mask
    valid_plasma: np.ndarray
    fractions: np.ndarray  # public masked vacuum NaN
    electron_density_cm3: np.ndarray
    opacity_cm1: np.ndarray
    adjacent_photoionization_s: np.ndarray
    upward_jumps: tuple
    jump_photoionization_s: np.ndarray
    secondary_ionization_s: np.ndarray  # applied feedback, zero if disabled
    secondary_model_ionization_s: np.ndarray  # diagnostic model even if feedback disabled
    stationarity_residual: np.ndarray
    relative_charge_error: np.ndarray
    charge_event_budget_error: np.ndarray
    outer_iterations: np.ndarray
    inner_iterations: np.ndarray
    radiation: NativeRadialResult
    energy: RadialEnergyResult # evaluated on final converged state
    single_events_s: np.ndarray
    multi_events_s: np.ndarray
    additional_primary_electrons_s: np.ndarray
    missing_branch_events_s: np.ndarray
    secondary_events_s: np.ndarray # H I, He I, He II, actual applied
    branch_photon_closure: np.ndarray
    native_reference_energy_error: float
    native_reference_photon_error: float
    native_deposition_error: float
    rate_provenance: str
    feedback_enabled: bool
    mode: str
    omitted_channels: tuple=("charge_exchange","diffuse_recombination_radiation","fluorescence_retransport","scattering","thermal_balance")

def _relative(a,b):
    scale=np.maximum(abs(a),abs(b))
    return np.divide(abs(a-b),scale,out=np.zeros_like(scale),where=scale>0)

def solve_branch_radial(prepared,shells,source,temperature_K,hydrogen_density_cm3,
                         abundance_per_H,rates,*,enable_secondary=True,tolerance=1e-8,
                         damping=.5,max_iterations=512,feedback_damping=.5,
                         feedback_maxiter=512,threads=1,max_output_bytes=512*1024**2,library=None):
    """Solve opacity + branches + secondary feedback causally at fixed T.

    Iterate on shell opacity, with accepted local nonlinear feedback solved
    to a tighter tolerance per trial. Test stationarity on the candidate's
    own opacity and independently on the final native radiation field.
    All inputs must be on the *identical* prepared spectral and rate grids.
    enable_secondary=False gives a branch-only control; its diagnostic energy
    ledger still evaluates deposition but those secondary rates do not enter
    equilibrium. Reject nonconvergence, no partial results or invented floors.
    Native cap covers native transport outputs, not total process memory.
    """
    if not isinstance(prepared,PreparedBranchRadial) or not isinstance(shells,SphericalShellGrid) or not isinstance(source,GroupedSED):
        raise TypeError("expected PreparedBranchRadial, spherical shells and grouped source")
    layout=prepared.layout;branches=prepared.branches;energy=prepared.energy;bands=energy.bands
    if not isinstance(rates,ElectronRateTable) or rates.layout!=layout:raise ValueError("rate layout mismatch")
    if not np.array_equal(source.grid.edges_eV,prepared.grid.edges_eV):raise ValueError("source spectral edges must match exactly")
    if not isinstance(enable_secondary,bool):raise ValueError("enable_secondary must be boolean")
    if isinstance(tolerance,(bool,np.bool_)) or not np.isfinite(tolerance) or not 1e-8<=tolerance<=1e-6:raise ValueError("invalid tolerance")
    for v in (damping,feedback_damping):
        if isinstance(v,(bool,np.bool_)) or not np.isfinite(v) or not 0<v<=1:raise ValueError("invalid damping")
    nit=_integer(max_iterations,"max_iterations",1,10000)
    fit=_integer(feedback_maxiter,"feedback_maxiter",1,10000)
    threads=_integer(threads,"threads",1,1024);cap=_integer(max_output_bytes,"max_output_bytes",0,2**63-1)
    grid=SphericalShellGrid(shells.faces_cm);source=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
    n=grid.nshells;ni=layout.nstages;ng=len(source.photon_rate_s);nj=len(branches.upward_jumps)
    T=_array(temperature_K,1,"temperature");nh=_array(hydrogen_density_cm3,1,"hydrogen density");a=_array(abundance_per_H,1,"abundance")
    if T.shape!=(n,) or nh.shape!=(n,) or a.shape!=(len(layout.atomic_numbers),) or np.any(T<=0) or np.any(nh<0) or np.any(a<=0) or a[0]!=1:
        raise ValueError("invalid shell inputs; positive included abundances with H=1 required")
    if 8*(6*ng+2*n+n*ng+2*((n+1)*ng+2*n*ng))>cap:raise ValueError("native radial outputs exceed max_output_bytes")
    lib=library if library is not None else energy.library
    C,A=rates.evaluate_balance(T);sig=energy.opacity.sigma_cm2
    if not np.isfinite(C).all() or not np.isfinite(A).all():raise ValueError("nonrepresentable rates")
    av=np.repeat(a,np.diff(layout.offsets));charge=np.concatenate([np.arange(z+1) for z in layout.atomic_numbers])
    origin=np.array([layout.stage_index(z,q) for z,q,u in branches.upward_jumps],dtype=int)
    multiplicity=np.array([u-q for z,q,u in branches.upward_jumps],dtype=int)
    valid=nh>0;f=np.zeros((n,ni));f[:,list(layout.offsets[:-1])]=1
    ne=np.zeros(n);k=np.zeros((n,ng));it=np.zeros(n,int);inner=np.zeros(n,int)
    Q=source.photon_rate_s.copy();L=source.luminosity_erg_s.copy()
    def field(i,op,q,l):
        tau=op*grid.widths_cm[i]
        if not np.isfinite(tau).all() or np.any((op>0)&(tau==0)):raise ValueError("unrepresentable optical depth")
        phi=np.divide(-np.expm1(-tau),tau,out=np.ones_like(tau),where=tau>0)
        factor=grid.widths_cm[i]/grid.volumes_cm3[i]
        p=(q*phi)*factor; e=(l*phi)*factor
        # Reject underflow that changes a supported populated radiation group.
        if np.any((q>0)&((p==0)|(e==0))) or np.any((q==0)!=(l==0)):raise ValueError("unrepresentable radiation moments")
        return RadiationField(prepared.grid.edges_eV,p[None,:],e[None,:])
    def opacity(i,row):
        den=(nh[i]*av)*row; terms=den[:,None]*sig
        if not np.isfinite(terms).all() or np.any((row>0)&(den==0)) or np.any((den[:,None]>0)&(sig>0)&(terms==0)):
            raise ValueError("unrepresentable ionic opacity")
        result=terms.sum(axis=0)
        if not np.isfinite(result).all():raise ValueError("nonrepresentable opacity")
        return result
    def diagnose(i,s,e,rf):
        g,j=branches.rates(rf,threads=threads,library=lib)
        model=bands.feedback(s,bands.rates(rf)).frequencies_s if enable_secondary else np.zeros_like(g)
        actual=g+model
        res=reaction_residual(s,np.array([e]),C[i:i+1],A[i:i+1],actual,branches.upward_jumps,j,(),None)[0]
        predicted=nh[i]*np.sum(s.fractions[0]*av*charge)
        ce=abs(predicted-e)/max(predicted,e) if max(predicted,e)>0 else 0.
        return res,ce
    for i in range(n):
        if valid[i]:
            guess=np.zeros(ng)
            for step in range(1,nit+1):
                rf=field(i,guess,Q,L)
                if enable_secondary:
                    eq=solve_coupled_equilibrium(rates,T[i:i+1],nh[i:i+1],a,branches,rf,
                        primary_bands=bands,deposition=bands.deposition,tolerance=tolerance*.01,
                        feedback_damping=feedback_damping,feedback_maxiter=fit,threads=threads,library=lib)
                    state=eq.equilibrium.state;e=eq.equilibrium.electron_density_cm3[0];ni_step=eq.feedback_iterations
                else:
                    g,j=branches.rates(rf,threads=threads,library=lib)
                    eq=solve_equilibrium(layout,T[i:i+1],nh[i:i+1],a,C[i],A[i],photoionization_s=g,
                        upward_jumps=branches.upward_jumps,jump_rates_s=j if nj else None,
                        tolerance=1e-13,threads=threads,library=lib)
                    state=eq.state;e=eq.electron_density_cm3[0];ni_step=1
                op=opacity(i,state.fractions[0])
                res,ce=diagnose(i,state,e,field(i,op,Q,L))
                if max(res,ce)<=tolerance*.1:
                    f[i]=state.fractions[0];ne[i]=e;k[i]=op;it[i]=step;inner[i]=ni_step;break
                guess=(1-damping)*guess+damping*op
            else:raise ValueError(f"coupled branch opacity did not converge at shell {i}")
        tr=transport_moments_native(SphericalShellGrid(grid.faces_cm[i:i+2]),k[i:i+1],Q,L,
                 threads=threads,full=False,max_output_bytes=cap,library=lib)
        Q=tr.photon.escaped;L=tr.energy.escaped
    rad=transport_moments_native(grid,k,source.photon_rate_s,source.luminosity_erg_s,
              threads=threads,max_output_bytes=cap,library=lib)
    if any(np.max(abs(m.closure))>1e-12 for m in (rad.photon,rad.energy)):raise ValueError("native moment closure failure")
    s=PlasmaState(layout,T,nh,a,f)
    # Existing accepted reference energy ledger, using final populations.
    led=energy.evaluate(grid,s,source,threads=threads,batch_cells=1)
    ep=float(np.max(_relative(led.absorbed_group_erg_s,rad.energy.absorbed)))
    pp=float(np.max(_relative(led.primary.radial.photons.absorbed_photon_rate_s,rad.photon.absorbed)))
    if max(ep,pp)>1e-10:raise ValueError("native/reference absorbed moment mismatch")
    g=np.zeros((n,ni));j=np.zeros((n,nj));sec_model=np.zeros_like(g);sec=np.zeros_like(g)
    residual=np.full(n,np.nan);ce=np.full(n,np.nan);budget=np.full((n,len(a)),np.nan)
    single=np.zeros(n);multi=np.zeros(n);extra=np.zeros(n);missing=np.zeros(n);se=np.zeros((n,3));bc=np.zeros(n)
    dep_error=0.
    for i in range(n):
        rf=RadiationField(prepared.grid.edges_eV,rad.photon.mean_flux[i:i+1],rad.energy.mean_flux[i:i+1])
        g[i:i+1],j[i:i+1]=branches.rates(rf,threads=threads,library=lib)
        if not valid[i]:continue
        ss=PlasmaState(layout,T[i:i+1],nh[i:i+1],a,f[i:i+1])
        if np.any((rad.photon.face[i]>0)&((rf.photon_intensity_cm2_s[0]==0)|(rf.energy_intensity_erg_cm2_s[0]==0))):
            raise ValueError("unrepresentable final radiation moments")
        fb=bands.feedback(ss,bands.rates(rf));sec_model[i]=fb.frequencies_s[0]
        v=grid.volumes_cm3[i]
        kinetic=float(fb.band_power_erg_cm3_s.sum()*v)
        expected_kinetic=float(led.primary_kinetic_species_erg_s[i].sum()+led.auger_kinetic_erg_s[i])
        actual=np.array([kinetic,fb.heat_power[0]*v,fb.hydrogen_ionization_power[0]*v,
            fb.helium_ionization_power[0]*v,fb.helium_ii_ionization_power[0]*v,
            fb.excitation_power[0]*v,fb.lya_power[0]*v,fb.unresolved_power[0]*v])
        reference=np.r_[expected_kinetic,led.heat_erg_s[i],led.secondary_ionization_erg_s[i],
                        led.excitation_erg_s[i],led.lya_erg_s[i],led.unresolved_electron_erg_s[i]]
        scale=max(kinetic,expected_kinetic)
        error=float(np.max(abs(actual-reference))/scale) if scale>0 else 0.
        if not np.isfinite(error) or error>1e-10 or (scale==0 and np.any(actual!=reference)):
            raise ValueError("native/reference electron deposition mismatch")
        dep_error=max(dep_error,error)
        if enable_secondary:sec[i]=sec_model[i]
        residual[i]=reaction_residual(ss,ne[i:i+1],C[i:i+1],A[i:i+1],g[i:i+1]+sec[i:i+1],
                               branches.upward_jumps,j[i:i+1],(),None)[0]
        den=nh[i]*av*f[i];pred=float(np.sum(den*charge));ce[i]=abs(pred-ne[i])/max(pred,ne[i]) if max(pred,ne[i])>0 else 0.
        if max(residual[i],ce[i])>tolerance:raise ValueError("final branch/feedback stationarity failed")
        v=grid.volumes_cm3[i];aud=audit_auger_coverage(prepared.data,prepared.probabilities,branches,rf,ss,threads=threads,library=lib)
        single[i]=aud['single_events_cm3_s'][0]*v;multi[i]=aud['multiple_events_cm3_s'][0]*v
        extra[i]=aud['additional_electrons_cm3_s'][0]*v;missing[i]=aud['missing_channel_absorption_cm3_s'][0]*v
        bc[i]=_relative(single[i]+multi[i],rad.photon.absorbed[i].sum())
        # Cross-check applied secondary frequencies against energy cost;
        # in branch-only control the model ledger is diagnostic, not applied.
        targets=[layout.stage_index(1,0)]
        if 2 in layout.atomic_numbers:targets.extend([layout.stage_index(2,0),layout.stage_index(2,1)])
        for col,idx in enumerate(targets):se[i,col]=den[idx]*sec[i,idx]*v
        if enable_secondary and np.max(_relative(se[i]*ION_EV*EV_ERG,led.secondary_ionization_erg_s[i]))>1e-10:
            raise ValueError("secondary event/energy ledger mismatch")
        for el,(lo,hi) in enumerate(zip(layout.offsets[:-1],layout.offsets[1:])):
            up=np.sum(den[lo:hi]*(ne[i]*C[i,lo:hi]+g[i,lo:hi]+sec[i,lo:hi]))
            mask=(origin>=lo)&(origin<hi);up+=np.sum(den[origin[mask]]*j[i,mask]*multiplicity[mask])
            down=np.sum(den[lo:hi]*ne[i]*A[i,lo:hi])
            budget[i,el]=_relative(up,down)
        if bc[i]>1e-10 or np.max(budget[i])>tolerance*10:raise ValueError("branch photon or element electron budget failed")
    if not all(np.isfinite(x).all() for x in (g,j,sec,sec_model,single,multi,extra,missing,se,bc)):raise ValueError("unrepresentable branch ledgers")
    if np.any(missing>(single+multi)*(1+1e-10)):raise ValueError("missing branch events exceed total")
    masked=f.copy();masked[~valid]=np.nan
    for arr in (valid,masked,ne,k,g,j,sec,sec_model,residual,ce,budget,it,inner,single,multi,extra,missing,se,bc):arr.setflags(write=False)
    return BranchRadialResult(s,valid,masked,ne,k,g,branches.upward_jumps,j,sec,sec_model,residual,ce,budget,it,inner,rad,led,
                              single,multi,extra,missing,se,bc,ep,pp,dep_error,rates.provenance,enable_secondary,energy.mode)
