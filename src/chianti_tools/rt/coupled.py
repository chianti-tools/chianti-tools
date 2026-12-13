"""M12.4g: fixed-temperature CX and local primary-electron feedback.

The built-in secondary closure is deliberately limited to energetic primary
photoelectrons. It is not a full electron cascade or thermal-balance model.
"""
from __future__ import annotations
from dataclasses import dataclass
import numpy as np
from .state import PlasmaState, RadiationField, _array, _integer
from .sed import EV_ERG
from .spectral import PhotoCrossSections, _native, _fit
from .auger import PhotoTransitionKernels
from .equilibrium import EquilibriumResult, solve_equilibrium
from .secondary import secondary_energy_partition


# Ionization energy convention of the existing Shull & van Steenberg fit.
_HI_ERG = 13.6 * EV_ERG
_HEI_ERG = 24.6 * EV_ERG


def _band_edges(edges):
    e = np.array(edges, dtype=float, copy=True)
    if (e.ndim != 1 or len(e) < 2 or e[0] != 0 or e[-1] != np.inf
            or not np.isfinite(e[:-1]).all() or np.any(np.diff(e) <= 0)):
        raise ValueError('electron band edges must increase from zero to infinity')
    e.setflags(write=False)
    return e


def primary_electron_thresholds(data, layout, electron_edges_eV):
    """Photon boundaries needed to resolve every shell and electron band.

    Add to the photon grid *before* grouping the SED/local radiation field.
    The terminal infinite electron-band edge is not a photon threshold.
    """
    edges = _band_edges(electron_edges_eV)
    th = data.thresholds(layout, model='subshell')
    return np.unique((th[:, None] + edges[None, :-1]).ravel())


@dataclass(frozen=True)
class PrimaryElectronBands:
    """Prepared shell-resolved group kernels, without any cell/group tensor.

    Each band stores sigma and sigma*(E_lower-I_shell) in CGS. Group cross
    sections are evaluated at geometric midpoints, as in M12.3. Photon and
    energy moments give the primary kinetic power exactly for that group
    cross-section approximation. No Auger-electron kinetic energy is inferred.
    """
    base: object
    electron_edges_eV: np.ndarray
    sigma_cm2: np.ndarray
    lower_erg_cm2: np.ndarray

    def __post_init__(self):
        e = _band_edges(self.electron_edges_eV)
        s = _array(self.sigma_cm2, 3, 'band cross sections')
        k = _array(self.lower_erg_cm2, 3, 'band lower excess')
        if self.base.model != 'subshell' or s.shape != (len(e)-1, *self.base.sigma_cm2.shape) or k.shape != s.shape:
            raise ValueError('incompatible subshell band kernels')
        if np.any(s < 0) or np.any(k < 0) or np.any((s == 0) & (k != 0)):
            raise ValueError('invalid primary electron kernels')
        if not np.allclose(s.sum(axis=0), self.base.sigma_cm2, rtol=2e-14, atol=0):
            raise ValueError('primary bands do not conserve absorption')
        # Reconstruct the same midpoint primary excess as the base model.
        edges = self.base.grid.edges_eV
        delta = (np.sqrt(edges[:-1])*np.sqrt(edges[1:])-edges[:-1])*EV_ERG
        if not np.allclose((k+s*delta).sum(axis=0), self.base.primary_excess_erg_cm2, rtol=2e-12, atol=0):
            raise ValueError('primary bands do not conserve primary kinetic energy')
        object.__setattr__(self, 'electron_edges_eV', e)
        object.__setattr__(self, 'sigma_cm2', s)
        object.__setattr__(self, 'lower_erg_cm2', k)

    @classmethod
    def prepare(cls, data, branches, electron_edges_eV, *, library=None, max_kernel_bytes=256*1024**2):
        """Build from the same Verner subshell model as the Auger branches."""
        if not isinstance(data, PhotoCrossSections) or not isinstance(branches, PhotoTransitionKernels):
            raise TypeError('require PhotoCrossSections and PhotoTransitionKernels')
        base = branches.base
        if tuple(sorted(data.source_sha256.items())) != base.source_sha256:
            raise ValueError('primary and branching atomic sources differ')
        bands = _band_edges(electron_edges_eV)
        edges = base.grid.edges_eV
        expected = base.grid.with_thresholds(primary_electron_thresholds(data, branches.layout, bands)).edges_eV
        if not np.array_equal(edges, expected):
            raise ValueError('insert electron-band boundaries before grouping radiation')
        nodes = np.sqrt(edges[:-1])*np.sqrt(edges[1:])
        shape = (len(bands)-1, *base.sigma_cm2.shape)
        if 16*int(np.prod(shape,dtype=object))>_integer(max_kernel_bytes):
            raise ValueError('electron-band kernel storage exceeds explicit limit; reduce bands/groups or increase max_kernel_bytes')
        s = np.zeros(shape); k = np.zeros(shape); lib = _native(library)
        for z in branches.layout.atomic_numbers:
            for q in range(z):
                i = branches.layout.stage_index(z, q)
                for _, l, p in data._partial[z, q]:
                    eth = p[0]
                    sig = _fit(lib, nodes, p, 95, l)
                    # Classify with photon boundaries rather than E-I subtraction
                    # at a band boundary (avoids cancellation of nearby energies).
                    boundaries = eth + bands
                    for b in range(len(bands)-1):
                        mask = (edges[:-1] >= boundaries[b]) & (edges[:-1] < boundaries[b+1])
                        s[b, i, mask] += sig[mask]
                        k[b, i, mask] += sig[mask]*np.maximum(edges[:-1][mask]-eth, 0)*EV_ERG
        return cls(base, bands, s, k)

    def rates(self, field):
        """Return primary kinetic power (cell, electron band, stage), erg/s/ion.

        Requires independent energy moments. Consume bounded cell batches.
        """
        if not isinstance(field, RadiationField) or field.energy_intensity_erg_cm2_s is None:
            raise ValueError('secondary feedback requires photon AND energy moments')
        if not np.array_equal(field.energy_edges_eV, self.base.grid.edges_eV):
            raise ValueError('electron-band and radiation grids differ')
        p = field.photon_intensity_cm2_s
        # State validation already bounds the group mean to roundoff tolerance.
        delta = np.maximum(field.energy_intensity_erg_cm2_s-p*(field.energy_edges_eV[:-1]*EV_ERG), 0)
        result = np.stack([p @ k.T + delta @ s.T for s,k in zip(self.sigma_cm2,self.lower_erg_cm2)], axis=1)
        if not np.isfinite(result).all() or np.any(result < 0):
            raise ValueError('invalid primary electron power')
        return result


@dataclass(frozen=True)
class HighEnergySecondary:
    """Explicit H/He high-energy approximation; soft energy stays unresolved.

    Shull & van Steenberg (1985, ApJ 298, 268), same coefficients as
    secondary_energy_partition. A cutoff is applied to ELECTRON kinetic
    energy, not the incident photon energy. No claim of accuracy at 300 eV.
    """
    minimum_eV: float = 300.
    reference_helium_per_H: float = .083

    def __post_init__(self):
        if not np.isfinite(self.minimum_eV) or self.minimum_eV < 300:
            raise ValueError('high-energy cutoff must be at least 300 eV')
        if not np.isfinite(self.reference_helium_per_H) or self.reference_helium_per_H <= 0:
            raise ValueError('positive reference helium abundance required')

    @property
    def electron_edges_eV(self):
        return np.array([0., self.minimum_eV, np.inf])

    def fractions(self, x):
        x=np.asarray(x,float)
        if x.ndim!=1:raise ValueError('expected one-dimensional ionization fractions')
        p = secondary_energy_partition(np.ones_like(x), x, assume_high_energy=True)
        f = np.column_stack([p['hydrogen_ionization_power'],p['helium_ionization_power'],p['heat_power']])
        return np.stack([np.zeros_like(f),f],axis=1)


@dataclass(frozen=True)
class SecondaryDepositionTable:
    """External band-averaged energy fractions versus H ionized fraction.

    Shape (nx, nbands, 3), columns H I ionization, He I ionization, heat.
    Remaining energy is explicitly unresolved (excitation, escape, etc.).
    Band-constant fractions must be supplied by the caller, with provenance;
    this class does not generate or certify a Monte Carlo deposition dataset.
    Interpolation is linear in x, no extrapolation. The grid spans [0,1].
    """
    electron_edges_eV: np.ndarray
    ionized_fraction: np.ndarray
    energy_fractions: np.ndarray
    provenance: str
    reference_helium_per_H: float = .083

    def __post_init__(self):
        e = _band_edges(self.electron_edges_eV)
        x = _array(self.ionized_fraction,1,'ionized fractions')
        f = _array(self.energy_fractions,3,'deposition fractions')
        if len(x)<2 or x[0]!=0 or x[-1]!=1 or np.any(np.diff(x)<=0) or f.shape!=(len(x),len(e)-1,3):
            raise ValueError('invalid deposition table dimensions or x range')
        if np.any(f<0) or np.any(f.sum(axis=2)>1) or np.any(f[-1,:,:2]!=0):
            raise ValueError('deposition fractions must conserve energy and vanish for ionization at x=1')
        if np.any(f[:,e[:-1]<13.6,0]!=0) or np.any(f[:,e[:-1]<24.6,1]!=0):
            raise ValueError('ionization channel below threshold; align electron bands')
        if not isinstance(self.provenance,str) or not self.provenance.strip() or not np.isfinite(self.reference_helium_per_H) or self.reference_helium_per_H<=0:
            raise ValueError('deposition provenance and positive reference helium abundance required')
        object.__setattr__(self,'electron_edges_eV',e);object.__setattr__(self,'ionized_fraction',x);object.__setattr__(self,'energy_fractions',f)

    def fractions(self,x):
        x=np.asarray(x,float)
        if x.ndim!=1 or not np.isfinite(x).all() or np.any((x<0)|(x>1)):
            raise ValueError('ionized fraction outside deposition table')
        return np.stack([np.column_stack([np.interp(x,self.ionized_fraction,b[:,j]) for j in range(3)]) for b in self.energy_fractions.transpose(1,0,2)],axis=1)


def _densities(state):
    a = np.repeat(state.abundance_per_H, np.diff(state.layout.offsets))
    return state.hydrogen_density_cm3[:,None]*a*state.fractions


@dataclass(frozen=True)
class SecondaryFeedback:
    """Local primary-electron budget, not net thermal heating."""
    frequencies_s: np.ndarray
    band_power_erg_cm3_s: np.ndarray
    hydrogen_ionization_power: np.ndarray
    helium_ionization_power: np.ndarray
    heat_power: np.ndarray
    unresolved_power: np.ndarray
    helium_ii_ionization_power: np.ndarray | None = None
    excitation_power: np.ndarray | None = None
    lya_power: np.ndarray | None = None


def secondary_feedback(state, primary_rates, deposition):
    """Recompute secondary frequencies and energy budget from current fractions.

    Use x=f_HII as the reference H/He ionization proxy. H events divide by
    actual n_HI; He events use max(n_HeI, y_ref*n_HI), suppressing the nominal
    He yield for depleted or differently ionized helium. Suppressed energy
    remains unresolved, not heat. No He II or metal secondary channels.
    This target-availability correction is an explicit model approximation.
    """
    if not isinstance(state,PlasmaState) or not isinstance(deposition,(HighEnergySecondary,SecondaryDepositionTable)):
        raise TypeError('require PlasmaState and an explicit deposition model')
    n = _densities(state)
    p=np.asarray(primary_rates,float)
    if p.shape!=(len(n),len(deposition.electron_edges_eV)-1,state.layout.nstages) or np.any(p<0) or not np.isfinite(p).all():
        raise ValueError('invalid primary rates')
    band_power=np.einsum('cbs,cs->cb',p,n)
    x=state.fractions[:,1]
    frac=deposition.fractions(x)
    nominal=np.einsum('cb,cbj->cj',band_power,frac)
    freq=np.zeros_like(n)
    # Stable even when a target is exactly absent. Do not add density floors.
    hi=n[:,0]; hi_den=hi*_HI_ERG
    freq[:,0]=np.divide(nominal[:,0],hi_den,out=np.zeros(len(n)),where=hi_den>0)
    he_power=np.zeros(len(n))
    if 2 in state.layout.atomic_numbers:
        j=state.layout.stage_index(2,0); den=np.maximum(n[:,j],deposition.reference_helium_per_H*hi)*_HEI_ERG
        freq[:,j]=np.divide(nominal[:,1],den,out=np.zeros(len(n)),where=(den>0)&(n[:,j]>0))
        he_power=n[:,j]*freq[:,j]*_HEI_ERG
    h_power=hi*freq[:,0]*_HI_ERG
    total=band_power.sum(axis=1)
    remainder=total-h_power-he_power-nominal[:,2]
    if (not np.isfinite(freq).all() or not np.isfinite(total).all() or not np.isfinite(remainder).all()
            or np.any(remainder < -2e-14*total)):
        raise ValueError('secondary energy budget invalid')
    remainder=np.maximum(remainder,0)
    out=(freq,band_power,h_power,he_power,nominal[:,2],remainder)
    for ar in out: ar.setflags(write=False)
    return SecondaryFeedback(*out)


def reaction_residual(state, ne, c, alpha, photo, jumps, jump_rates, cx_keys, cx_rates):
    """Independent stationary residual, normalized by each element's activity.

    Uses fractional event fluxes, including both sides of every CX reaction.
    Long double is used only for diagnostics, not a modification of rates.
    """
    f=np.asarray(state.fractions,dtype=np.longdouble); n=(state.hydrogen_density_cm3[:,None].astype(np.longdouble)*np.repeat(state.abundance_per_H,np.diff(state.layout.offsets))*f)
    ne=np.asarray(ne,dtype=np.longdouble)[:,None]
    up=ne*np.asarray(c,dtype=np.longdouble)+np.asarray(photo,dtype=np.longdouble)
    down=ne*np.asarray(alpha,dtype=np.longdouble)
    for j,(zr,qr,zi,qi) in enumerate(cx_keys):
        r=state.layout.stage_index(zr,qr);i=state.layout.stage_index(zi,qi)
        down[:,r]+=cx_rates[:,j]*n[:,i];up[:,i]+=cx_rates[:,j]*n[:,r]
    net=np.zeros_like(f);activity=np.zeros((len(f),len(state.layout.atomic_numbers)),dtype=np.longdouble)
    for e,(lo,hi) in enumerate(zip(state.layout.offsets[:-1],state.layout.offsets[1:])):
        u=f[:,lo:hi-1]*up[:,lo:hi-1];d=f[:,lo+1:hi]*down[:,lo+1:hi]
        net[:,lo:hi-1]+=d-u;net[:,lo+1:hi]+=u-d;activity[:,e]=(u+d).sum(axis=1)
    for j,(z,q,u) in enumerate(jumps):
        i=state.layout.stage_index(z,q);k=state.layout.stage_index(z,u);v=f[:,i]*jump_rates[:,j]
        net[:,i]-=v;net[:,k]+=v;activity[:,state.layout.atomic_numbers.index(z)]+=v
    residual=np.column_stack([np.abs(net[:,lo:hi]).sum(axis=1) for lo,hi in zip(state.layout.offsets[:-1],state.layout.offsets[1:])])
    rel=np.divide(residual,activity,out=np.zeros_like(residual),where=activity>0)
    if not np.isfinite(rel).all(): raise ValueError('nonfinite reaction residual')
    return np.asarray(rel.max(axis=1),float)


@dataclass(frozen=True)
class CoupledEquilibriumResult:
    """Native solution with independently recomputed nonlinear residual."""
    equilibrium: EquilibriumResult
    secondary: SecondaryFeedback | None
    stationarity_residual: np.ndarray
    feedback_iterations: int
    cx_reactions: tuple
    cx_valid: np.ndarray | None
    cx_events_cm3_s: np.ndarray | None
    cx_diagnostics: dict | None
    feedback_rate_error: np.ndarray
    absorbed_photon_power: np.ndarray | None
    unresolved_shell_binding_power: np.ndarray | None
    auger_deposition: object | None = None


def solve_coupled_equilibrium(table, temperature_K, hydrogen_density_cm3, abundance_per_H,
        branches, field, *, charge_exchange=None, cx_outside='raise', cx_invalid='raise',
        primary_bands=None, deposition=None, threads=1, library=None,
        tolerance=1e-9, feedback_damping=.5, feedback_maxiter=100,
        cx_damping=.2, cx_maxiter=2000, cx_method="native"):
    """Solve fixed-T CX + optional primary-electron feedback in one cell batch.

    No hidden secondary model: both primary_bands and deposition must be
    explicitly supplied together. The outer iteration recomputes the
    secondary source from updated ionic fractions. Acceptance requires the
    stationary network residual with *recomputed* rates, not just a small
    iterate difference. Nonconvergence raises. No energy transport, Auger
    kinetic energy, thermal balance or physical extrapolation is inferred.
    Explicit FS10AugerKernels adds mean-Auger deposition; the separate
    auger_deposition ledger then retains the signed relaxation remainder.
    unresolved_shell_binding_power excludes accepted Auger kinetic power
    but still includes ionic potential and known fluorescence energy.
    """
    if not isinstance(branches,PhotoTransitionKernels) or table.layout!=branches.layout:
        raise ValueError('rate and branch layouts differ')
    if not (np.isfinite(tolerance) and 1e-12<=tolerance<=1e-6 and 0<feedback_damping<=1 and 1<=_integer(feedback_maxiter)<=10000):
        raise ValueError('invalid feedback controls')
    if cx_method not in ('native','reduced'): raise ValueError('unknown CX solver method')
    if (primary_bands is None)!=(deposition is None): raise ValueError('primary bands and deposition must be selected together')
    c,alpha=table.evaluate_balance(temperature_K)
    g,j=branches.rates(field,threads=threads,library=library)
    keys=();cx=None;valid=None;diagnostics=None
    if charge_exchange is not None:
        keys,cx,valid,diagnostics=charge_exchange.evaluate(table.layout,temperature_K,outside=cx_outside,invalid=cx_invalid,return_diagnostics=True)
        if not keys: cx=None
    primary=None
    from .fs10 import FS10PrimaryKernels, FS10Deposition
    fs10 = isinstance(deposition, FS10Deposition)
    if fs10:
        if not isinstance(primary_bands, FS10PrimaryKernels) or primary_bands.base is not branches.base or primary_bands.deposition is not deposition:
            raise ValueError("FS10 kernels must use identical branches and deposition model")
        primary=primary_bands.rates(field)
    elif deposition is not None:
        if not isinstance(primary_bands,PrimaryElectronBands) or primary_bands.base is not branches.base or not np.array_equal(primary_bands.electron_edges_eV,deposition.electron_edges_eV):
            raise ValueError('primary kernels must be prepared from the same branches and deposition bands')
        primary=primary_bands.rates(field)
    def solve(sec):
        if cx_method=='reduced' and keys:
            from .cx_root import reduced_cx_equilibrium
            return reduced_cx_equilibrium(table.layout,temperature_K,hydrogen_density_cm3,abundance_per_H,
                c,alpha,g if sec is None else g+sec,branches.upward_jumps,j,keys,cx,
                threads=threads,library=library,tolerance=tolerance)
        return solve_equilibrium(table.layout,temperature_K,hydrogen_density_cm3,abundance_per_H,c,alpha,
            photoionization_s=g,upward_jumps=branches.upward_jumps,jump_rates_s=j if branches.upward_jumps else None,
            charge_exchange_reactions=keys,charge_exchange_cm3_s=cx,cx_damping=cx_damping,cx_maxiter=cx_maxiter,
            secondary_ionization_s=sec,tolerance=min(1e-11,tolerance*.1),threads=threads,library=library)
    current=np.zeros_like(g) if primary is not None else None
    feedback=None
    for step in range(1,feedback_maxiter+1):
        result=solve(current)
        if np.max(result.relative_charge_error)>max(2e-10,tolerance*.1):
            raise ValueError('coupled charge neutrality failed')
        feedback=(primary_bands.feedback(result.state,primary) if fs10 else secondary_feedback(result.state,primary,deposition)) if primary is not None else None
        actual=g if feedback is None else g+feedback.frequencies_s
        residual=reaction_residual(result.state,result.electron_density_cm3,c,alpha,actual,branches.upward_jumps,j,keys,cx)
        rate_error=np.zeros(len(g))
        if feedback is not None:
            scale=g+result.electron_density_cm3[:,None]*c+np.maximum(current,feedback.frequencies_s)
            rate_error=np.divide(np.abs(feedback.frequencies_s-current),scale,out=np.zeros_like(scale),where=scale>0).max(axis=1)
        if max(np.max(residual),np.max(rate_error))<=tolerance: break
        if feedback is None or step==feedback_maxiter:
            raise ValueError(f'coupled equilibrium did not converge: step {step}, residual {np.max(residual):.6g}')
        current=(1-feedback_damping)*current+feedback_damping*feedback.frequencies_s
    events=None
    if keys:
        n=_densities(result.state)
        events=np.column_stack([cx[:,k]*n[:,table.layout.stage_index(zr,qr)]*n[:,table.layout.stage_index(zi,qi)] for k,(zr,qr,zi,qi) in enumerate(keys)])
        if not np.isfinite(events).all(): raise ValueError('nonfinite CX event rate')
        events.setflags(write=False)
    if valid is not None:
        valid.setflags(write=False)
        for v in diagnostics.values():
            if isinstance(v,np.ndarray):v.setflags(write=False)
    absorbed=None;binding=None;auger_ledger=None
    if feedback is not None:
        absorbed=np.sum((field.energy_intensity_erg_cm2_s@branches.base.sigma_cm2.T)*_densities(result.state),axis=1)
        binding=absorbed-feedback.band_power_erg_cm3_s.sum(axis=1)
        from .auger_deposition import FS10AugerKernels
        if isinstance(primary_bands,FS10AugerKernels):
            auger_ledger=primary_bands.ledger(result.state,field,primary,threads=threads,library=library)
            e=auger_ledger.energy
            # The legacy binding field is the not-deposited shell budget,
            # including ionic and fluorescence terms; use the separate
            # ledger for the signed remainder after subtracting those.
            binding=e.relaxation.binding_power-e.auger_power
            if not np.allclose(absorbed,feedback.band_power_erg_cm3_s.sum(axis=1)+binding,rtol=2e-12,atol=0):
                raise ValueError("combined photon energy budget inconsistent")
        if not np.isfinite(absorbed).all() or not np.isfinite(binding).all() or np.any(binding < -2e-12*absorbed):
            raise ValueError('inconsistent photon/primary energy budget')
        binding=np.maximum(binding,0)
        absorbed.setflags(write=False);binding.setflags(write=False)
    residual.setflags(write=False);rate_error.setflags(write=False)
    return CoupledEquilibriumResult(result,feedback,residual,step,keys,valid,events,diagnostics,rate_error,absorbed,binding,auger_ledger)


def audit_auger_coverage(data, probabilities, branches, field, state, *, threads=1, library=None):
    """Quantify missing-channel absorption and multi-electron events.

    A missing probability is not necessarily a true Auger transition.
    Report the affected absorption fraction, not an inferred branching error.
    The binding/relaxation reservoir is not assigned an electron spectrum.
    """
    from .auger import AugerProbabilities
    if not isinstance(data,PhotoCrossSections) or not isinstance(probabilities,AugerProbabilities) or not isinstance(branches,PhotoTransitionKernels) or not isinstance(state,PlasmaState):
        raise TypeError('invalid Auger audit inputs')
    if state.layout!=branches.layout or probabilities.sha256!=branches.auger_sha256 or tuple(sorted(data.source_sha256.items()))!=branches.base.source_sha256:
        raise ValueError('Auger audit source or layout mismatch')
    if not np.array_equal(field.energy_edges_eV,branches.base.grid.edges_eV) or len(field.photon_intensity_cm2_s)!=len(state.fractions):
        raise ValueError('Auger audit field mismatch')
    e=branches.base.grid.edges_eV;nodes=np.sqrt(e[:-1])*np.sqrt(e[1:]);lib=_native(library)
    missing_sigma=np.zeros_like(branches.base.sigma_cm2)
    for z,q,n,l,shell in branches.missing_shells:
        i=state.layout.stage_index(z,q)
        fit=next(p for nn,ll,p in data._partial[z,q] if nn==n and ll==l)
        weight=dict(probabilities._shells(n,l))[shell]
        missing_sigma[i]+=weight*_fit(lib,nodes,fit,95,l)
    density=_densities(state);phi=field.photon_intensity_cm2_s
    total=np.sum((phi@branches.base.sigma_cm2.T)*density,axis=1)
    missing=np.sum((phi@missing_sigma.T)*density,axis=1)
    a,j=branches.rates(field,threads=threads,library=library)
    single=np.sum(a*density,axis=1);multi=np.zeros(len(total));extra=np.zeros(len(total))
    for k,(z,q,u) in enumerate(branches.upward_jumps):
        v=density[:,state.layout.stage_index(z,q)]*j[:,k]
        multi+=v;extra+=(u-q-1)*v
    if not np.allclose(single+multi,total,rtol=2e-12,atol=0) or np.any(missing>total*(1+2e-12)):
        raise ValueError('Auger absorption audit failed')
    return dict(total_absorption_cm3_s=total,missing_channel_absorption_cm3_s=missing,
                missing_channel_fraction=np.divide(missing,total,out=np.zeros_like(total),where=total>0),
                single_events_cm3_s=single,multiple_events_cm3_s=multi,additional_electrons_cm3_s=extra,
                missing_shell_count=len(branches.missing_shells))
