"""Prescribed-temperature PIE cooling and separate radiation energy ledgers.

No thermal root, radiative transport or new atomic physics is inferred.
Use a converged coupled equilibrium on a specified local radiation field;
GF2012 and modern low-density losses contract exactly the same state.
"""
import numpy as np
from .state import RadiationField
from .energy import EnergyGrid
from .sources import PointSource
from .coupled import CoupledEquilibriumResult
from .cooling_comparison import compare_cooling
from .thermal_losses import charge_exchange_energy_rates


def prescribed_pie_field(sed, grid, distance_pc, *, cutoff_eV=None):
    """Unattenuated point-source field, or exactly zero field for ``sed=None``.

    A hard cutoff is a prescribed filter, not RT. It must be a grid edge;
    never partially mask a group or renormalize the transmitted SED.
    Distances are in pc, one per cell.
    """
    r = np.asarray(distance_pc, float)
    if not isinstance(grid, EnergyGrid) or r.ndim != 1 or not len(r) or not np.isfinite(r).all() or np.any(r <= 0):
        raise ValueError('require EnergyGrid and positive finite 1D distances')
    if cutoff_eV is not None and (not np.isfinite(cutoff_eV) or not np.any(grid.edges_eV == cutoff_eV)):
        raise ValueError('cutoff must be an exact photon group edge')
    if sed is None:
        zeros = np.zeros((len(r), len(grid.edges_eV)-1))
        return RadiationField(grid.edges_eV, zeros, zeros)
    f = PointSource(sed).thin_field(np.column_stack((r, np.zeros((len(r), 2)))), grid, include_energy=True)
    if cutoff_eV is None:
        return f
    keep = grid.edges_eV[:-1] >= cutoff_eV
    return RadiationField(grid.edges_eV, f.photon_intensity_cm2_s*keep, f.energy_intensity_erg_cm2_s*keep)


def _row(value, n, name, *, signed=False):
    a = np.asarray(value, float)
    if a.shape != (n,) or not np.isfinite(a).all() or (not signed and np.any(a < 0)):
        raise ValueError(f'invalid {name}: expected finite cell-wise powers/diagnostics')
    return a


def _relative(a, b, scale):
    """Normalize conservation discrepancies by the physical energy scale.

    Exact dark zeros must remain zero; do not impose a physical energy floor.
    """
    a, b, scale = map(np.asarray, (a, b, scale))
    err = np.zeros_like(scale, dtype=float)
    np.divide(np.abs(a-b), scale, out=err, where=scale>0)
    if np.any((scale == 0) & (a != b)):
        raise ValueError('nonzero discrepancy in a zero-budget cell')
    return err


def _partition(ledger, n):
    total = np.asarray(ledger.band_power_erg_cm3_s, float)
    if total.ndim != 2 or total.shape[0] != n or not np.isfinite(total).all() or np.any(total < 0):
        raise ValueError('invalid electron energy bands')
    fields = ('heat_power', 'hydrogen_ionization_power', 'helium_ionization_power',
              'helium_ii_ionization_power', 'excitation_power', 'unresolved_power')
    parts = {k: _row(getattr(ledger,k), n, k) for k in fields}
    # Ly-alpha is a subset of excitation, not a separate energy loss.
    parts['lya_power'] = _row(ledger.lya_power,n,'lya_power')
    scale = total.sum(axis=1)
    err = _relative(scale, sum(parts[k] for k in fields), scale)
    if np.any(parts['lya_power'] > parts['excitation_power'] + 2e-12*scale) or np.any(err > 5e-12):
        raise ValueError('FS10 partition does not close')
    return scale, parts, err


def compare_pie_cooling(solution, gf, *, baseline, recombination, gaunt,
                        mao_used=None, gaunt_outside=None, abundance_30=None,
                        cx=None, ip=None, tolerance=1e-9):
    """Compare fixed-state cooling and separate primary/Auger FS10 heating.

    Requires a converged CoupledEquilibriumResult with an explicit FS10Auger
    ledger. Powers are erg cm^-3 s^-1; ``gf_same`` and ``modern_total`` retain
    erg cm^3 s^-1 units. CIE columns remain contextual references only.
    Compton and CX heat are excluded; optional CX potential power is signed
    and separate. No thermal balance or emitted luminosity is implied.
    """
    if not isinstance(solution, CoupledEquilibriumResult):
        raise TypeError('require CoupledEquilibriumResult')
    if not np.isfinite(tolerance) or not 1e-12 <= tolerance <= 1e-6:
        raise ValueError('invalid stationarity tolerance')
    if solution.auger_deposition is None or solution.secondary is None:
        raise ValueError('explicit primary plus Auger FS10 deposition required')
    if (cx is None) != (ip is None):
        raise ValueError('CX and ionization potentials must be supplied together')
    st = solution.equilibrium.state
    n = len(st.temperature_K)
    station = _row(solution.stationarity_residual,n,'stationarity')
    feedback = _row(solution.feedback_rate_error,n,'feedback')
    charge = _row(solution.equilibrium.relative_charge_error,n,'charge error')
    if max(station.max(),feedback.max()) > tolerance or charge.max() > max(2e-10,tolerance*.1):
        raise ValueError('coupled state is not qualified at the requested tolerance')
    out = compare_cooling(st,gf,baseline=baseline,recombination=recombination,gaunt=gaunt,
                          mao_used=mao_used,gaunt_outside=gaunt_outside,abundance_30=abundance_30)
    ne = _row(solution.equilibrium.electron_density_cm3,n,'electron density')
    err_ne = _relative(ne,out['electron_density_cm3'],np.maximum(ne,out['electron_density_cm3']))
    if np.any(err_ne > max(2e-10,tolerance*.1)):
        raise ValueError('ionic charge balance disagrees with equilibrium electron density')
    d = solution.auger_deposition
    pk, primary, pe = _partition(d.primary,n)
    ak, auger, ae = _partition(d.auger,n)
    energy = d.energy
    rel = energy.relaxation
    absorbed = _row(solution.absorbed_photon_power,n,'absorbed photon power')
    binding = _row(rel.binding_power,n,'binding power')
    ionpot = _row(rel.ionic_potential_power,n,'ionic potential power')
    fluor = _row(rel.known_fluorescence_power,n,'known fluorescence power')
    rem = _row(energy.remaining_power,n,'signed relaxation remainder',signed=True)
    primary_ref = _row(rel.primary_power,n,'primary kinetic power')
    auger_ref = _row(energy.auger_power,n,'Auger kinetic power')
    combined_heat = _row(solution.secondary.heat_power,n,'combined FS10 heat')
    heat = primary['heat_power']+auger['heat_power']
    unresolved_binding = _row(solution.unresolved_shell_binding_power,n,'unresolved shell binding')
    errors = np.maximum.reduce([_relative(pk,primary_ref,absorbed),_relative(ak,auger_ref,absorbed),
                                _relative(absorbed,primary_ref+binding,absorbed),
                                _relative(binding,auger_ref+ionpot+fluor+rem,absorbed),
                                _relative(absorbed,pk+ak+unresolved_binding,absorbed),
                                _relative(heat,combined_heat,absorbed),pe,ae])
    if np.any(errors>5e-12):
        raise ValueError('photon or electron energy ledger does not close')
    weight = out['electron_density_cm3']*st.hydrogen_density_cm3
    gp = weight*out['gf_same']; mp=weight*out['modern_total']
    out.update(hydrogen_density_cm3=st.hydrogen_density_cm3, equilibrium_ne_cm3=ne,
               charge_relative_error=err_ne, stationarity_residual=station, feedback_rate_error=feedback,
               feedback_iterations=np.full(n,solution.feedback_iterations,int),
               gf_cooling_power=gp, modern_cooling_power=mp,
               modern_process_power=out['modern_process']*weight[:,None],
               absorbed_photon_power=absorbed, primary_kinetic_power=pk, auger_kinetic_power=ak,
               shell_binding_power=binding, ionic_potential_power=ionpot,
               known_fluorescence_power=fluor, signed_relaxation_remainder=rem,
               unresolved_shell_binding_power=unresolved_binding,
               primary_heat=primary['heat_power'], auger_heat=auger['heat_power'], photoheat=heat,
               gf_partial_net_heating=heat-gp, modern_partial_net_heating=heat-mp,
               radiation_energy_closure_error=errors,
               missing_auger_events=_row(rel.missing_auger_events,n,'missing Auger events'),
               missing_fluorescence_events=_row(rel.missing_fluorescence_events,n,'missing fluorescence events'),
               incomplete_events=_row(rel.incomplete_events,n,'incomplete events'),
               rejected_auger_events=_row(energy.rejected_events,n,'rejected Auger events'),
               rejected_auger_binding_power=_row(energy.rejected_binding_power,n,'rejected Auger binding'))
    for label, parts in [('primary',primary),('auger',auger)]:
        for k,v in parts.items():
            out[label+'_'+k] = v
    if cx is not None:
        c = charge_exchange_energy_rates(st,cx,ip,outside='zero',invalid='zero')
        if tuple(c.keys) != tuple(solution.cx_reactions):
            raise ValueError('CX diagnostic must match the solved CX reaction network')
        if solution.cx_valid is not None and not np.array_equal(c.valid,solution.cx_valid):
            raise ValueError('CX diagnostic validity mask differs from solved network')
        if solution.cx_events_cm3_s is not None and not np.allclose(c.event_rate,solution.cx_events_cm3_s,rtol=1e-12,atol=np.finfo(float).tiny):
            raise ValueError('CX diagnostic event rates differ from solved network')
        out['cx_potential_power'] = c.potential_power.sum(axis=1)
        out['cx_invalid_count'] = (~c.valid).sum(axis=1)
        out['cx_valid'] = c.valid
    return out
