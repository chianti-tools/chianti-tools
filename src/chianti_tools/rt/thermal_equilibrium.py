"""Single-cell bracketed isochoric partial thermal equilibrium (M12.5d)."""
from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np
from .coupled import solve_coupled_equilibrium, CoupledEquilibriumResult
from .cooling import IonCoolingTable
from .compton import ComptonThermalDiagnostics, compton_thermal_diagnostics

__all__ = ['ThermalTrial', 'ThermalEquilibriumResult', 'solve_thermal_equilibrium']

@dataclass(frozen=True)
class ThermalTrial:
    """Successful temperature evaluation; powers in erg cm^-3 s^-1."""
    temperature_K: float
    heating: float
    cooling: float
    net_power: float
    residual: float | None

@dataclass(frozen=True)
class ThermalEquilibriumResult:
    """Only converged roots have a solution temperature and plasma ledger."""
    status: str
    temperature_K: float | None
    equilibrium: CoupledEquilibriumResult | None
    thermal: ComptonThermalDiagnostics | None
    bracket_K: tuple[float, float]
    history: tuple[ThermalTrial, ...]
    message: str
    failed_temperature_K: float | None = None

    @property
    def converged(self):
        return self.status == 'converged'


def _bracketed(evaluate, bounds, tolerance, log_tolerance, maxiter):
    """Safeguarded bisection in log T; width alone cannot certify a root."""
    lo, hi = map(float, bounds)
    history = []
    def finish(status, message, data=None, failed=None):
        return ThermalEquilibriumResult(status, data[0].temperature_K if data else None,
            data[1] if data else None, data[2] if data else None,
            (lo, hi), tuple(history), message, failed)
    def run(t):
        try:
            h,c,eq,thermal = evaluate(t)
            h,c = float(h),float(c)
            if not all(math.isfinite(v) and v>=0 for v in (h,c,h+c)):
                raise ValueError('invalid thermal powers')
            row = ThermalTrial(t,h,c,h-c,abs(h-c)/(h+c) if h+c else None)
            history.append(row)
            return (row,eq,thermal),None
        except (ValueError, RuntimeError, ArithmeticError) as exc:
            return None,finish('evaluation_failed',f'{type(exc).__name__}: {exc}',failed=t)
    left,err=run(lo)
    if err:return err
    right,err=run(hi)
    if err:return err
    if left[0].residual is None or right[0].residual is None:
        return finish('degenerate','zero heating and cooling at a bracket endpoint')
    for data in (left,right):
        if data[0].residual<=tolerance:
            return finish('converged','endpoint meets thermal residual',data)
    if (left[0].net_power>0)==(right[0].net_power>0):
        return finish('no_bracket','endpoint signs agree; interior roots not excluded')
    for _ in range(maxiter):
        if math.log(hi)-math.log(lo)<=log_tolerance:
            return finish('residual_not_met','bracket width reached without thermal residual convergence')
        mid=math.exp((math.log(lo)+math.log(hi))/2)
        if not lo<mid<hi:
            return finish('residual_not_met','temperature resolution exhausted')
        data,err=run(mid)
        if err:return err
        row=data[0]
        if row.residual is None:return finish('degenerate','zero heating and cooling at trial temperature')
        if row.residual<=tolerance:return finish('converged','thermal residual met',data)
        if (row.net_power>0)==(left[0].net_power>0):lo,left=mid,data
        else:hi,right=mid,data
    return finish('max_iterations','iteration budget exhausted without convergence')


def solve_thermal_equilibrium(table, hydrogen_density_cm3, abundance_per_H, branches,
        field, cooling_table, radiation, *, backend, kernel=None,
        outside='raise', temperature_bounds_K=(1e4,1e8),
        thermal_tolerance=1e-6, log_temperature_tolerance=1e-12,
        maxiter=64, equilibrium_options=None):
    """Find one bracketed root of FS10/Compton heat minus GF2012/Compton cooling.

    Single cell; fixed density, composition and both local radiation fields.
    Supply prepared FS10 Auger kernels and deposition in equilibrium_options,
    along with explicit CX policies as in solve_coupled_equilibrium. The caller
    must ensure both radiation representations describe the same physical field.
    Strict cooling bounds are required. Each trial re-solves the ionization
    network; no interpolation of states, fallback or multiple-root search.
    """
    if not isinstance(cooling_table,IonCoolingTable) or cooling_table.layout!=table.layout:
        raise ValueError('require matching ion cooling table')
    if cooling_table.outside!='raise':raise ValueError('strict cooling bounds required')
    lo,hi=map(float,temperature_bounds_K)
    if not (math.isfinite(lo) and math.isfinite(hi) and
        max(1e4,table.temperature_K[0],cooling_table.temperature_K[0])<=lo<hi<=
        min(1e8,table.temperature_K[-1],cooling_table.temperature_K[-1])):
        raise ValueError('temperature bracket outside strict prepared domains')
    if not (0<thermal_tolerance<=1e-6 and 0<log_temperature_tolerance<1 and
            isinstance(maxiter,int) and not isinstance(maxiter,bool) and 1<=maxiter<=1000):
        raise ValueError('invalid thermal convergence controls')
    nh=float(hydrogen_density_cm3)
    if not math.isfinite(nh) or nh<0:raise ValueError('invalid hydrogen density')
    abundance=np.array(abundance_per_H,dtype=float,copy=True)
    if backend not in ('thomson','xstar'):raise ValueError('explicit Compton backend required')
    if len(radiation.energy_eV)!=1 or len(field.photon_intensity_cm2_s)!=1:
        raise ValueError('thermal root solver requires one radiation cell')
    opts=dict(equilibrium_options or {})
    if not 1e-12 <= opts.get("tolerance", 1e-9) <= 1e-9:
        raise ValueError("inner tolerance must be within qualified bounds")
    def evaluate(t):
        eq=solve_coupled_equilibrium(table,[t],[nh],abundance,branches,field,**opts)
        thermal=compton_thermal_diagnostics(eq,cooling_table,radiation,
            backend=backend,kernel=kernel,outside=outside)
        return thermal.total_heat[0],thermal.total_cooling[0],eq,thermal
    return _bracketed(evaluate,(lo,hi),thermal_tolerance,log_temperature_tolerance,maxiter)
