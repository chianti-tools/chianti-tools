"""Finite logarithmic thermal scans and local isochoric stability (M12.5e)."""
from dataclasses import dataclass
import math
import numpy as np
from .thermal_equilibrium import ThermalTrial, ThermalEquilibriumResult, _bracketed
from .coupled import solve_coupled_equilibrium
from .cooling import IonCoolingTable
from .compton import compton_thermal_diagnostics

__all__ = ['ThermalRoot', 'ThermalScanResult', 'scan_thermal_equilibrium']

@dataclass(frozen=True)
class ThermalRoot:
    """A detected root and two independently evaluated central slopes."""
    solution: ThermalEquilibriumResult
    stability: str
    dnet_dT: float | None
    coarse_dnet_dT: float | None
    derivative_relative_error: float | None
    detection: str

    @property
    def temperature_K(self):
        return self.solution.temperature_K

    @property
    def thermal_residual(self):
        return self.solution.history[-1].residual

@dataclass(frozen=True)
class ThermalScanResult:
    """Finite scan, not a completeness certificate. None denotes failed samples."""
    temperatures_K: tuple
    samples: tuple
    roots: tuple
    unresolved_intervals_K: tuple
    failures: tuple
    tangent_candidates_K: tuple
    derivative_step: float


def _scan(evaluate, bounds, n_temperature=81, thermal_tolerance=1e-6,
          derivative_step=1e-3, derivative_tolerance=0.05, maxiter=64):
    lo,hi=map(float,bounds)
    if not (math.isfinite(lo) and math.isfinite(hi) and 0<lo<hi):
        raise ValueError('invalid scan bounds')
    if not (isinstance(n_temperature,int) and not isinstance(n_temperature,bool) and 3<=n_temperature<=10001 and
            0<thermal_tolerance<=1e-6 and 0<derivative_step<0.1 and 0<derivative_tolerance<1 and
            isinstance(maxiter,int) and 1<=maxiter<=1000):
        raise ValueError('invalid scan controls')
    grid=np.geomspace(lo,hi,n_temperature);grid[0]=lo;grid[-1]=hi
    failures={}; cache={}
    def get(t):
        t=float(t)
        if t not in cache:
            try:
                h,c,eq,th=evaluate(t);h,c=float(h),float(c)
                if not all(math.isfinite(v) and v>=0 for v in (h,c,h+c)):
                    raise ValueError('invalid thermal power')
                cache[t]=(ThermalTrial(t,h,c,h-c,abs(h-c)/(h+c) if h+c else None),eq,th)
            except (ValueError,RuntimeError,ArithmeticError) as exc:
                failures[t]=f'{type(exc).__name__}: {exc}';cache[t]=None
        return cache[t]
    def power(t):
        v=get(t)
        if v is None:raise ValueError(failures[float(t)])
        row,eq,th=v
        return row.heating,row.cooling,eq,th
    rows=[get(t) for t in grid];samples=tuple(v[0] if v else None for v in rows)
    roots=[];unresolved=[];tangent=[]
    def add(sol,kind):
        if not sol.converged:
            unresolved.append(sol.bracket_K);return
        t=sol.temperature_K
        if any(abs(math.log(t/r.temperature_K))<=1e-10 for r in roots):return
        slopes=[]
        for step in (derivative_step,derivative_step/2):
            a,b=t*math.exp(-step),t*math.exp(step)
            if a<lo or b>hi:break
            p,q=get(a),get(b)
            if p is None or q is None or p[0].residual is None or q[0].residual is None:break
            slopes.append((q[0].net_power-p[0].net_power)/(b-a))
        coarse=slopes[0] if slopes else None;fine=slopes[1] if len(slopes)==2 else None
        err=None;label='indeterminate'
        if fine is not None and coarse is not None:
            scale=max(abs(fine),abs(coarse))
            err=abs(fine-coarse)/scale if scale else 0.
            if err<=derivative_tolerance and fine!=0 and coarse!=0 and (fine>0)==(coarse>0):
                label='stable' if fine<0 else 'unstable'
        roots.append(ThermalRoot(sol,label,fine,coarse,err,kind))
    # Exact sampled zeros are accepted only with nonzero total power. A near-zero
    # same-sign extremum is a candidate, not a certified crossing.
    for i,v in enumerate(rows):
        if v is None:continue
        row,eq,th=v
        if row.residual is not None and row.net_power==0:
            add(ThermalEquilibriumResult('converged',row.temperature_K,eq,th,(row.temperature_K,row.temperature_K),(row,),'exact sampled zero'),'sampled_zero')
        if 0<i<len(rows)-1 and all(samples[j] is not None and samples[j].residual is not None for j in (i-1,i,i+1)):
            a,b,c=samples[i-1:i+2]
            if a.net_power!=0 and b.net_power!=0 and c.net_power!=0 and (a.net_power>0)==(b.net_power>0)==(c.net_power>0) and b.residual<min(a.residual,c.residual) and b.residual<=0.01:
                tangent.append((a.temperature_K,c.temperature_K))
    for a,b in zip(samples[:-1],samples[1:]):
        if a is None or b is None:continue
        if a.residual is None or b.residual is None:
            unresolved.append((a.temperature_K,b.temperature_K));continue
        if a.net_power!=0 and b.net_power!=0 and (a.net_power>0)!=(b.net_power>0):
            add(_bracketed(power,(a.temperature_K,b.temperature_K),thermal_tolerance,1e-12,maxiter),'sign_change')
    for i in range(len(grid)-1):
        if samples[i] is None or samples[i+1] is None:unresolved.append((float(grid[i]),float(grid[i+1])))
    return ThermalScanResult(tuple(map(float,grid)),samples,tuple(sorted(roots,key=lambda r:r.temperature_K)),tuple(sorted(set(unresolved))),tuple(sorted(failures.items())),tuple(tangent),derivative_step)


def scan_thermal_equilibrium(table, hydrogen_density_cm3, abundance_per_H, branches,
        field, cooling_table, radiation, *, backend, kernel=None, outside='raise',
        temperature_bounds_K=(1e4,1e8), n_temperature=81, thermal_tolerance=1e-6,
        derivative_step=1e-3, derivative_tolerance=0.05, maxiter=64, equilibrium_options=None):
    """Scan one fixed-density, fixed-radiation cell; refine detected crossings.

    Stability is along instantaneous ionization equilibrium, not dynamical or
    isobaric stability. Tangencies are flagged, not asserted as roots. The caller
    must supply consistent radiation representations and explicit atomic policies.
    """
    if not isinstance(cooling_table,IonCoolingTable) or cooling_table.layout!=table.layout or cooling_table.outside!='raise':
        raise ValueError('require matching strict cooling table')
    lo,hi=map(float,temperature_bounds_K)
    if not max(1e4,table.temperature_K[0],cooling_table.temperature_K[0])<=lo<hi<=min(1e8,table.temperature_K[-1],cooling_table.temperature_K[-1]):
        raise ValueError('scan outside strict prepared domains')
    nh=float(hydrogen_density_cm3);abundance=np.array(abundance_per_H,dtype=float,copy=True)
    if not math.isfinite(nh) or nh<0:raise ValueError('invalid density')
    if backend not in ('thomson','xstar'):raise ValueError('explicit Compton backend required')
    if len(radiation.energy_eV)!=1 or len(field.photon_intensity_cm2_s)!=1:raise ValueError('one radiation cell required')
    opts=dict(equilibrium_options or {})
    if not 1e-12<=opts.get('tolerance',1e-9)<=1e-9:raise ValueError('inner tolerance outside qualified bounds')
    def evaluate(t):
        eq=solve_coupled_equilibrium(table,[t],[nh],abundance,branches,field,**opts)
        th=compton_thermal_diagnostics(eq,cooling_table,radiation,backend=backend,kernel=kernel,outside=outside)
        return th.total_heat[0],th.total_cooling[0],eq,th
    return _scan(evaluate,(lo,hi),n_temperature,thermal_tolerance,derivative_step,derivative_tolerance,maxiter)
