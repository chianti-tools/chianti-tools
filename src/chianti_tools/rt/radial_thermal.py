"""M12.7d reference isochoric thermal coupling of direct radial PIE.

Each trial re-solves the accepted branch/feedback transport for one shell
with its incident moments held fixed. Only roots of the explicit partial
electron thermal ledger are returned; this is not radiation hydrodynamics.
"""
from dataclasses import dataclass, replace
import math
import numpy as np
from .radial_branches import PreparedBranchRadial, solve_branch_radial
from .radial_transport import SphericalShellGrid
from .energy import GroupedSED
from .state import RadiationField, _array
from .electron_rates import ElectronRateTable
from .cooling_table import ModernCoolingNodes, WARM_LAYOUT
from .cooling_total import prepare_modern_cooling_total
from .cooling_evaluation import evaluate_modern_cooling_table
from .compton import ComptonRadiation, compton_rates
from .radial_native import _integer

@dataclass(frozen=True)
class RadialThermalTrial:
    temperature_K: float
    heating: float
    cooling: float

    @property
    def net_power(self):
        return self.heating-self.cooling

    @property
    def residual(self):
        scale=self.heating+self.cooling
        return abs(self.net_power)/scale if scale else None

@dataclass(frozen=True)
class RadialThermalRoot:
    temperature_K: float
    bracket_K: tuple
    crossing: str
    residual: float

@dataclass(frozen=True)
class ShellThermalSearch:
    scan_temperatures_K: tuple
    trials: tuple
    roots: tuple
    selected: RadialThermalRoot

@dataclass(frozen=True)
class RadialThermalResult:
    radial: object   # accepted BranchRadialResult, final global re-march
    hydro_temperature_K: np.ndarray
    temperature_K: np.ndarray  # vacuum NaN; internal state retains hydro T
    valid_plasma: np.ndarray
    thermal_root_mask: np.ndarray
    photo_heat: np.ndarray  # erg cm^-3 s^-1, all powers below same units
    compton_heat: np.ndarray
    compton_cooling: np.ndarray
    modern_cooling: object  # final six-process ledger and all coverage masks
    total_heat: np.ndarray
    total_cooling: np.ndarray
    net_power: np.ndarray
    thermal_residual: np.ndarray # NaN for vacuum or zero-total-power hydro diagnostic
    thermal_search: tuple  # None for vacuum and fixed-hydro-T mode
    mode: str
    root_policy: str
    compton_backend: str
    native_cooling_relative_error: float
    omitted_channels: tuple

def _search(evaluate, bounds, nscan, tolerance, maxiter, policy, hydro):
    """Finite scan of sign-changing roots; no tangent/completeness claim."""
    lo,hi=bounds
    grid=np.geomspace(lo,hi,nscan);grid[0]=lo;grid[-1]=hi
    cache={}
    def get(t):
        t=float(t)
        if t not in cache:
            h,c=evaluate(t);h,c=float(h),float(c)
            if not all(math.isfinite(v) and v>=0 for v in (h,c,h+c)):
                raise ValueError("invalid thermal powers")
            row=RadialThermalTrial(t,h,c)
            if row.residual is None:
                raise ValueError("degenerate zero thermal power; no determined root")
            cache[t]=row
        return cache[t]
    rows=[get(t) for t in grid]
    roots=[]
    for i,row in enumerate(rows):
        if row.net_power==0:
            if i and i+1<len(rows) and rows[i-1].net_power!=0 and rows[i+1].net_power!=0 and (rows[i-1].net_power>0)!=(rows[i+1].net_power>0):
                kind="heating_to_cooling" if rows[i-1].net_power>0 else "cooling_to_heating"
            else:kind="sampled_zero"
            roots.append(RadialThermalRoot(row.temperature_K,(row.temperature_K,row.temperature_K),kind,0.))
    for l,r in zip(rows[:-1],rows[1:]):
        if l.net_power==0 or r.net_power==0 or (l.net_power>0)==(r.net_power>0):
            continue
        bracket=(l.temperature_K,r.temperature_K)
        kind="heating_to_cooling" if l.net_power>0 else "cooling_to_heating"
        for _ in range(maxiter):
            m=get(math.exp((math.log(l.temperature_K)+math.log(r.temperature_K))/2))
            if m.residual<=tolerance:
                roots.append(RadialThermalRoot(m.temperature_K,bracket,kind,m.residual));break
            if not l.temperature_K<m.temperature_K<r.temperature_K:
                raise ValueError("thermal root resolution exhausted")
            if (m.net_power>0)==(l.net_power>0):l=m
            else:r=m
        else:raise ValueError("thermal root iteration budget exhausted")
    roots.sort(key=lambda x:x.temperature_K)
    if not roots:raise ValueError("no detected thermal root in strict temperature domain")
    if policy=="unique":
        if len(roots)!=1:raise ValueError("multiple detected thermal roots; explicit selection required")
        selected=roots[0]
    elif policy=="lowest":selected=roots[0]
    elif policy=="highest":selected=roots[-1]
    else:selected=min(roots,key=lambda x:(abs(math.log(x.temperature_K)-math.log(hydro)),x.temperature_K))
    return ShellThermalSearch(tuple(map(float,grid)),tuple(cache.values()),tuple(roots),selected)

def _relative(a,b):
    scale=np.maximum(abs(a),abs(b))
    return np.divide(abs(a-b),scale,out=np.zeros_like(scale),where=scale>0)

def solve_radial_thermal(prepared,shells,source,hydro_temperature_K,hydrogen_density_cm3,
        abundance_per_H,rates,cooling_nodes,*,mode,allow_partial_cooling,
        compton_backend,temperature_bounds_K=None,root_policy="unique",
        scan_points=9,thermal_tolerance=1e-6,thermal_maxiter=64,
        threads=1,library=None,branch_options=None):
    """Fixed-density thermal equilibrium or unchanged hydro-T diagnostics.

    Requires the entire qualified warm ten-element layout. Explicitly accepts
    the low-density partial CEL/DI/EA/RR/DR/ff model and optional grouped
    Thomson exchange (local diagnostic, no redistribution). The caller must
    verify cooling provenance (e.g. load_modern_cooling_cache). No fallback,
    no extrapolation, no pressure evolution, no GF2012 summation. All
    nonvacuum shells must have a selected root in equilibrium mode.
    Detected crossings are not a complete census or dynamical stability
    classification. Ties for nearest_hydro choose the lower root.
    """
    if not isinstance(prepared,PreparedBranchRadial) or not isinstance(shells,SphericalShellGrid) or not isinstance(source,GroupedSED):
        raise TypeError("require prepared branch transport, shells and source")
    if not isinstance(cooling_nodes,ModernCoolingNodes) or not isinstance(rates,ElectronRateTable) or prepared.layout!=WARM_LAYOUT or rates.layout!=WARM_LAYOUT:
        raise ValueError("require matching full ten-element warm layout")
    if allow_partial_cooling is not True:raise ValueError("explicit partial cooling opt-in required")
    if mode not in ("equilibrium","hydro_T"):raise ValueError("explicit thermal mode required")
    if compton_backend not in ("none","thomson"):raise ValueError("explicit Compton backend required")
    if root_policy not in ("unique","lowest","highest","nearest_hydro"):raise ValueError("invalid root policy")
    scan_points=_integer(scan_points,"scan_points",3,1001)
    thermal_maxiter=_integer(thermal_maxiter,"thermal_maxiter",1,1000)
    threads=_integer(threads,"threads",1,1024)
    if isinstance(thermal_tolerance,(bool,np.bool_)) or not np.isfinite(thermal_tolerance) or not 1e-8<=thermal_tolerance<=1e-6:
        raise ValueError("invalid thermal tolerance")
    T=_array(hydro_temperature_K,1,"hydro temperature")
    nh=_array(hydrogen_density_cm3,1,"hydrogen density")
    a=_array(abundance_per_H,1,"abundance")
    n=shells.nshells
    if T.shape!=(n,) or nh.shape!=(n,) or a.shape!=(10,) or np.any(T<=0) or np.any(nh<0) or np.any(a<=0) or a[0]!=1:
        raise ValueError("invalid shell inputs")
    lower=max(float(rates.temperature_K[0]),float(cooling_nodes.temperature_K[0]))
    upper=min(float(rates.temperature_K[-1]),float(cooling_nodes.temperature_K[-1]))
    if not lower<upper:raise ValueError("no overlapping thermal domains")
    # Vacuum internal states must also stay in the accepted rate/cooling domains.
    if np.any((T[nh==0]<lower)|(T[nh==0]>upper)):
        raise ValueError("vacuum placeholder temperature outside prepared domains")
    if mode=="hydro_T" and np.any((T<lower)|(T>upper)):
        raise ValueError("hydro temperature outside prepared thermal domains")
    bounds=(lower,upper) if temperature_bounds_K is None else tuple(map(float,temperature_bounds_K))
    if len(bounds)!=2 or not lower<=bounds[0]<bounds[1]<=upper:
        raise ValueError("thermal bounds outside overlapping strict domains")
    opts=dict(branch_options or {})
    allowed={"tolerance","damping","max_iterations","feedback_damping","feedback_maxiter","max_output_bytes"}
    if set(opts)-allowed:raise ValueError("unsupported branch options; thermal feedback must remain enabled")
    lib=library if library is not None else prepared.energy.library
    grid=SphericalShellGrid(shells.faces_cm);Tfinal=T.copy();searches=[None]*n
    with prepare_modern_cooling_total(cooling_nodes,library=lib) as table:
        def powers(rad,g):
            cooling=table.evaluate(rad.state,threads=threads)
            ne=rad.electron_density_cm3
            if np.max(_relative(ne,cooling.electron_density_cm3))>1e-8:
                raise ValueError("cooling/ionization charge mismatch")
            h=rad.energy.heat_erg_s/g.volumes_cm3
            if np.any((rad.energy.heat_erg_s>0)&(h==0)):
                raise ValueError("nonrepresentable volumetric photo heat")
            if compton_backend=="thomson":
                field=RadiationField(prepared.grid.edges_eV,rad.radiation.photon.mean_flux,rad.radiation.energy.mean_flux)
                c=compton_rates(rad.state.temperature_K,ne,ComptonRadiation.from_field(field),backend="thomson")
                ch,cc=c.heating,c.cooling
            else:ch=cc=np.zeros_like(ne)
            heat=h+ch;loss=cooling.total_cooling+cc
            if not all(np.isfinite(v).all() and np.all(v>=0) for v in (h,ch,cc,heat,loss,heat+loss)):
                raise ValueError("invalid thermal powers")
            return h,ch,cc,heat,loss,cooling
        def march(g,s,t,d):
            return solve_branch_radial(prepared,g,s,t,d,a,rates,threads=threads,library=lib,**opts)
        if mode=="equilibrium":
            incident=source
            for i in range(n):
                local=SphericalShellGrid(grid.faces_cm[i:i+2])
                if nh[i]==0:continue # exact vacuum transmission; no thermal root
                def trial(t):
                    rr=march(local,incident,[t],nh[i:i+1])
                    _,_,_,h,c,_=powers(rr,local)
                    return h[0],c[0]
                try:
                    search=_search(trial,bounds,scan_points,thermal_tolerance*.25,thermal_maxiter,root_policy,T[i])
                    Tfinal[i]=search.selected.temperature_K
                    rr=march(local,incident,Tfinal[i:i+1],nh[i:i+1])
                    incident=GroupedSED(prepared.grid,rr.radiation.energy.escaped,rr.radiation.photon.escaped)
                    searches[i]=search
                except (ValueError,RuntimeError,ArithmeticError) as exc:
                    raise ValueError(f"thermal shell {i}: {exc}") from exc
        # Verify actual final global native moments and thermal closure, rather
        # than relying on independently accepted trial temperatures alone.
        final=march(grid,source,Tfinal,nh)
        h,ch,cc,heat,cool,total=powers(final,grid)
        resolved=evaluate_modern_cooling_table(cooling_nodes,final.state,backend="native",threads=threads,library=lib)
        err=float(np.max(_relative(resolved.total_cooling,total.total_cooling)))
        if err>1e-10 or np.max(_relative(resolved.electron_density_cm3,total.electron_density_cm3))>1e-10:
            raise ValueError("final total/process cooling mismatch")
    if mode=="equilibrium":
        # Frozen M12.7c labels supplied temperatures as hydro. Preserve
        # the distinction for all downstream synthesis users.
        final=replace(final,state=replace(final.state,temperature_origin="external"))
    valid=final.valid_plasma
    roots=valid.copy() if mode=="equilibrium" else np.zeros(n,bool)
    residual=np.divide(abs(heat-cool),heat+cool,out=np.full(n,np.nan),where=valid&(heat+cool>0))
    if np.any(roots&(~np.isfinite(residual)|(residual>thermal_tolerance))):
        raise ValueError("global re-march thermal residual failed")
    if any(np.any(v[~valid]!=0) for v in (heat,cool,h,ch,cc)):
        raise ValueError("nonzero vacuum thermal power")
    masked=Tfinal.copy();masked[~valid]=np.nan
    net=heat-cool
    for v in (T,masked,roots,h,ch,cc,heat,cool,net,residual):v.setflags(write=False)
    omitted=tuple(k for k in final.omitted_channels if k!="thermal_balance" or mode=="hydro_T")+("finite_density_cooling","cold_cooling","hydrodynamic_work","external_mechanical_heating")
    if compton_backend=="none":omitted+=("compton_exchange",)
    return RadialThermalResult(final,T,masked,valid,roots,h,ch,cc,resolved,heat,cool,net,residual,tuple(searches),mode,root_policy,compton_backend,err,omitted)
