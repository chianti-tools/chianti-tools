"""M12.12.3: velocity-resolved direct observer spectra on common paths.

Energy-integrated Gaussian source bins, independent source identity tracers,
representative-node opacity, no redistribution, no population or thermal update.
"""
from dataclasses import dataclass
import numpy as np
from scipy.special import ndtr, wofz
from .energy import EnergyGrid
from .amr_geometry import _readonly
from .amr_transfer import CellField
from .amr_spectral import (FixedIonicState, HC_EV_A, C_CM_S, H_EV_S, SIGMA_NU,
                           MAX_DOPPLER_FRACTION)
from .amr_scattering import VoigtLine
from .moving_absorption import thermal_width
from .bhw_velocity_profiles import gaussian_bin
from .observer_transfer import ObserverSources, ObserverExtinction, observer_ray, observer_map, RTOL
from .local_emission import FF_TMAX_K

MAX_VALUES = 4_000_000  # bounded cell x tracer x group workspace

def _direction(direction):
    d=np.asarray(direction,float)
    if d.shape!=(3,) or not np.isfinite(d).all() or not np.isclose(np.linalg.norm(d),1,rtol=RTOL,atol=0):
        raise ValueError("unit photon direction required")
    return d

def _velocity(mesh,ids,velocity):
    v=np.asarray(velocity,float)
    if not np.array_equal(ids,mesh.ids) or v.shape!=(mesh.nleaf,3):
        raise ValueError("velocity leaf IDs/order and xyz shape")
    good=np.isfinite(v).all(1)
    good &= np.linalg.norm(np.where(good[:,None],v,0),axis=1)<=MAX_DOPPLER_FRACTION*C_CM_S
    return v,good

@dataclass(frozen=True,eq=False)
class SpectralSources:
    """Component-major grouped source, plus explicit out-of-window and unresolved line power densities."""
    groups: EnergyGrid
    direction: np.ndarray
    sources: ObserverSources
    components: tuple
    tails: np.ndarray  # leaf, line, lower/upper, erg/s/cm3
    unresolved: np.ndarray  # known intrinsic power with unavailable spectral placement
    line_complete: np.ndarray

    def __post_init__(self):
        g=len(self.groups.edges_eV)-1; m=self.sources.mesh; n=len(self.components)
        if n<2 or self.components[-1]!="continuum" or len(set(self.components))!=n or self.sources.names!=tuple(f"{i}:{k}" for i in range(n) for k in bin_names(self.groups)):
            raise ValueError("component identities and grouped source shape")
        object.__setattr__(self,"direction",_readonly(_direction(self.direction)))
        for k,shape in (("tails",(m.nleaf,n-1,2)),("unresolved",(m.nleaf,n-1)),("line_complete",(m.nleaf,n-1))):
            a=np.asarray(getattr(self,k))
            if a.shape!=shape or (k=="line_complete" and a.dtype.kind!="b") or (k!="line_complete" and (not np.isfinite(a).all() or np.any(a<0))):
                raise ValueError("spectral source ledger")
            object.__setattr__(self,k,_readonly(a))

def spectral_sources(lines,grid,direction,velocity_cm_s,leaf_ids,temperature_K,mass_u,wavelength_A,
                     continuum,*,turbulent_b_cm_s=0.,velocity_provenance):
    """One exclusive integrated line source per identity; no Doppler beaming.

    Positive v dot direction blueshifts E. Doppler b includes thermal plus
    microturbulent b (not RMS). Preserve known unresolved intrinsic line power
    separately; do not substitute static velocity or renormalize tails.
    Continuum is independently supplied already on these exact bins.
    """
    if not isinstance(grid,EnergyGrid) or not isinstance(lines,ObserverSources) or not velocity_provenance:
        raise ValueError("identified grouped spectrum and velocity provenance required")
    m=lines.mesh; e=grid.edges_eV; g=len(e)-1; l=len(lines.names)
    if m.nleaf*(l+1)*g>MAX_VALUES:raise ValueError("spectral workspace cap")
    if not isinstance(continuum,ObserverSources) or continuum.mesh is not m or continuum.names!=bin_names(grid):
        raise ValueError("continuum must use exact energy-bin identity and mesh")
    if "continuum" in lines.names:raise ValueError("reserved component name")
    w=np.asarray(wavelength_A,float);mass=np.asarray(mass_u,float);T=np.asarray(temperature_K,float)
    if w.shape!=(l,) or mass.shape!=(l,) or T.shape!=(m.nleaf,) or not np.isfinite(w).all() or np.any(w<=0):
        raise ValueError("line wavelengths, masses and temperatures")
    d=_direction(direction);v,valid=_velocity(m,leaf_ids,velocity_cm_s)
    bv=np.broadcast_to(np.asarray(turbulent_b_cm_s,float),(m.nleaf,))
    width=np.column_stack([thermal_width(T,a,bv) for a in mass])
    valid=valid[:,None]&(width<=MAX_DOPPLER_FRACTION*C_CM_S)
    rest=HC_EV_A/w; center=rest[None,:]*(1+(np.where(valid.any(1)[:,None],v,0)@d)[:,None]/C_CM_S)
    sigma=rest[None,:]*width/C_CM_S/np.sqrt(2)
    # Avoid evaluating unsupported velocities; their known power is unresolved.
    center=np.where(valid,center,rest);sigma=np.where(valid,sigma,1.)
    a=(e[None,None,:]-center[:,:,None])/sigma[:,:,None]
    prob=gaussian_bin(a[:,:,:-1],a[:,:,1:])
    p=np.where(valid,lines.known,0)
    bins=p[:,:,None]*prob
    tails=p[:,:,None]*np.stack((ndtr(a[:,:,0]),ndtr(-a[:,:,-1])),axis=-1)
    un=np.where(valid,0.,lines.known)
    if not np.allclose(bins.sum(2)+tails.sum(2)+un,lines.known,rtol=RTOL,atol=0):
        raise ValueError("finite window line energy closure")
    ok=valid&lines.complete
    known=np.concatenate((bins,continuum.known[:,None,:]),axis=1)
    complete=np.concatenate((np.broadcast_to(ok[:,:,None],bins.shape),continuum.complete[:,None,:]),axis=1)
    names=lines.names+("continuum",)
    flat=ObserverSources(m,tuple(f"{i}:{k}" for i in range(len(names)) for k in bin_names(grid)),
        known.reshape(m.nleaf,-1),complete.reshape(m.nleaf,-1),
        lines.provenance+"; "+velocity_provenance+"; "+continuum.provenance)
    return SpectralSources(grid,d,flat,names,tails,un,ok)

def bin_names(grid):
    """Canonical identity of exact floating point bin boundaries."""
    return tuple(f"{a.hex()}:{b.hex()}" for a,b in zip(grid.edges_eV[:-1],grid.edges_eV[1:]))

def free_free_groups(state,grid,gaunt_path,expected_sha256):
    """Reintegrate the pinned M12.12.1 Gaunt provider in each actual bin.
    No grey rescaling. Nonrelativistic FF only; preserve partial coverage.
    """
    from .bhw_pie_emission import FreeFreeBands
    if not isinstance(state,FixedIonicState) or not isinstance(grid,EnergyGrid) or not expected_sha256:
        raise ValueError("explicit state, grid and pinned Gaunt identity")
    m=state.mesh;s=state.plasma; n=m.nleaf; names=bin_names(grid)
    if n*len(names)>MAX_VALUES:raise ValueError("continuum workspace cap")
    provider=FreeFreeBands(gaunt_path,[(k,a,b) for k,a,b in zip(names,grid.edges_eV[:-1],grid.edges_eV[1:])])
    if provider.sha!=expected_sha256:raise ValueError("Gaunt source differs from accepted identity")
    density=s.hydrogen_density_cm3[:,None]*s.fractions*np.repeat(s.abundance_per_H,np.diff(s.layout.offsets))
    charge=np.zeros((n,max(s.layout.atomic_numbers)+1))
    for z,lo,hi in zip(s.layout.atomic_numbers,s.layout.offsets[:-1],s.layout.offsets[1:]):
        charge[:,:z+1]+=density[:,lo:hi]
    ne=charge@np.arange(charge.shape[1]);use=state.supported&(s.temperature_K<=FF_TMAX_K)
    j=np.zeros((n,len(names)));ok=np.zeros(j.shape,bool)
    if use.any():
        v,c=provider.evaluate(s.temperature_K[use],ne[use],charge[use])
        j[use]=v;ok[use]=c==1
    return ObserverSources(m,names,j,ok,"pinned Sutherland FF "+expected_sha256+"; static continuum frame")

def _bb_profile(state,line,direction):
    if not isinstance(line,VoigtLine) or line.line.mesh is not state.mesh:
        raise ValueError("explicit Voigt line/state identity")
    l=line.line;t=l.transition;s=state.plasma
    if t.Z is None or t.q is None:raise ValueError("ionic identity required")
    ok=l.supported&state.supported
    ion=s.hydrogen_density_cm3*s.fractions[:,s.layout.stage_index(t.Z,t.q)]*s.abundance_per_H[s.layout.atomic_numbers.index(t.Z)]
    if np.any(l.lower_cm3[ok]+l.upper_cm3[ok]>ion[ok]*(1+1e-10)):
        raise ValueError("BB levels exceed ion density")
    rest=HC_EV_A/t.wavelength_A
    center=rest*(1+(l.velocity_cm_s@direction)/C_CM_S)
    width=rest*l.b_cm_s/C_CM_S
    net=l.lower_cm3-t.g_lower/t.g_upper*l.upper_cm3
    return ok,center,width,net

def refine_bb_grid(state,grid,lines,direction,*,samples_per_width=4,max_groups=4096):
    """Bounded union of local core-resolution intervals; wing convergence separate."""
    d=_direction(direction)
    if not 4<=samples_per_width<=64 or max_groups<1:raise ValueError("grid controls")
    base=grid.edges_eV; nodes=[base]
    for line in lines:
        ok,c,b,n=_bb_profile(state,line,d)
        # Group intervals that overlap a core must be no wider than b/4.
        # Include outside-edge padding to avoid large cells straddling a core.
        use=ok&(n>0)&(c+7*b>base[0])&(c-7*b<base[-1])
        if use.any():
            lo=max(base[0],float(np.min(c[use]-7*b[use])))
            hi=min(base[-1],float(np.max(c[use]+7*b[use])))
            count=max(1,int(np.ceil((hi-lo)/np.min(b[use])*samples_per_width)))
            if count>max_groups:raise ValueError("BB refinement group cap")
            nodes.append(np.linspace(lo,hi,count+1))
    e=np.unique(np.concatenate(nodes))
    if len(e)-1>max_groups:raise ValueError("BB refinement group cap")
    return EnergyGrid(e)

def moving_bb_samples(state,grid,lines,direction):
    """Voigt midpoint BB extinction on common observer bins; no redistribution.
    Explicit population and ground-state approximation provenance retained by callers.
    """
    d=_direction(direction);e=grid.edges_eV;mid=np.sqrt(e[:-1])*np.sqrt(e[1:]);m=state.mesh
    if m.nleaf*len(mid)>MAX_VALUES:raise ValueError("BB workspace cap")
    out=np.zeros((m.nleaf,len(mid)));supported=np.ones(m.nleaf,bool);seen=set()
    for line in lines:
        ok,c,b,n=_bb_profile(state,line,d); t=line.line.transition
        key=(t.Z,t.q,t.lower,t.upper,t.wavelength_A)
        if key in seen:raise ValueError("duplicate BB transition")
        seen.add(key);supported &= ok
        for i in np.flatnonzero(ok&(n>0)):
            band=(e[:-1]<c[i]+6*b[i])&(e[1:]>c[i]-6*b[i])
            if np.any(np.diff(e)[band]>b[i]/4*(1+1e-8)):
                raise ValueError("unresolved moving BB core")
            a=H_EV_S*line.damping_s/(4*np.pi*b[i])
            out[i]+=n[i]*t.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b[i])*np.real(wofz((mid-c[i])/b[i]+1j*a))
    return CellField(m,out,supported)

@dataclass(frozen=True,eq=False)
class SpectralExtinction:
    """Observer coefficients tied to exact group edges and photon direction."""
    groups: EnergyGrid
    direction: np.ndarray
    extinction: ObserverExtinction

    def __post_init__(self):
        if not isinstance(self.groups,EnergyGrid) or not isinstance(self.extinction,ObserverExtinction):
            raise ValueError("explicit energy grid and extinction required")
        if self.extinction.bound_free.values.shape[1]!=len(self.groups.edges_eV)-1:
            raise ValueError("extinction group shape")
        object.__setattr__(self,"direction",_readonly(_direction(self.direction)))

def _expand(s,x,incident,foreground_tau,foreground_supported):
    n=len(s.components);g=len(s.groups.edges_eV)-1;m=s.sources.mesh
    if not isinstance(x,SpectralExtinction) or not np.array_equal(x.groups.edges_eV,s.groups.edges_eV) or not np.array_equal(x.direction,s.direction):
        raise ValueError("exact spectral extinction grid/direction identity required")
    x=x.extinction
    if any(f.mesh is not m or f.values.shape!=(m.nleaf,g) for f in x.fields):
        raise ValueError("spectral extinction mesh/bin shape")
    xx=ObserverExtinction(*(CellField(m,np.tile(f.values,(1,n)),np.tile(f.supported,(1,n))) for f in x.fields),x.provenance)
    inc=np.zeros((n,g))
    if incident is not None:
        if np.asarray(incident).shape!=(g,):raise ValueError("incident grouped shape")
        inc[-1]=incident  # one boundary source only, never duplicated per line
    def fg(a):
        if a is None:return None
        if np.asarray(a).shape!=(3,g):raise ValueError("foreground spectral shape")
        return np.tile(a,(1,n))
    return xx,dict(incident=inc.ravel(),foreground_tau=fg(foreground_tau),foreground_supported=fg(foreground_supported))

def _unpack(s,r):
    n=len(s.components);g=len(s.groups.edges_eV)-1
    out=dict(r)
    for k in ("intrinsic_known","known_before_foreground","known_emergent","emergent","internal_removed","foreground_removed","closure","complete","intrinsic_complete"):
        a=r[k];out[k]=a.reshape(*a.shape[:-1],n,g)
    # Boundary + local emission, then all independent tracers, in same bins.
    out["total_known"]=out["known_emergent"].sum(axis=(-3,-2))
    out["total_complete"]=out["complete"].all(axis=(-3,-2))
    out["total"]=np.where(out["total_complete"],out["total_known"],np.nan)
    out["components"]=s.components;out["energy_edges_eV"]=s.groups.edges_eV
    return out

def spectral_observer_ray(path,sources,extinction,*,incident=None,foreground_tau=None,foreground_supported=None):
    if not np.allclose(path.ray.direction,sources.direction,rtol=0,atol=RTOL):
        raise ValueError("source spectrum must be prepared for this ray direction")
    x,kw=_expand(sources,extinction,incident,foreground_tau,foreground_supported)
    return _unpack(sources,observer_ray(path,sources.sources,x,**kw))

def spectral_observer_map(index,sources,extinction,h_edges,v_edges,*,axis=2,sign=1,
                         incident=None,foreground_tau=None,foreground_supported=None,**kwargs):
    if axis not in (0,1,2) or sign not in (-1,1) or not np.array_equal(sources.direction,np.eye(3)[axis]*sign):
        raise ValueError("source spectrum must be prepared for this axial direction")
    x,kw=_expand(sources,extinction,incident,foreground_tau,foreground_supported)
    return _unpack(sources,observer_map(index,sources.sources,x,h_edges,v_edges,axis=axis,sign=sign,**kw,**kwargs))

def finite_window_ew(grid,feature,continuum):
    """Signed EW: positive absorption, negative emission. No extrapolated tails.
    Ratio of group-mean intensities; NaN if any bin lacks positive continuum.
    """
    e=grid.edges_eV;a=np.asarray(feature,float);b=np.asarray(continuum,float)
    if a.shape!=b.shape or a.shape!=(len(e)-1,):raise ValueError("same finite window required")
    if not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(a<0) or np.any(b<=0):
        return dict(ew_eV=float("nan"),ew_A=float("nan"),complete=False)
    with np.errstate(over="ignore",invalid="ignore"):
        deficit=1-a/b
        ew_eV=float(deficit@np.diff(e));ew_A=float(deficit@(HC_EV_A*(1/e[:-1]-1/e[1:])))
    if not np.isfinite([ew_eV,ew_A]).all():
        return dict(ew_eV=float("nan"),ew_A=float("nan"),complete=False)
    return dict(ew_eV=ew_eV,ew_A=ew_A,complete=True)
