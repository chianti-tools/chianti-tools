"""Ground-state bound-free kernels for a prescribed radiation/plasma state.

Verner & Yakovlev (1995), A&AS 109, 125; Verner et al. (1996), ApJ 465, 487.
Native point sampling; a group represents photons at its geometric midpoint.
Primary photoelectron kinetic energy is not net heat (no Auger or secondaries).
No equilibrium, transfer, cross-section extrapolation or missing-fit substitution.
"""
from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType
import ctypes as ct
import hashlib
import operator
import numpy as np
from .state import IonLayout, PlasmaState, RadiationField, _array, _integer
from .energy import EnergyGrid
from .sed import EV_ERG
from .native import _load, _D, _I, _DW, _N

MAX_ENERGY_EV = 100000.0

def _native(library):
    lib,_ = _load(library)
    try:
        lib.ct_rt_spectral_version.argtypes=[]
        lib.ct_rt_spectral_version.restype=ct.c_int
        if lib.ct_rt_spectral_version()!=1:
            raise RuntimeError('unsupported spectral extension')
        lib.ct_rt_verner.argtypes=[_N,_D,_D,ct.c_int32,ct.c_int32,_DW]
        lib.ct_rt_opacity.argtypes=[_N,_N,_N,_N,_I,_D,_D,_D,_D,_DW,ct.c_int32]
        lib.ct_rt_spectral_rates.argtypes=[_N,_N,_N,_D,_D,_D,_DW,_DW,ct.c_int32]
        lib.ct_rt_volume_rates.argtypes=[_N,_N,_N,_N,_I,_D,_D,_D,_D,_D,_D,_DW,_DW,ct.c_int32]
        lib.ct_rt_spectral_moment_rates.argtypes=[_N,_N,_N,_D,_D,_D,_D,_D,_DW,_DW,ct.c_int32]
        lib.ct_rt_volume_moment_rates.argtypes=[_N,_N,_N,_N,_I,_D,_D,_D,_D,_D,_D,_D,_D,_DW,_DW,ct.c_int32]
        for name in ('ct_rt_verner','ct_rt_opacity','ct_rt_spectral_rates','ct_rt_volume_rates','ct_rt_spectral_moment_rates','ct_rt_volume_moment_rates'):
            getattr(lib,name).restype=ct.c_int
    except AttributeError as exc:
        raise RuntimeError('M12.3 spectral extension unavailable; rebuild make rt OPENMP=1') from exc
    return lib

def _check(code):
    if code: raise ValueError(f'native spectral kernel rejected call (code {code})')

def _threads(threads):
    if isinstance(threads,(bool,np.bool_)): raise ValueError('invalid threads')
    t=operator.index(threads)
    if not 1<=t<=1024: raise ValueError('threads must be in 1..1024')
    return t

def _fit(lib, energies, params, kind, l=0):
    e=np.ascontiguousarray(energies,dtype=float)
    out=np.empty_like(e)
    if e.size: _check(lib.ct_rt_verner(e.size,e,np.asarray(params,dtype=float),kind,l,out))
    return out

class PhotoCrossSections:
    """Read exact Verner fits from an explicit atomic root.

    Hybrid selects V96 below its upper bound and V95 subshell sum above it;
    at the boundary use the high-energy branch (except at the global cap).
    Subshell mode uses only V95. No smoothing of the discontinuities. V96
    excess uses its outer threshold; V95 excess uses each shell threshold.
    Restrict to <=100 keV (V95 published comparison range). For bare nuclei
    return physical zeros; missing bound stages raise.
    """
    def __init__(self, atomic_root):
        root=Path(atomic_root)
        p95=root/'photo/verner95/table1.dat'; p96=root/'photo/verner96/photo.dat'
        if not p95.is_file(): p95=root/'heating/verner95/table1.dat'
        if not p96.is_file(): p96=root/'heating/verner96/photo.dat'
        a=np.loadtxt(p95,ndmin=2); b=np.loadtxt(p96,ndmin=2)
        if a.shape[1]!=10 or b.shape[1]!=11 or not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError('invalid Verner table format')
        self.source_sha256=MappingProxyType({'verner95':hashlib.sha256(p95.read_bytes()).hexdigest(),'verner96':hashlib.sha256(p96.read_bytes()).hexdigest()})
        partial={}; total={}; seen=set()
        for row in a:
            z,n,s,l=map(int,row[:4]); eth,e0,sig,ya,p,yw=row[4:]
            if tuple(row[:4])!=(z,n,s,l) or not 1<=n<=z<=30 or not 1<=s<=4 or not 0<=l<s or min(eth,e0,sig,ya,p)<=0 or eth>MAX_ENERGY_EV or yw<0 or (z,n,s,l) in seen:
                raise ValueError('invalid or duplicate V95 fit')
            seen.add((z,n,s,l))
            partial.setdefault((z,z-n),[]).append((s,l,(eth,MAX_ENERGY_EV,e0,sig,ya,p,yw,0.,0.)))
        for row in b:
            z,n=map(int,row[:2]); eth,emax,e0,sig,ya,p,yw,y0,y1=row[2:]
            if tuple(row[:2])!=(z,n) or not 1<=n<=z<=30 or not 0<eth<emax<=MAX_ENERGY_EV or min(e0,sig,ya,p)<=0 or min(yw,y0,y1)<0 or (z,z-n) in total:
                raise ValueError('invalid or duplicate V96 fit')
            total[z,z-n]=tuple(row[2:])
        self._partial=MappingProxyType({k:tuple(v) for k,v in partial.items()})
        self._total=MappingProxyType(total)

    def thresholds(self,layout,*,model='hybrid'):
        """Return all shell thresholds plus relevant hybrid switches in eV."""
        if not isinstance(layout,IonLayout) or model not in ('hybrid','subshell'): raise ValueError('invalid layout/model')
        edges=[]
        for z in layout.atomic_numbers:
            for q in range(z):
                rows=self._partial.get((z,q))
                if not rows: raise ValueError(f'missing subshell fits for Z={z}, q={q}')
                edges.extend(p[0] for _,_,p in rows)
                if model=='hybrid' and (z,q) in self._total: edges.extend(self._total[z,q][:2])
        return np.unique(edges)

    def evaluate(self,Z,q,energy_eV,*,model='hybrid',library=None):
        """Return cross section [cm²], primary excess kernel [erg cm²] at nodes."""
        z,q=_integer(Z),_integer(q)
        e=_array(energy_eV,1,'energy_eV')
        if not 1<=z<=30 or not 0<=q<=z or model not in ('hybrid','subshell') or np.any(e<=0) or np.any(e>MAX_ENERGY_EV): raise ValueError('unsupported ion/model/energy; require H..Zn and 0<E<=100 keV')
        sigma=np.zeros(e.size); heat=np.zeros(e.size)
        if q==z: return sigma,heat
        rows=self._partial.get((z,q))
        if not rows: raise ValueError(f'missing subshell fits for Z={z}, q={q}')
        lib=_native(library)
        total=self._total.get((z,q)) if model=='hybrid' else None
        low=e<total[1] if total is not None else np.zeros(e.size,dtype=bool)
        if total is not None:
            sigma[low]=_fit(lib,e[low],total,96)
            heat[low]=sigma[low]*np.maximum(e[low]-total[0],0)*EV_ERG
        for _,l,p in rows:
            v=_fit(lib,e[~low],p,95,l)
            sigma[~low]+=v
            heat[~low]+=v*np.maximum(e[~low]-p[0],0)*EV_ERG
        if not np.isfinite(sigma).all() or not np.isfinite(heat).all(): raise ValueError('nonfinite cross section')
        return sigma,heat

    def kernels(self,layout,grid,*,model='hybrid',library=None):
        """Build reusable kernels on an edge-aligned grid; no SED in the table.

        All absorption edges and hybrid switches within the band must be group
        boundaries. Use grid.with_thresholds(data.thresholds(layout)) first.
        """
        if not isinstance(grid,EnergyGrid): raise TypeError('expected EnergyGrid')
        edges=grid.edges_eV
        if edges[-1]>MAX_ENERGY_EV: raise ValueError('spectral kernels limited to 100 keV; choose a supported band explicitly')
        expected=grid.with_thresholds(self.thresholds(layout,model=model)).edges_eV
        if not np.array_equal(edges,expected): raise ValueError('insert atomic thresholds and switches before grouping radiation')
        nodes=np.sqrt(edges[:-1])*np.sqrt(edges[1:])
        sigma=[]; heat=[]
        for z in layout.atomic_numbers:
            for q in range(z+1):
                s,h=self.evaluate(z,q,nodes,model=model,library=library); sigma.append(s); heat.append(h)
        return SpectralKernels(layout,grid,sigma,heat,model,tuple(sorted(self.source_sha256.items())))

@dataclass(frozen=True)
class SpectralKernels:
    """Source-independent midpoint kernels in packed charge/group ordering."""
    layout: IonLayout
    grid: EnergyGrid
    sigma_cm2: np.ndarray
    primary_excess_erg_cm2: np.ndarray
    model: str
    source_sha256: tuple=()
    primary_excess_lower_erg_cm2: np.ndarray = field(init=False,repr=False)
    def __post_init__(self):
        if not isinstance(self.layout,IonLayout) or not isinstance(self.grid,EnergyGrid) or self.model not in ('hybrid','subshell'): raise ValueError('invalid kernel metadata')
        s=_array(self.sigma_cm2,2,'sigma_cm2'); h=_array(self.primary_excess_erg_cm2,2,'primary_excess_erg_cm2')
        if s.shape!=(self.layout.nstages,len(self.grid.edges_eV)-1) or h.shape!=s.shape or np.any(s<0) or np.any(h<0) or self.grid.edges_eV[-1]>MAX_ENERGY_EV: raise ValueError('invalid kernel arrays')
        if np.any(s[np.array(self.layout.offsets[1:])-1]) or np.any(h[np.array(self.layout.offsets[1:])-1]): raise ValueError('bare ion kernels must be zero')
        e=self.grid.edges_eV; mid=np.sqrt(e[:-1])*np.sqrt(e[1:])
        shift=s*(mid-e[:-1])*EV_ERG
        lower=h-shift
        # Active thresholds must be at or below the lower group edge. Only
        # subtractive roundoff (not a physically negative kernel) is clipped.
        if np.any(lower < -1e-12*np.maximum(h,shift)) or np.any(h>s*mid*EV_ERG*(1+1e-12)):
            raise ValueError('invalid primary kernel for edge-aligned groups')
        lower=np.maximum(lower,0.); lower.setflags(write=False)
        object.__setattr__(self,'sigma_cm2',s); object.__setattr__(self,'primary_excess_erg_cm2',h)
        object.__setattr__(self,'primary_excess_lower_erg_cm2',lower)

    def _shape(self):
        ns,ng=self.layout.nstages,len(self.grid.edges_eV)-1
        if self.sigma_cm2.shape!=(ns,ng) or self.primary_excess_erg_cm2.shape!=(ns,ng) or self.primary_excess_lower_erg_cm2.shape!=(ns,ng): raise ValueError('kernel dimensions changed')
        return ns,ng

    def opacity(self,state,*,threads=1,library=None):
        """Bound-free absorption coefficient [cm^-1], shape (cells,groups)."""
        ns,ng=self._shape()
        if not isinstance(state,PlasmaState) or state.layout!=self.layout: raise ValueError('plasma layout mismatch')
        z=np.asarray(self.layout.atomic_numbers,dtype=np.int32); nc=state.temperature_K.size
        if state.fractions.shape!=(nc,ns) or state.hydrogen_density_cm3.shape!=(nc,) or state.abundance_per_H.shape!=(len(z),): raise ValueError('plasma dimensions changed')
        out=np.empty((nc,ng)); lib=_native(library)
        _check(lib.ct_rt_opacity(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,self.sigma_cm2,out,_threads(threads)))
        return out

    def rates(self,field,*,threads=1,library=None):
        """Return per-ion absorption rate [s^-1], primary excess [erg/s/ion].

        These are photon absorption events, not charge-transition rates with
        Auger branching. Primary kinetic energy is not total deposited heat.
        If the field includes the optional energy moment, evaluate the primary
        excess using that moment while holding cross sections at group midpoints.
        """
        ns,ng=self._shape()
        if not isinstance(field,RadiationField) or not np.array_equal(field.energy_edges_eV,self.grid.edges_eV): raise ValueError('radiation grid mismatch')
        nc=field.photon_intensity_cm2_s.shape[0]
        if field.photon_intensity_cm2_s.shape!=(nc,ng): raise ValueError('radiation dimensions changed')
        r=np.empty((nc,ns)); h=np.empty_like(r); lib=_native(library)
        if field.energy_intensity_erg_cm2_s is None:
            _check(lib.ct_rt_spectral_rates(nc,ns,ng,field.photon_intensity_cm2_s,self.sigma_cm2,self.primary_excess_erg_cm2,r,h,_threads(threads)))
        else:
            if field.energy_intensity_erg_cm2_s.shape!=(nc,ng): raise ValueError('energy intensity dimensions changed')
            _check(lib.ct_rt_spectral_moment_rates(nc,ns,ng,field.photon_intensity_cm2_s,field.energy_intensity_erg_cm2_s,self.grid.edges_eV,self.sigma_cm2,self.primary_excess_lower_erg_cm2,r,h,_threads(threads)))
        return r,h

    def volume_rates(self,state,field,*,threads=1,library=None):
        """Return total absorption events [cm^-3 s^-1] and primary excess
        [erg cm^-3 s^-1] without allocating per-ion output. Cell-local supplied
        radiation and plasma states only; no net thermal heating assumption.
        """
        ns,ng=self._shape()
        if not isinstance(state,PlasmaState) or state.layout!=self.layout: raise ValueError('plasma layout mismatch')
        z=np.asarray(self.layout.atomic_numbers,dtype=np.int32); nc=state.temperature_K.size
        if state.fractions.shape!=(nc,ns) or state.hydrogen_density_cm3.shape!=(nc,) or state.abundance_per_H.shape!=(len(z),): raise ValueError('plasma dimensions changed')
        if not isinstance(field,RadiationField) or not np.array_equal(field.energy_edges_eV,self.grid.edges_eV) or field.photon_intensity_cm2_s.shape!=(nc,ng): raise ValueError('radiation grid/cell mismatch')
        absorption=np.empty(nc); primary=np.empty(nc); lib=_native(library)
        if field.energy_intensity_erg_cm2_s is None:
            _check(lib.ct_rt_volume_rates(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,field.photon_intensity_cm2_s,self.sigma_cm2,self.primary_excess_erg_cm2,absorption,primary,_threads(threads)))
        else:
            if field.energy_intensity_erg_cm2_s.shape!=(nc,ng): raise ValueError('energy intensity dimensions changed')
            _check(lib.ct_rt_volume_moment_rates(nc,len(z),ns,ng,z,state.abundance_per_H,state.hydrogen_density_cm3,state.fractions,field.photon_intensity_cm2_s,field.energy_intensity_erg_cm2_s,self.grid.edges_eV,self.sigma_cm2,self.primary_excess_lower_erg_cm2,absorption,primary,_threads(threads)))
        return absorption,primary
