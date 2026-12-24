"""M12.9.2 direct fixed-state spectral absorption on Cartesian leaf paths.

Accepted Verner ground-state continuum; optional explicitly supplied level
populations and Doppler lines. Independent group midpoint coefficients with
exact incident photon and energy moments. No PIE, emission, scattering, or
thermal update. Only intersected rows are contracted into group coefficients.
"""
from dataclasses import dataclass
from pathlib import Path
import hashlib
import operator
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex, _readonly
from .amr_rays import Ray, RayPath, trace_ray
from .state import PlasmaState
from .energy import EnergyGrid, GroupedSED
from .radial_opacity import PreparedIonicOpacity

# Gaussian-cgs integrated absorption cross section pi e^2/(m_e c).
C_CM_S = 2.99792458e10
H_EV_S = 4.135667696e-15
HC_EV_A = H_EV_S*C_CM_S*1e8
SIGMA_NU = 2.654008856e-2  # cm^2 Hz
MAX_DOPPLER_FRACTION = .01
TOL = 2e-12


def _mask(value, n):
    if value is None:
        return _readonly(np.ones(n, bool))
    a = np.asarray(value)
    if a.shape != (n,) or a.dtype.kind != 'b':
        raise ValueError('expected boolean per-leaf support mask')
    return _readonly(a)


def _field(value, n, ok, name, *, positive=False, signed=False):
    v = np.asarray(value, float)
    if v.shape != (n,) or not np.isfinite(v[ok]).all():
        raise ValueError(f'invalid {name}')
    if (positive and np.any(v[ok] <= 0)) or (not positive and not signed and np.any(v[ok] < 0)):
        raise ValueError(f'invalid {name}')
    return _readonly(np.where(ok, v, np.nan))


@dataclass(frozen=True, eq=False)
class FixedIonicState:
    mesh: LeafMesh
    plasma: PlasmaState
    leaf_ids: np.ndarray
    supported: np.ndarray | None = None

    def __post_init__(self):
        if not isinstance(self.mesh, LeafMesh) or not isinstance(self.plasma, PlasmaState):
            raise TypeError('mesh and PlasmaState required')
        ids = np.asarray(self.leaf_ids)
        if ids.dtype.kind not in 'iu' or not np.array_equal(ids, self.mesh.ids):
            raise ValueError('population rows must match mesh leaf IDs in order')
        s = self.plasma
        if len(s.temperature_K) != self.mesh.nleaf:
            raise ValueError('population row count mismatch')
        # Validate/copy state even if caller had re-enabled NumPy writes.
        object.__setattr__(self, 'plasma', PlasmaState(s.layout, s.temperature_K,
            s.hydrogen_density_cm3, s.abundance_per_H, s.fractions, s.temperature_origin))
        object.__setattr__(self, 'leaf_ids', _readonly(ids))
        object.__setattr__(self, 'supported', _mask(self.supported, self.mesh.nleaf))


@dataclass(frozen=True)
class AbsorptionTransition:
    """Vacuum wavelength, lower/upper statistical weight, absorption f_lu."""
    wavelength_A: float
    f_lu: float
    g_lower: float
    g_upper: float
    provenance: str
    Z: int | None = None
    q: int | None = None
    lower: int | None = None
    upper: int | None = None

    def __post_init__(self):
        vals = np.asarray([self.wavelength_A, self.f_lu, self.g_lower, self.g_upper], float)
        if not np.isfinite(vals).all() or np.any(vals <= 0) or not self.provenance:
            raise ValueError('positive transition data and provenance required')

    @classmethod
    def from_accepted_chianti(cls, root, Z, q, lower, upper):
        """Use pinned M12.5k.2 CHIANTI file identities, not modified tables.

        Only positive published wavelengths below 2000 A (vacuum) and
        positive gf; theoretical/air wavelengths need separate qualification.
        The level populations are not inferred from these files.
        """
        from ._cooling_cache_reference import REFERENCE
        from .electron_rates import _SYMBOLS
        from ..io import read_levels_raw, read_aij_raw
        from .state import _integer
        Z,q,lower,upper = map(_integer,(Z,q,lower,upper))
        if not 1 <= Z <= 30 or not 0 <= q < Z or not 1 <= lower < upper:
            raise ValueError('invalid ion or level indices')
        atom = _SYMBOLS[Z]  # check convention against existing provider
        base = f'{atom}/{atom}_{q+1}/{atom}_{q+1}'
        paths = [base+'.elvlc',base+'.wgfa']
        hashes = []
        for name in paths:
            p = Path(root)/name
            actual = hashlib.sha256(p.read_bytes()).hexdigest()
            if actual != REFERENCE['source_sha256'].get(name):
                raise ValueError('unqualified CHIANTI transition file: '+name)
            hashes.append(actual)
        levels = {x.level:x for x in read_levels_raw(Path(root)/paths[0])}
        rows = [x for x in read_aij_raw(Path(root)/paths[1]) if (x.lower,x.upper)==(lower,upper)]
        if len(rows)!=1 or lower not in levels or upper not in levels:
            raise ValueError('transition not unique or lacks levels')
        row = rows[0]
        if not 0 < row.wavelength < 2000 or row.gf<=0:
            raise ValueError('require positive vacuum wavelength <2000 A and oscillator strength')
        gl,gu = levels[lower].g,levels[upper].g
        return cls(row.wavelength,row.gf/gl,gl,gu,
                   'CHIANTI accepted file SHA256: '+','.join(hashes),Z,q,lower,upper)


@dataclass(frozen=True, eq=False)
class DopplerLine:
    """Explicit noninverted level densities [cm^-3] and broadening/velocity.

    Velocity is xyz in simulation frame [cm/s]. b is Gaussian 1/e width
    in velocity, inclusive of any caller-supplied microturbulence.
    First-order Doppler approximation; natural damping intentionally absent.
    """
    mesh: LeafMesh
    transition: AbsorptionTransition
    lower_cm3: np.ndarray
    upper_cm3: np.ndarray
    b_cm_s: np.ndarray
    velocity_cm_s: np.ndarray
    leaf_ids: np.ndarray
    supported: np.ndarray | None = None

    def __post_init__(self):
        if not isinstance(self.mesh,LeafMesh) or not isinstance(self.transition,AbsorptionTransition):
            raise TypeError('mesh and absorption transition required')
        ids=np.asarray(self.leaf_ids)
        if ids.dtype.kind not in 'iu' or not np.array_equal(ids,self.mesh.ids):
            raise ValueError('line population row IDs mismatch')
        n=self.mesh.nleaf
        ok=_mask(self.supported,n)
        lo=_field(self.lower_cm3,n,ok,'lower population')
        up=_field(self.upper_cm3,n,ok,'upper population')
        b=_field(self.b_cm_s,n,ok,'Doppler width',positive=True)
        vel=np.asarray(self.velocity_cm_s,float)
        if vel.shape!=(n,3) or not np.isfinite(vel[ok]).all():
            raise ValueError('velocity must be finite xyz per supported leaf')
        if np.any(np.abs(vel[ok])>MAX_DOPPLER_FRACTION*C_CM_S) or np.any(np.linalg.norm(vel[ok],axis=1)>MAX_DOPPLER_FRACTION*C_CM_S) or np.any(b[ok]>MAX_DOPPLER_FRACTION*C_CM_S):
            raise ValueError('nonrelativistic line scope: require |v| and b <= 0.01c')
        net=lo[ok]-self.transition.g_lower/self.transition.g_upper*up[ok]
        if np.any(net<0) or not np.isfinite(net).all():
            raise ValueError('population inversion not supported')
        for key,val in [('lower_cm3',lo),('upper_cm3',up),('b_cm_s',b),
                        ('velocity_cm_s',_readonly(np.where(ok[:,None],vel,np.nan))),
                        ('supported',ok),('leaf_ids',_readonly(ids))]:
            object.__setattr__(self,key,val)

    def _profile(self,path):
        if not isinstance(path,RayPath) or path.mesh is not self.mesh:
            raise ValueError('line/path mesh mismatch')
        r=path.rows
        ok=self.supported[r]
        t=self.transition
        rest=HC_EV_A/t.wavelength_A
        center=rest*(1+(self.velocity_cm_s[r]@path.ray.direction)/C_CM_S)
        width=rest*self.b_cm_s[r]/C_CM_S
        net=self.lower_cm3[r]-t.g_lower/t.g_upper*self.upper_cm3[r]
        if not np.isfinite(center[ok]).all() or np.any(width[ok]<=0) or not np.isfinite(width[ok]).all():
            raise ValueError('nonrepresentable Doppler profile')
        return ok,center,width,net

    def refine_grid(self,path,grid,*,samples_per_width=8,span=8,max_edges=200000):
        """Insert local profile-resolving energy edges before BF/source grouping."""
        s=operator.index(samples_per_width); w=operator.index(span)
        if not 4<=s<=128 or not 6<=w<=16 or not isinstance(grid,EnergyGrid):
            raise ValueError('require 4..128 samples per width and span 6..16')
        ok,c,b,n=self._profile(path)
        relevant=ok&(n>0)&(c+w*b>grid.edges_eV[0])&(c-w*b<grid.edges_eV[-1])
        if np.count_nonzero(relevant)*(2*s*w+1)+len(grid.edges_eV)>max_edges:
            raise ValueError('line refinement edge budget exceeded')
        nodes=np.arange(-w*s,w*s+1)/s
        shifted=(c[relevant,None]+b[relevant,None]*nodes).ravel()
        inside=shifted[(shifted>grid.edges_eV[0])&(shifted<grid.edges_eV[-1])]
        return grid.with_thresholds(inside)

    def opacity(self,path,grid,*,require_resolved=True):
        ok,c,b,n=self._profile(path)
        edges=grid.edges_eV
        e=np.sqrt(edges[:-1])*np.sqrt(edges[1:])
        out=np.zeros((len(path.rows),len(e)))
        for i in np.flatnonzero(ok&(n>0)):
            if require_resolved:
                band=(edges[:-1]<c[i]+6*b[i])&(edges[1:]>c[i]-6*b[i])
                if np.any(np.diff(edges)[band]>b[i]/4*(1+1e-8)):
                    raise ValueError('unresolved line core: refine grid before grouping')
            with np.errstate(over='ignore',under='ignore'):
                x=(e-c[i])/b[i]
                out[i]=n[i]*self.transition.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*b[i])*np.exp(-x*x)
        if not np.isfinite(out).all():
            raise ValueError('nonrepresentable line coefficient')
        return out,ok


@dataclass(frozen=True)
class DirectSpectrum:
    path: RayPath
    energy_edges_eV: np.ndarray
    complete: np.ndarray
    missing_length_cm: np.ndarray
    known_bf_tau: np.ndarray
    known_bb_tau: np.ndarray
    total_tau: np.ndarray
    segment_optical_depth: np.ndarray
    incident_photon_s: np.ndarray
    incident_energy_erg_s: np.ndarray
    face_photon_s: np.ndarray
    face_energy_erg_s: np.ndarray
    absorbed_photon_s: np.ndarray
    absorbed_energy_erg_s: np.ndarray
    photon_closure: np.ndarray
    energy_closure: np.ndarray
    continuum_relative_ew_eV: float
    atomic_sha256: tuple
    line_provenance: tuple
    beam_fraction: float

    @property
    def escaped_photon_s(self):
        return self.face_photon_s[-1]

    @property
    def escaped_energy_erg_s(self):
        return self.face_energy_erg_s[-1]


def _march(tau,incident,complete):
    n,g=tau.shape
    face=np.full((n+1,g),np.nan); absorbed=np.full((n,g),np.nan)
    face[0]=incident
    k=np.flatnonzero(complete)
    with np.errstate(under='ignore'):
        for i in range(n):
            t=tau[i,k]; q=face[i,k]
            face[i+1,k]=q*np.exp(-t)
            thick=(t>700)&(q>0)
            face[i+1,k[thick]]=np.exp(np.log(q[thick])-t[thick])
            absorbed[i,k]=q*(-np.expm1(-t))
    closure=np.full(g,np.nan)
    nonzero=incident[k]>0
    ratio=np.divide(face[-1,k],incident[k],out=np.zeros(len(k)),where=nonzero)
    ar=np.divide(absorbed[:,k],incident[k],out=np.zeros((n,len(k))),where=nonzero)
    closure[k]=ratio+ar.sum(axis=0)-nonzero
    if not np.isfinite(face[:,k]).all() or not np.isfinite(absorbed[:,k]).all() or np.any(np.abs(closure[k])>TOL):
        raise ValueError('nonrepresentable or nonconservative transport')
    return face,absorbed,closure


def direct_spectrum(path,state,prepared,source,*,lines=(),backend='numpy',threads=1,beam_fraction=1.):
    """Pure absorption of supplied grouped source luminosity along one ray.

    beam_fraction is solid-angle/4pi for an isotropic source ray bundle;
    default 1 is isotropic-equivalent luminosity along this direction, NOT
    a global multi-ray luminosity. No automatic angular tessellation.
    """
    if not isinstance(path,RayPath) or not isinstance(state,FixedIonicState) or path.mesh is not state.mesh:
        raise ValueError('path/state mesh mismatch')
    if not isinstance(prepared,PreparedIonicOpacity) or not isinstance(source,GroupedSED):
        raise TypeError('qualified prepared opacity and grouped SED required')
    if prepared.layout!=state.plasma.layout or not np.array_equal(prepared.grid.edges_eV,source.grid.edges_eV):
        raise ValueError('plasma layout or source energy grid mismatch')
    if isinstance(beam_fraction,(bool,np.bool_)) or not np.isscalar(beam_fraction) or not np.isfinite(beam_fraction) or not 0<beam_fraction<=1:
        raise ValueError('beam fraction must be in (0,1]')
    if backend not in ('native','numpy'):
        raise ValueError('backend must be native or numpy')
    if isinstance(threads,(bool,np.bool_)):
        raise ValueError('threads must be integer in 1..1024')
    threads=operator.index(threads)
    if not 1<=threads<=1024 or (backend=='numpy' and threads!=1):
        raise ValueError('invalid backend thread count')
    source=GroupedSED(EnergyGrid(source.grid.edges_eV),source.luminosity_erg_s,source.photon_rate_s)
    grid=prepared.grid; rows=path.rows; n=len(rows); g=len(grid.edges_eV)-1
    ok=state.supported[rows]
    bf=np.zeros((n,g)); bb=np.zeros_like(bf)
    s=state.plasma
    ix=rows[ok]
    if len(ix):
        sub=PlasmaState(s.layout,s.temperature_K[ix],s.hydrogen_density_cm3[ix],
                        s.abundance_per_H,s.fractions[ix],s.temperature_origin)
        bf[ok]=prepared.opacity(sub,backend=backend,threads=threads)
    bf_ok=ok.copy(); bb_ok=np.ones(n,bool); provenance=[]; seen=set()
    for line in lines:
        if not isinstance(line,DopplerLine) or line.mesh is not path.mesh:
            raise ValueError('invalid line or line mesh mismatch')
        t=line.transition
        key=(t.Z,t.q,t.lower,t.upper,t.wavelength_A)
        if key in seen: raise ValueError('duplicate absorption transition')
        seen.add(key)
        if t.Z is not None:
            stage=s.layout.stage_index(t.Z,t.q)
            ab=s.abundance_per_H[s.layout.atomic_numbers.index(t.Z)]
            total=s.hydrogen_density_cm3[rows]*s.fractions[rows,stage]*ab
            both=ok&line.supported[rows]
            if np.any((line.lower_cm3[rows][both]+line.upper_cm3[rows][both])>total[both]*(1+1e-10)):
                raise ValueError('line level populations exceed supplied ion density')
        k,supported=line.opacity(path,grid)
        bb+=k;bb_ok&=supported;provenance.append(t.provenance)
    with np.errstate(over='ignore',invalid='ignore'):
        ds=path.length_cm[:,None]
        bft=bf*ds;bbt=bb*ds
        # Keep contributions known from individual supported lines, while
        # marking the complete line group unavailable if any is missing.
        known_bf=bft.sum(axis=0);known_bb=bbt.sum(axis=0)
        tau=bft+bbt
        total=tau.sum(axis=0)
    if (not np.isfinite(tau).all() or not np.isfinite(total).all()
        or np.any((bf>0)&(bft==0)) or np.any((bb>0)&(bbt==0))):
        raise ValueError('nonrepresentable optical depth')
    row_ok=bf_ok&bb_ok
    missing=np.full(g,path.length_cm[~row_ok].sum())
    complete=missing==0
    # Unknown opacity is not transparent. Known partial tau remains diagnostic.
    reported=np.where(row_ok[:,None],tau,np.nan)
    q=source.photon_rate_s*beam_fraction;L=source.luminosity_erg_s*beam_fraction
    if np.any((source.photon_rate_s>0)&(q==0)) or np.any((source.luminosity_erg_s>0)&(L==0)):
        raise ValueError('nonrepresentable weighted beam')
    fq,aq,cq=_march(tau,q,complete);fl,al,cl=_march(tau,L,complete)
    ew=float(np.sum(-np.expm1(-known_bb)*np.diff(grid.edges_eV))) if np.all(complete) else float('nan')
    return DirectSpectrum(path,*map(_readonly,(grid.edges_eV,complete,missing,known_bf,known_bb,
        np.where(complete,total,np.nan),reported,q,L,fq,fl,aq,al,cq,cl)),ew,
        prepared.source_sha256,tuple(provenance),float(beam_fraction))


def source_to_target(index,origin_cm,target_cm,state,prepared,source,**kwargs):
    """Isotropic point-source direct ray; flux at target (not returned at r=0).

    Returns result and photon/energy flux per group at target. A weighted
    beam uses its solid angle for dilution, so flux is independent of weight.
    """
    if not isinstance(index,LeafIndex):
        raise TypeError('LeafIndex required')
    origin=np.asarray(origin_cm,float);target=np.asarray(target_cm,float)
    if origin.shape!=(3,) or target.shape!=(3,) or not np.isfinite([origin,target]).all():
        raise ValueError('finite source/target xyz required')
    d=target-origin
    r=float(np.linalg.norm(d))
    if not np.isfinite(r) or r<=0:
        raise ValueError('finite positive source-to-target distance required')
    path=trace_ray(index,Ray(origin,d,r))
    result=direct_spectrum(path,state,prepared,source,**kwargs)
    with np.errstate(over='ignore',under='ignore'):
        area=(4*np.pi*result.beam_fraction*r)*r
        q=result.escaped_photon_s/area; L=result.escaped_energy_erg_s/area
    if (not np.isfinite(area) or area<=0 or not np.isfinite(q[result.complete]).all()
        or not np.isfinite(L[result.complete]).all()
        or np.any((result.escaped_photon_s>0)&(q==0))
        or np.any((result.escaped_energy_erg_s>0)&(L==0))):
        raise ValueError('nonrepresentable beam dilution')
    return result,_readonly(q),_readonly(L)
