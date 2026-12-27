"""M12.12.2 ordered direct observer transfer on validated Cartesian leaves.

Independent channels: fixed line samples or explicitly specified grouped
coefficients. No frequency redistribution, diffuse feedback or heat inference.
All cell source powers are angle-integrated; returned ray values are directional.
"""
from dataclasses import dataclass
import operator
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex, projected_volume, _readonly
from .amr_rays import Ray, RayPath, trace_ray
from .amr_transfer import CellField

FOURPI = 4*np.pi
MECHANISMS = ("bound_free", "bound_bound", "scattering_out")
RTOL = 2e-12


def _nonnegative(a, shape, name):
    a = np.asarray(a, float)
    if a.shape != shape or not np.isfinite(a).all() or np.any(a < 0):
        raise ValueError("invalid " + name)
    return a


def _mask(a, shape):
    a = np.asarray(a)
    if a.shape != shape or a.dtype.kind != "b":
        raise ValueError("invalid completeness mask")
    return a


@dataclass(frozen=True, eq=False)
class ObserverSources:
    """Known emissivity (erg s^-1 cm^-3 channel^-1), plus strict coverage.

    Positive partial values remain known contributions, not complete values.
    Names identify independent additive source channels, not overlapping bins.
    """
    mesh: LeafMesh
    names: tuple
    known: np.ndarray
    complete: np.ndarray
    provenance: str

    def __post_init__(self):
        names = tuple(self.names)
        if (not isinstance(self.mesh, LeafMesh) or not names or len(set(names)) != len(names)
                or not all(isinstance(n, str) and n for n in names) or not self.provenance):
            raise ValueError("unique source names and provenance required")
        shape = (self.mesh.nleaf, len(names))
        object.__setattr__(self, "names", names)
        object.__setattr__(self, "known", _readonly(_nonnegative(self.known, shape, "source")))
        object.__setattr__(self, "complete", _readonly(_mask(self.complete, shape)))

    @classmethod
    def from_power(cls, mesh, ids, names, power, complete, provenance):
        if not np.array_equal(ids, mesh.ids):
            raise ValueError("source leaf IDs mismatch")
        return cls(mesh, names, np.asarray(power)/mesh.volume_cm3[:, None], complete, provenance)

    @classmethod
    def from_source_function(cls, extinction, names, source_function, provenance):
        """Explicit prescribed S [erg s^-1 cm^-2 sr^-1 channel^-1].
        j = alpha S; no scattering source is computed. Zero-alpha material
        emits zero via this constructor; independent j uses normal constructor.
        """
        s = _nonnegative(source_function, extinction.values.shape, "source function")
        return cls(extinction.mesh, names, FOURPI*np.where(extinction.supported, extinction.values, 0)*s,
                   extinction.supported, provenance)


@dataclass(frozen=True, eq=False)
class ObserverExtinction:
    """Three explicitly classified CellFields in cm^-1, on one mesh/grid."""
    bound_free: CellField
    bound_bound: CellField
    scattering_out: CellField
    provenance: tuple

    def __post_init__(self):
        fields = self.fields
        if any(not isinstance(f, CellField) for f in fields):
            raise TypeError("explicit CellFields required for all extinction channels")
        if any(f.mesh is not fields[0].mesh or f.values.shape != fields[0].values.shape for f in fields):
            raise ValueError("extinction row/channel mismatch")
        if len(self.provenance) != 3 or not all(isinstance(p, str) and p for p in self.provenance):
            raise ValueError("extinction mechanism provenance required")
        object.__setattr__(self, "provenance", tuple(self.provenance))

    @property
    def fields(self):
        return (self.bound_free, self.bound_bound, self.scattering_out)

    @classmethod
    def transparent(cls, mesh, channels):
        f = CellField(mesh, np.zeros((mesh.nleaf, channels)))
        return cls(f, f, f, ("explicit transparent control",)*3)


def _phi_loss(t):
    loss = -np.expm1(-t)
    phi = np.divide(loss, t, out=np.ones_like(t), where=t > 0)
    om = 1-phi
    small = t < 1e-3
    z = t[small]
    om[small] = z*(.5+z*(-1/6+z*(1/24+z*(-1/120+z/720))))
    return phi, loss, om


def _attenuate(q, tau):
    # Avoid exp underflow before multiplying a large finite intensity.
    out = q*np.exp(-tau)
    mask = (q > 0) & (tau > 700)
    out[mask] = np.exp(np.log(q[mask])-tau[mask])
    return out


def _screen(n, tau, support):
    t = np.zeros((3,n)) if tau is None else np.asarray(tau, float)
    ok = np.ones((3,n), bool) if support is None else _mask(support, (3,n))
    if t.shape != (3,n) or not np.isfinite(t[ok]).all() or np.any(t[ok]<0):
        raise ValueError("foreground requires mechanism x channel depths")
    return np.where(ok,t,0.), ok


def observer_ray(path, sources, extinction, *, incident=None,
                 foreground_tau=None, foreground_supported=None):
    """Exact constant-j/alpha formal solution on ordered segments.

    Known outgoing is conservative: unknown opacity suppresses incident and
    local emission through that segment; downstream known emission survives.
    Strict budgets are NaN when any requested material/screen is incomplete.
    BF/BB/scattering removals are directional, not a heating or global ledger.
    Boundary and local emission are separately propagated (row 0 and 1).
    """
    if not isinstance(path, RayPath) or sources.mesh is not path.mesh:
        raise ValueError("source/path mesh mismatch")
    if any(f.mesh is not path.mesh or f.values.shape != sources.known.shape for f in extinction.fields):
        raise ValueError("extinction/source mesh or channel mismatch")
    n = len(sources.names)
    inc = np.zeros(n) if incident is None else _nonnegative(incident,(n,),"incident")
    fg, fgok = _screen(n,foreground_tau,foreground_supported)
    r = path.rows
    ds = path.length_cm
    aok = np.stack([f.supported[r] for f in extinction.fields],axis=1)
    a = np.stack([np.where(f.supported[r], f.values[r], 0.) for f in extinction.fields],axis=1)
    t = a*ds[:,None,None]
    e = sources.known[r]*ds[:,None]/FOURPI
    if not np.isfinite(t).all() or not np.isfinite(e).all() or np.any((a>0)&(t==0)):
        raise ValueError("nonrepresentable segment coefficient")
    cur = np.stack([inc,np.zeros(n)])
    intrinsic = np.stack([inc,e.sum(0)])
    removed = np.zeros((2,3,n))
    for k in range(len(r)):
        tau = t[k].sum(0)
        if not np.isfinite(tau).all(): raise ValueError("nonrepresentable total depth")
        phi,loss,om = _phi_loss(tau)
        emit = np.stack([np.zeros(n),e[k]])
        total_loss = cur*loss+emit*om
        frac = np.divide(t[k],tau,out=np.zeros_like(t[k]),where=tau>0)
        removed += total_loss[:,None,:]*frac[None,:,:]
        cur = np.where(aok[k].all(0),_attenuate(cur,np.broadcast_to(tau,cur.shape))+emit*phi,0.)
    before = cur.copy()
    ts = fg.sum(0)
    if not np.isfinite(ts).all(): raise ValueError("nonrepresentable screen depth")
    frac = np.divide(fg,ts,out=np.zeros_like(fg),where=ts>0)
    screen_removed = (cur*(-np.expm1(-ts)))[:,None,:]*frac
    cur = np.where(fgok.all(0),_attenuate(cur,np.broadcast_to(ts,cur.shape)),0.)
    source_ok = np.stack([np.ones(n,bool),sources.complete[r].all(0)])
    internal_ok = source_ok & aok.all(axis=(0,1))
    complete = internal_ok & fgok.all(0)
    residual = intrinsic-cur-removed.sum(1)-screen_removed.sum(1)
    if not all(np.isfinite(x).all() for x in (intrinsic,cur,removed,screen_removed,residual)):
        raise ValueError("nonrepresentable intensity ledger")
    if np.any(np.abs(residual[complete])>RTOL*intrinsic[complete]):
        raise ValueError("formal directional energy closure")
    return dict(intrinsic_known=intrinsic, intrinsic_complete=source_ok,
                known_before_foreground=before, known_emergent=cur, complete=complete,
                emergent=np.where(complete,cur,np.nan),
                internal_removed=np.where(internal_ok[:,None,:],removed,np.nan),
                foreground_removed=np.where(complete[:,None,:],screen_removed,np.nan),
                closure=np.where(complete,residual,np.nan),
                missing_source_cm=((~sources.complete[r])*ds[:,None]).sum(0),
                missing_extinction_cm=((~aok)*ds[:,None,None]).sum(0),
                material_cm=path.material_length_cm)


def _edges(a):
    a=np.asarray(a,float)
    if a.ndim!=1 or len(a)<2 or not np.isfinite(a).all() or not np.all(np.diff(a)>0):
        raise ValueError("finite increasing aperture edges required")
    return a


def observer_map(index, sources, extinction, h_edges_cm, v_edges_cm, *,
                 axis=2, sign=1, depth_cm=None, geometry_backend="reference",
                 library=None, threads=1, max_subrays=100000,
                 max_output_bytes=128*1024**2, **kwargs):
    """Exact axial projected subfootprints, ordered rays, pixel area weighting.

    No averaging opacity before transport. Native means existing native BVH
    path tracing; formal march is the same reference kernel in either case.
    """
    if not isinstance(index,LeafIndex) or sources.mesh is not index.mesh or axis not in (0,1,2) or sign not in (-1,1):
        raise ValueError("validated axial view required")
    if min(operator.index(max_subrays),operator.index(max_output_bytes))<=0:
        raise ValueError("positive budgets required")
    m=index.mesh; h,v=_edges(h_edges_cm),_edges(v_edges_cm)
    depth=_edges([m.domain_left_cm[axis],m.domain_right_cm[axis]] if depth_cm is None else depth_cm)
    if len(depth)!=2: raise ValueError("two depth boundaries")
    sky=[k for k in range(3) if k!=axis]; a,b=sky
    shape=(len(v)-1,len(h)-1); n=len(sources.names)
    if np.prod(shape,dtype=object)*n*8*40>max_output_bytes:
        raise ValueError("observer map exceeds output budget")
    if geometry_backend=="native":
        from .amr_fused import NativeLeafIndex
        trace=NativeLeafIndex(index,library=library,threads=threads).trace
    elif geometry_backend=="reference": trace=lambda ray:trace_ray(index,ray)
    else: raise ValueError("geometry backend")
    keys={"intrinsic_known":(2,n),"known_before_foreground":(2,n),"known_emergent":(2,n),
          "internal_removed":(2,3,n),"foreground_removed":(2,3,n),"closure":(2,n),
          "missing_source_cm":(n,),"missing_extinction_cm":(3,n)}
    sums={k:np.zeros(shape+s) for k,s in keys.items()}
    ok=np.ones(shape+(2,n),bool); iok=ok.copy(); volume=np.zeros(shape)
    count=0
    for iy,ix in np.ndindex(shape):
        lo=np.empty(3);hi=np.empty(3)
        lo[axis],hi[axis]=depth;lo[a],hi[a]=h[ix:ix+2];lo[b],hi[b]=v[iy:iy+2]
        rows=index.box_rows(lo,hi)
        x,y=[np.unique(np.r_[lo[k],hi[k],np.clip(m.left_cm[rows,k],lo[k],hi[k]),
                             np.clip(m.right_cm[rows,k],lo[k],hi[k])]) for k in sky]
        count+=(len(x)-1)*(len(y)-1)
        if count>max_subrays: raise ValueError("projected subray budget exceeded")
        for xl,xr in zip(x[:-1],x[1:]):
            for yl,yr in zip(y[:-1],y[1:]):
                area=(xr-xl)*(yr-yl)
                origin=lo.copy();origin[axis]=depth[0 if sign==1 else 1]
                origin[a]=xl+(xr-xl)/2;origin[b]=yl+(yr-yl)/2
                p=trace(Ray(origin,np.eye(3)[axis]*sign,depth[1]-depth[0]))
                r=observer_ray(p,sources,extinction,**kwargs)
                for k in sums: sums[k][iy,ix]+=r[k]*area
                ok[iy,ix]&=r["complete"];iok[iy,ix]&=r["intrinsic_complete"]
                volume[iy,ix]+=r["material_cm"]*area
    overlap=projected_volume(m,axis,[h[0],v[0]],[h[-1],v[-1]],depth_cm=depth)
    if not np.isclose(volume.sum(),overlap.sum(),rtol=RTOL,atol=0):
        raise ValueError("projected volume closure")
    expect=overlap@sources.known/FOURPI
    if not np.allclose(sums["intrinsic_known"][:,:,1].sum((0,1)),expect,rtol=RTOL,atol=0):
        raise ValueError("conservative intrinsic footprint closure")
    if np.any(np.abs(sums["closure"][ok])>RTOL*sums["intrinsic_known"][ok]):
        raise ValueError("pixel energy closure")
    if not np.isfinite(sums["intrinsic_known"]).all() or not np.isfinite(sums["known_emergent"]).all():
        raise ValueError("nonrepresentable pixel ledger")
    sums["missing_source_volume_cm3"]=sums.pop("missing_source_cm")
    sums["missing_extinction_volume_cm3"]=sums.pop("missing_extinction_cm")
    return dict(**sums,complete=ok,intrinsic_complete=iok,emergent=np.where(ok,sums["known_emergent"],np.nan),
                material_volume_cm3=volume,h_edges_cm=h,v_edges_cm=v,depth_cm=depth,axis=axis,sign=sign,
                subrays=count,names=sources.names,mechanisms=MECHANISMS,
                provenance=(sources.provenance,*extinction.provenance))


def bound_free_samples(state, energy_eV, atomic_root, *, library=None):
    """Pinned V95 subshell cross sections at explicit energy nodes.
    No band integration and no local ionization or heating update.
    """
    from .spectral import PhotoCrossSections
    from .radial_opacity import _ACCEPTED_VERNER
    from .amr_spectral import FixedIonicState
    if not isinstance(state, FixedIonicState): raise TypeError("FixedIonicState required")
    e=np.asarray(energy_eV,float)
    if e.ndim!=1 or not len(e) or not np.isfinite(e).all() or np.any(e<=0) or np.any(e>100000):
        raise ValueError("energy samples outside Verner range")
    data=PhotoCrossSections(atomic_root)
    if tuple(sorted(data.source_sha256.items()))!=_ACCEPTED_VERNER:
        raise ValueError("unqualified Verner data")
    s=state.plasma
    sig=np.stack([data.evaluate(z,q,e,model="subshell",library=library)[0]
                  for z in s.layout.atomic_numbers for q in range(z+1)])
    density=s.hydrogen_density_cm3[:,None]*s.fractions*np.repeat(s.abundance_per_H,np.diff(s.layout.offsets))
    return CellField(state.mesh,density@sig,state.supported)


def static_bb_samples(state, energy_eV, lines):
    """Explicit noninverted level populations, static Gaussian BB at nodes.
    No level inference, no line-profile averaging or redistribution.
    """
    from .amr_spectral import DopplerLine, HC_EV_A, C_CM_S, H_EV_S, SIGMA_NU, FixedIonicState
    if not isinstance(state, FixedIonicState): raise TypeError("FixedIonicState required")
    e=np.asarray(energy_eV,float)
    if e.ndim!=1 or not len(e) or not np.isfinite(e).all() or np.any(e<=0):
        raise ValueError("positive energy samples required")
    out=np.zeros((state.mesh.nleaf,len(e))); ok=state.supported.copy();seen=set()
    s=state.plasma
    for l in lines:
        if not isinstance(l,DopplerLine) or l.mesh is not state.mesh: raise ValueError("BB mesh mismatch")
        t=l.transition;key=(t.Z,t.q,t.lower,t.upper,t.wavelength_A)
        if key in seen: raise ValueError("duplicate BB transition")
        seen.add(key)
        use=l.supported & state.supported
        if np.any(l.velocity_cm_s[use]!=0): raise ValueError("moving BB reserved for M12.12.3")
        if t.Z is None or t.q is None: raise ValueError("explicit ionic identity required")
        ion=s.hydrogen_density_cm3*s.fractions[:,s.layout.stage_index(t.Z,t.q)]*s.abundance_per_H[s.layout.atomic_numbers.index(t.Z)]
        if np.any((l.lower_cm3[use]+l.upper_cm3[use])>ion[use]*(1+1e-10)):
            raise ValueError("level densities exceed ion density")
        center=HC_EV_A/t.wavelength_A
        width=center*l.b_cm_s[use]/C_CM_S
        net=l.lower_cm3[use]-t.g_lower/t.g_upper*l.upper_cm3[use]
        out[use]+= (net*t.f_lu*SIGMA_NU*H_EV_S/(np.sqrt(np.pi)*width))[:,None]*np.exp(-((e-center)/width[:,None])**2)
        ok &= l.supported
    return CellField(state.mesh,out,ok)


def intrinsic_observer_sources(mesh, ids, line_names, line_power, line_code,
                              band_names, ff_power, ff_code, *, provenance):
    """Bridge exclusive M12.12.1 line paths and separate free-free band powers.

    Code 0 is unavailable; line 1..5 is a known path; FF 1 complete, 2 partial.
    Never pass combined band power here: it already includes the selected lines.
    """
    from .local_emission import COEFFICIENT_PATHS
    n=mesh.nleaf;line_names=tuple(line_names);band_names=tuple(band_names)
    p=_nonnegative(line_power,(n,len(line_names)),"line power")
    f=_nonnegative(ff_power,(n,len(band_names)),"free-free power")
    lc=np.asarray(line_code);fc=np.asarray(ff_code)
    if (len(line_names)!=33 or lc.shape!=p.shape or fc.shape!=f.shape
            or lc.dtype.kind not in "iu" or fc.dtype.kind not in "iu"
            or not np.isin(lc,np.arange(len(COEFFICIENT_PATHS))).all()
            or not np.isin(fc,[0,1,2]).all() or np.any(p[lc==0]) or np.any(f[fc==0])):
        raise ValueError("invalid M12.12.1 exclusive power/support ledger")
    return ObserverSources.from_power(mesh,ids,line_names+tuple("ff:"+b for b in band_names),
           np.column_stack((p,f)),np.column_stack((lc>0,fc==1)),provenance)
