"""M12.12.5 bounded manufactured elastic source iterations on axial tubes.

Independent groups, static prescribed coefficients, isotropic re-emission
and six axial directions. No PIE/thermal feedback, physical scattering cross
sections, resonant redistribution or angular convergence. Opt-in only.
"""
from dataclasses import dataclass, field
import operator
import numpy as np
from .amr_geometry import LeafMesh, LeafIndex, _readonly
from .amr_rays import Ray, trace_ray
from .amr_transfer import CellField
from .observer_transfer import ObserverSources, FOURPI, RTOL, _phi_loss, _attenuate

SCOPE = "manufactured fixed-state, six-axis isotropic elastic source operator"
_DIRECTIONS = np.array([[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1]],float)


def _limit(value, name):
    if isinstance(value,(bool,np.bool_)):
        raise ValueError(name)
    try:
        n=operator.index(value)
    except TypeError as exc:
        raise ValueError(name) from exc
    if n<1:raise ValueError(name)
    return n


def _finite(*arrays):
    if not all(np.isfinite(a).all() for a in arrays):
        raise ValueError("nonrepresentable diffuse ledger")


def _closure(residual, scale, label):
    _finite(residual,scale)
    if np.any(np.abs(residual)>RTOL*scale):raise ArithmeticError(label)


@dataclass(frozen=True,eq=False)
class _Tube:
    direction: int
    area: float
    rows: np.ndarray
    lengths: np.ndarray
    fractions: np.ndarray


@dataclass(frozen=True,eq=False)
class AxialDiffuseOperator:
    """Exact axial footprint partition for a bounded manufactured mesh.

    Unique transverse leaf faces subdivide sky rectangles into disjoint tubes.
    Axial ordering is constant across each tube interior. No volume rescaling.
    Limits cap counts and estimated working storage, not process RSS. Existing
    mesh arrays/interpreter excluded. Not a production or arbitrary-angle solver.
    """
    mesh: LeafMesh
    max_rays: int=8192
    max_segments: int=200000
    max_bytes: int=64*1024**2
    _tubes: tuple=field(init=False,repr=False)
    volume_by_direction: np.ndarray=field(init=False,repr=False)
    tube_count: int=field(init=False)
    segment_count: int=field(init=False)
    storage_estimate_bytes: int=field(init=False)

    def __post_init__(self):
        if not isinstance(self.mesh,LeafMesh):raise TypeError("LeafMesh required")
        maxr,maxs,maxb=(_limit(getattr(self,k),k) for k in ("max_rays","max_segments","max_bytes"))
        m=self.mesh
        base=2048*(m.nleaf+1)
        if base>maxb:raise ValueError("diffuse geometry storage budget exceeded")
        coords=[np.unique(np.r_[m.domain_left_cm[j],m.domain_right_cm[j],m.left_cm[:,j],m.right_cm[:,j]]) for j in range(3)]
        counts=[len(x)-1 for x in coords]
        nr=2*sum(counts[(a+1)%3]*counts[(a+2)%3] for a in range(3))
        if nr>maxr or base+nr*1024>maxb:raise ValueError("diffuse tube or storage budget exceeded")
        index=LeafIndex(m);tubes=[];ns=0;volumes=np.zeros((6,m.nleaf))
        for k,d in enumerate(_DIRECTIONS):
            a=k//2;b,c=[i for i in range(3) if i!=a]
            for lo,hi in zip(coords[b][:-1],coords[b][1:]):
                for ll,hh in zip(coords[c][:-1],coords[c][1:]):
                    origin=m.domain_left_cm.copy()
                    origin[a]=m.domain_left_cm[a] if k%2==0 else m.domain_right_cm[a]
                    origin[b]=lo+(hi-lo)/2;origin[c]=ll+(hh-ll)/2
                    area=float((hi-lo)*(hh-ll))
                    if not(lo<origin[b]<hi and ll<origin[c]<hh and np.isfinite(area) and area>0):
                        raise ValueError("nonrepresentable diffuse tube")
                    path=trace_ray(index,Ray(origin,d,m.domain_right_cm[a]-m.domain_left_cm[a]))
                    ns+=len(path.rows)
                    if ns>maxs or base+nr*1024+ns*128>maxb:raise ValueError("diffuse segment or storage budget exceeded")
                    vol=area*path.length_cm;frac=vol/m.volume_cm3[path.rows]/6
                    _finite(vol,frac)
                    if np.any(vol<=0) or np.any(frac<=0):raise ValueError("nonrepresentable diffuse segment volume")
                    np.add.at(volumes[k],path.rows,vol)
                    tubes.append(_Tube(k,area,_readonly(path.rows),_readonly(path.length_cm),_readonly(frac)))
        _closure(volumes-m.volume_cm3[None],m.volume_cm3[None],"axial diffuse footprint closure")
        for k,v in (("_tubes",tuple(tubes)),("volume_by_direction",_readonly(volumes)),("tube_count",nr),
                    ("segment_count",ns),("storage_estimate_bytes",base+nr*1024+ns*128)):
            object.__setattr__(self,k,v)

    def _pass(self,power,absorption,elastic,boundary):
        """Transport one generation in power units; scatter is not absorption."""
        n,g=power.shape
        incoming=np.zeros(g);escaped=np.zeros((6,g))
        absorbed=np.zeros_like(power);scatter=np.zeros_like(power)
        cell_in=np.zeros_like(power);cell_out=np.zeros_like(power)
        total=absorption+elastic;_finite(total)
        for tube in self._tubes:
            cur=boundary[tube.direction]*(FOURPI/6)*tube.area
            _finite(cur)
            if np.any((boundary[tube.direction]>0)&(cur==0)):raise ValueError("nonrepresentable boundary power")
            incoming+=cur
            for i,ds,f in zip(tube.rows,tube.lengths,tube.fractions):
                tau=total[i]*ds;_finite(tau)
                if np.any((total[i]>0)&(tau==0)):raise ValueError("nonrepresentable diffuse depth")
                phi,loss,om=_phi_loss(tau)
                emit=power[i]*f
                if np.any((power[i]>0)&(emit==0)):raise ValueError("nonrepresentable tube source power")
                removed=cur*loss+emit*om
                ar=np.divide(absorption[i],total[i],out=np.zeros(g),where=total[i]>0)
                sr=np.divide(elastic[i],total[i],out=np.zeros(g),where=total[i]>0)
                cell_in[i]+=cur;absorbed[i]+=removed*ar;scatter[i]+=removed*sr
                cur=_attenuate(cur,tau)+emit*phi;cell_out[i]+=cur
            escaped[tube.direction]+=cur
        _finite(incoming,escaped,absorbed,scatter,cell_in,cell_out)
        scale=cell_in+power
        residual=scale-cell_out-absorbed-scatter
        _closure(residual,scale,"diffuse cell ledger")
        ti=incoming+power.sum(0);gr=ti-escaped.sum(0)-absorbed.sum(0)-scatter.sum(0)
        _closure(gr,ti,"diffuse generation ledger")
        lr=np.divide(abs(residual),scale,out=np.zeros_like(power),where=scale>0)
        return incoming,escaped,absorbed,scatter,lr.max(axis=0,initial=0),np.divide(abs(gr),ti,out=np.zeros(g),where=ti>0)


def bounded_diffuse_source(geometry,sources,absorption,elastic,*,
                           boundary_intensity=None,max_orders=64,tolerance=1e-8):
    """Finite-order power ledger, without modifying the input state.

    sources: sole independent volumetric emissivity (erg/s/cm^3/group).
    absorption and elastic: explicitly classified cm^-1 CellFields.
    Boundary intensities [6,group] (erg/s/cm^2/sr/group) are constant on each
    incoming axial face. Only the primary transport uses them. Later orders
    reinject only previous scattering removal, isotropically in the same leaf
    and group. True absorption is separate, not applied as gas heating.
    Untransported next-generation power is explicit. Incomplete groups remain
    NaN throughout, not vacuum. The operator is a finite Neumann expansion on
    a coarse angular discretization, not a continuum angular solution.
    """
    if not isinstance(geometry,AxialDiffuseOperator) or not isinstance(sources,ObserverSources):
        raise TypeError("AxialDiffuseOperator and ObserverSources required")
    m=geometry.mesh
    if sources.mesh is not m or any(not isinstance(x,CellField) or x.mesh is not m
            or x.values.shape!=sources.known.shape for x in (absorption,elastic)):
        raise ValueError("diffuse mesh or group mismatch")
    orders=_limit(max_orders,"max_orders")
    if not np.isfinite(tolerance) or not 0<tolerance<1:raise ValueError("invalid diffuse tolerance")
    n,g=sources.known.shape
    estimated=geometry.storage_estimate_bytes+8*(48*n*g+64*g+18*orders*g)
    if estimated>geometry.max_bytes:raise ValueError("diffuse solver storage budget exceeded")
    inj=np.zeros((6,g)) if boundary_intensity is None else np.asarray(boundary_intensity,float)
    if inj.shape!=(6,g) or not np.isfinite(inj).all() or np.any(inj<0):raise ValueError("invalid diffuse boundary")
    complete=(sources.complete&absorption.supported&elastic.supported).all(0)
    ids=np.flatnonzero(complete)
    def fill(x):
        out=np.full(x.shape[:-1]+(g,),np.nan);out[...,ids]=x;return out
    p=sources.known[:,ids]*m.volume_cm3[:,None];_finite(p)
    if np.any((sources.known[:,ids]>0)&(p==0)):raise ValueError("nonrepresentable source power")
    initial=p.copy();aa,ss=absorption.values[:,ids],elastic.values[:,ids]
    bound=inj[:,ids].copy();pending=p.copy()
    escaped=np.zeros((6,len(ids)));absorbed=np.zeros_like(p);events=np.zeros_like(p)
    primary_escape=np.zeros_like(escaped);initial_in=np.zeros(len(ids))
    max_local=np.zeros(len(ids));max_global=np.zeros(len(ids));history=[]
    if len(ids):
        for order in range(orders):
            inc,esc,ab,sc,local,glob=geometry._pass(pending,aa,ss,bound)
            if order==0:primary_escape=esc.copy();initial_in=inc.copy()
            elif np.any(inc!=0):raise ArithmeticError("repeated boundary injection")
            escaped+=esc;absorbed+=ab;events+=sc
            history.append(np.stack((pending.sum(0),inc,esc.sum(0),ab.sum(0),sc.sum(0))))
            max_local=np.maximum(max_local,local);max_global=np.maximum(max_global,glob)
            pending=sc;bound.fill(0)
            total=initial.sum(0)+initial_in
            if np.all(pending.sum(0)<=tolerance*total):break
    total=initial.sum(0)+initial_in
    residual=total-escaped.sum(0)-absorbed.sum(0)-pending.sum(0)
    _closure(residual,total,"bounded diffuse cumulative energy ledger")
    _finite(escaped,absorbed,events,pending,total)
    remaining=np.divide(pending.sum(0),total,out=np.zeros(len(ids)),where=total>0)
    converged=np.zeros(g,bool);converged[ids]=remaining<=tolerance
    hist=np.stack(history) if history else np.empty((0,5,len(ids)))
    status=("INCOMPLETE_SUPPORT" if not complete.all() else
            "BOUNDED_TOLERANCE" if converged.all() else "BOUNDED_TRUNCATION")
    return dict(scope=SCOPE,status=status,names=sources.names,complete=complete,converged=converged,
        orders=len(history),tolerance=float(tolerance),directions=_DIRECTIONS.copy(),weights_sr=np.full(6,FOURPI/6),
        geometry_sha256=m.geometry_sha256,source_provenance=sources.provenance,
        source_power=fill(initial.sum(0)),boundary_power=fill(initial_in),escaped_power=fill(escaped),
        primary_escaped_power=fill(primary_escape),absorbed_cell_power=fill(absorbed),
        scattering_event_cell_power=fill(events),pending_cell_power=fill(pending),pending_fraction=fill(remaining),
        closure_power=fill(residual),max_local_relative_closure=fill(max_local),max_generation_relative_closure=fill(max_global),
        history_fields=("emitted","boundary","escaped","absorbed","pending"),history_power=fill(hist),
        ray_count=geometry.tube_count,segment_count=geometry.segment_count,estimated_storage_bytes=estimated)
