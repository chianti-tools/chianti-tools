"""M12.9.1 finite Cartesian ray paths. Distances are physical cm.

Half-open cells [lo,hi): a ray parallel to and on a shared face belongs to
the high-side cell. The global upper face is outside for parallel rays.
Non-parallel tangencies have zero length and are not segments. No artificial
epsilon is added to intersections or to the ray position.
"""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from .amr_geometry import LeafMesh, LeafIndex, _readonly, _vector


@dataclass(frozen=True, eq=False)
class Ray:
    origin_cm: np.ndarray
    direction: np.ndarray
    stop_cm: float
    start_cm: float = 0.

    def __post_init__(self):
        o=_vector(self.origin_cm,"ray origin")
        d=_vector(self.direction,"ray direction")
        norm=np.max(np.abs(d))
        if norm == 0:
            raise ValueError("zero ray direction")
        scaled=d/norm
        unit=scaled/np.linalg.norm(scaled)
        if np.any((d!=0)&(unit==0)):
            raise ValueError("nonrepresentable normalized direction")
        a,b=float(self.start_cm),float(self.stop_cm)
        if not np.isfinite([a,b]).all() or not 0<=a<b:
            raise ValueError("finite nonnegative ray interval required")
        # Both requested endpoints should be representable.
        with np.errstate(over="ignore",invalid="ignore"):
            if not np.isfinite(o+unit*a).all() or not np.isfinite(o+unit*b).all():
                raise ValueError("nonrepresentable ray endpoint")
        object.__setattr__(self,"origin_cm",_readonly(o))
        object.__setattr__(self,"direction",_readonly(unit))
        object.__setattr__(self,"start_cm",a)
        object.__setattr__(self,"stop_cm",b)


def _slab(lo,hi,ray):
    a,b=ray.start_cm,ray.stop_cm
    for l,h,o,d in zip(lo,hi,ray.origin_cm,ray.direction):
        if d == 0:
            if not l<=o<h:
                return None
        else:
            with np.errstate(over="ignore",invalid="ignore",divide="ignore"):
                # Subtract before divide, reject overflowed differences:
                # silently clipping an overflow could skip a valid cell.
                x,y=l-o,h-o
                if not np.isfinite([x,y]).all():
                    raise ValueError("nonrepresentable ray-box coordinate difference")
                u,v=x/d,y/d
                if u == v and np.isfinite(u) and a <= u <= b:
                    raise ValueError("positive slab chord collapsed in ray coordinate precision")
            a=max(a,min(u,v)); b=min(b,max(u,v))
            if b<=a:
                return None
    return (a,b)


@dataclass(frozen=True, eq=False)
class RayPath:
    mesh: LeafMesh
    ray: Ray
    rows: np.ndarray
    ids: np.ndarray
    enter_cm: np.ndarray
    exit_cm: np.ndarray
    length_cm: np.ndarray
    domain_interval_cm: tuple | None
    vacuum_intervals_cm: np.ndarray
    tested_leaves: int
    visited_nodes: int

    @property
    def material_length_cm(self):
        return float(np.sum(self.length_cm))

    @property
    def domain_length_cm(self):
        a=self.domain_interval_cm
        return 0. if a is None else float(a[1]-a[0])

    @property
    def vacuum_length_cm(self):
        return float(np.sum(np.diff(self.vacuum_intervals_cm,axis=1)))

    @property
    def outside_length_cm(self):
        return max(0.,self.ray.stop_cm-self.ray.start_cm-self.domain_length_cm)


def trace_ray(index,ray):
    """Ordered positive leaf segments, vacuum holes and outside-domain ledger.

    Uses indexed BVH candidate traversal; input leaf order does not determine
    geometric ordering. Strictly positive segments only, no renormalization.
    """
    if not isinstance(index,LeafIndex) or not isinstance(ray,Ray):
        raise TypeError("LeafIndex and Ray required")
    mesh=index.mesh
    domain=_slab(mesh.domain_left_cm,mesh.domain_right_cm,ray)
    hits=[]; tested=visited=0
    stack=[index.root] if domain is not None else []
    while stack:
        node=stack.pop()
        if node is None:
            continue
        visited+=1
        if _slab(node.lo,node.hi,ray) is None:
            continue
        if node.rows is None:
            stack.extend((node.left,node.right))
        else:
            for row in node.rows:
                tested+=1
                h=_slab(mesh.left_cm[row],mesh.right_cm[row],ray)
                if h is not None:
                    hits.append((h[0],h[1],int(row)))
    hits.sort(key=lambda x:(x[0],x[1],int(mesh.ids[x[2]])))
    rows=np.array([v[2] for v in hits],np.int64)
    enters=np.array([v[0] for v in hits],float)
    exits=np.array([v[1] for v in hits],float)
    return _assemble_path(mesh,ray,rows,enters,exits,domain,tested,visited)

def _assemble_path(mesh,ray,rows,enters,exits,domain,tested,visited):
    """Identical ledger for reference and optional native indexed traversal."""
    lengths=exits-enters
    holes=[]
    if domain is not None:
        end=domain[0]
        for a,b in zip(enters,exits):
            if a<end or b<=a or b>domain[1]:
                raise ValueError("overlapping, reversed or out-of-domain ray segments")
            if a>end:
                holes.append((end,a))
            end=b
        if end<domain[1]:
            holes.append((end,domain[1]))
        vacuum=sum(b-a for a,b in holes)
        length=domain[1]-domain[0]
        # A positive path through a complete half-open partition cannot have
        # missing length, except last-bit corner rounding.
        if not np.isclose(float(lengths.sum())+vacuum,length,rtol=2e-12,atol=0):
            raise ValueError("ray path ledger failed")
        if mesh.covered_finest_cells==mesh.finest_cells and vacuum>2e-12*length:
            raise ValueError("unexpected vacuum inside full partition")
    hole_array=np.array(holes,float).reshape(-1,2)
    return RayPath(mesh,ray,*map(_readonly,(rows,mesh.ids[rows],enters,exits,lengths)),
                   domain,_readonly(hole_array),tested,visited)
