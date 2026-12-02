"""Spatial selection of Cartesian cells without changing their physical state.

Primitive boundaries are closed. Boolean expressions are evaluated at the
same sample points, not by multiplying or adding independent fractions.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
import numpy as np
from .readers import HydroCells
from .readers._common import PC

def _scale(unit):
    if unit == "pc": return PC
    if unit == "cm": return 1.
    raise ValueError("unit must be 'pc' or 'cm'")

def _vec(value, name):
    a = np.asarray(value, dtype=float)
    if a.shape != (3,) or not np.all(np.isfinite(a)):
        raise ValueError(f"{name} must contain three finite coordinates")
    return tuple(a)

def _axis(value):
    a = np.asarray(_vec(value, "axis"))
    norm = np.linalg.norm(a)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("axis must be nonzero")
    return tuple(a/norm)

def _length(value, unit, name, zero=False):
    v = float(value)*_scale(unit)
    if not np.isfinite(v) or v < 0 or (not zero and v == 0):
        raise ValueError(f"{name} must be finite and {'nonnegative' if zero else 'positive'}")
    return v

def _center(value, unit):
    return _vec(np.asarray(_vec(value,"center"))*_scale(unit),"center")

@dataclass(frozen=True)
class Region:
    """Immutable geometric expression; construct using the public factories."""
    kind: str
    parameters: tuple

    def _combine(self, other, kind):
        if not isinstance(other, Region):
            return NotImplemented
        return Region(kind, (self, other))
    def __and__(self, other): return self._combine(other, "and")
    def __or__(self, other): return self._combine(other, "or")
    def __sub__(self, other): return self._combine(other, "difference")
    def __invert__(self): return Region("not", (self,))

    def contains(self, position, *, unit="pc"):
        """Return membership for an array of points with shape (..., 3)."""
        p = np.asarray(position, dtype=float)*_scale(unit)
        if p.ndim == 0 or p.shape[-1] != 3 or np.any(~np.isfinite(p)):
            raise ValueError("positions must be finite with shape (..., 3)")
        return self._contains(p)

    def _contains(self, p):
        k, a = self.kind, self.parameters
        if k == "and": return a[0]._contains(p) & a[1]._contains(p)
        if k == "or": return a[0]._contains(p) | a[1]._contains(p)
        if k == "difference": return a[0]._contains(p) & ~a[1]._contains(p)
        if k == "not": return ~a[0]._contains(p)
        if k == "box":
            return np.all((p >= a[0]) & (p <= a[1]), axis=-1)
        r = p-a[0]
        if k in ("sphere","shell"):
            d = np.linalg.norm(r,axis=-1)
            return (d >= a[1]) & (d <= a[2])
        s = np.sum(r*a[1],axis=-1)
        if k == "slab": return np.abs(s) <= a[2]
        perp = np.linalg.norm(r-s[...,None]*a[1],axis=-1)
        if k == "cylinder": return (np.abs(s) <= a[3]) & (perp <= a[2])
        if k in ("cone","bicone"):
            # Finite radial extent, not axial height. Apex belongs if Rin=0.
            d = np.linalg.norm(r,axis=-1)
            axial = np.abs(s) if k == "bicone" else s
            return (d >= a[3]) & (d <= a[4]) & (axial >= d*a[2])
        raise ValueError(f"Unknown region kind: {k}")

    def _bounds(self,p,h):
        """Conservative definitely-inside, definitely-outside cell masks."""
        k,a=self.kind,self.parameters
        if k in ("and","or","difference","not"):
            i,o=a[0]._bounds(p,h)
            if k=="not": return o,i
            j,q=a[1]._bounds(p,h)
            if k=="and": return i&j,o|q
            if k=="or": return i|j,o&q
            return i&q,o|j
        if k=="box":
            return np.all((p-h>=a[0])&(p+h<=a[1]),axis=-1), np.any((p+h<a[0])|(p-h>a[1]),axis=-1)
        r=p-a[0]; radius=np.linalg.norm(h,axis=-1)
        d=np.linalg.norm(r,axis=-1)
        if k in ("sphere","shell"):
            return ((a[1]==0)|(d-radius>=a[1]))&(d+radius<=a[2]), (d+radius<a[1])|(d-radius>a[2])
        s=np.sum(r*a[1],axis=-1)
        ds=np.sum(h*np.abs(a[1]),axis=-1)
        if k=="slab": return np.abs(s)+ds<=a[2], np.abs(s)-ds>a[2]
        if k=="cylinder":
            perp=np.linalg.norm(r-s[...,None]*a[1],axis=-1)
            return (np.abs(s)+ds<=a[3])&(perp+radius<=a[2]), (np.abs(s)-ds>a[3])|(perp-radius>a[2])
        axial=np.abs(s) if k=="bicone" else s
        margin=axial-d*a[2]; error=ds+radius*a[2]
        return (d-radius>=a[3])&(d+radius<=a[4])&(margin>=error), (d+radius<a[3])|(d-radius>a[4])|(margin < -error)

def box(*, xlim, ylim, zlim, unit="pc"):
    """Axis-aligned box with explicit lower and upper coordinates."""
    limits=np.asarray([xlim,ylim,zlim],dtype=float)*_scale(unit)
    if limits.shape!=(3,2) or not np.all(np.isfinite(limits)) or np.any(limits[:,1]<=limits[:,0]):
        raise ValueError("Box limits must be finite, strictly increasing pairs")
    return Region("box",(tuple(limits[:,0]),tuple(limits[:,1])))

def sphere(*, center=(0,0,0), radius, unit="pc"):
    return Region("sphere",(_center(center,unit),0.,_length(radius,unit,"radius")))

def shell(*, center=(0,0,0), inner_radius, outer_radius, unit="pc"):
    lo=_length(inner_radius,unit,"inner_radius",True); hi=_length(outer_radius,unit,"outer_radius")
    if lo>=hi: raise ValueError("inner_radius must be smaller than outer_radius")
    return Region("shell",(_center(center,unit),lo,hi))

def cylinder(*, center=(0,0,0), axis=(0,0,1), radius, height, unit="pc"):
    return Region("cylinder",(_center(center,unit),_axis(axis),_length(radius,unit,"radius"),_length(height,unit,"height")/2))

def slab(*, center=(0,0,0), axis=(0,0,1), thickness, unit="pc"):
    return Region("slab",(_center(center,unit),_axis(axis),_length(thickness,unit,"thickness")/2))

def cone(*, center=(0,0,0), axis=(0,0,1), half_opening_angle, outer_radius, inner_radius=0., unit="pc", bipolar=False):
    """Cone with spherical radial truncation; opening angle in degrees."""
    angle=float(half_opening_angle)
    if not np.isfinite(angle) or not 0<angle<90:
        raise ValueError("half_opening_angle must be between 0 and 90 degrees")
    lo=_length(inner_radius,unit,"inner_radius",True); hi=_length(outer_radius,unit,"outer_radius")
    if lo>=hi: raise ValueError("inner_radius must be smaller than outer_radius")
    return Region("bicone" if bipolar else "cone",(_center(center,unit),_axis(axis),float(np.cos(np.deg2rad(angle))),lo,hi))

def bicone(**kwargs):
    return cone(**kwargs,bipolar=True)

@dataclass(frozen=True)
class RegionSelection:
    """Parent cell lattice and aligned selected volume fractions (0 to 1)."""
    cells: HydroCells
    region: Region
    weights: np.ndarray
    method: str
    subdivisions: int

    def __post_init__(self):
        w=np.array(self.weights,dtype=float,copy=True)
        if w.shape!=self.cells.cell_volume.shape or np.any(~np.isfinite(w)) or np.any((w<0)|(w>1)):
            raise ValueError("Invalid aligned volume fractions")
        w.flags.writeable=False
        object.__setattr__(self,"weights",w)

    @property
    def effective_volume_cm3(self):
        return float(np.dot(self.weights,self.cells.cell_volume))
    @property
    def effective_volume_pc3(self):
        return self.effective_volume_cm3/PC**3
    @property
    def selected_cells(self):
        return int(np.count_nonzero(self.weights))
    @property
    def partial_cells(self):
        """Count genuine boundary fractions, ignoring endpoint roundoff only."""
        tol=1e-12
        return int(np.count_nonzero((self.weights>tol)&(self.weights<1-tol)))

    def apply(self,line):
        """Attach selection to existing intrinsic line emission without recomputing it."""
        from .emission import LineEmission
        if not isinstance(line,LineEmission) or line.plasma.cells is not self.cells:
            raise ValueError("Selection and line must share the same parent HydroCells")
        if line.plasma.selection is not None:
            raise ValueError("Line already selected; combine geometries before sampling")
        return replace(line,plasma=replace(line.plasma,selection=self))

def _box_boundaries(region):
    """Collect partition planes for an expression built entirely from boxes."""
    if region.kind=="box":
        return [list(v) for v in zip(*region.parameters)]
    if region.kind not in ("and","or","difference","not"):
        return None
    parts=[_box_boundaries(r) for r in region.parameters]
    if any(p is None for p in parts): return None
    return [sorted(set(x for p in parts for x in p[j])) for j in range(3)]

def _exact_boxes(region,p,w,planes):
    # Intersect the cell with the disjoint rectangular partition defined by
    # every box face. This also handles complements and overlapping boxes.
    intervals=[list(zip([-np.inf]+a,a+[np.inf])) for a in planes]
    lo=p-w/2; hi=p+w/2
    result=np.zeros(len(p))
    for x in intervals[0]:
        dx=np.maximum(0.,np.minimum(hi[:,0],x[1])-np.maximum(lo[:,0],x[0]))/w[:,0]
        if not np.any(dx): continue
        for y in intervals[1]:
            dy=np.maximum(0.,np.minimum(hi[:,1],y[1])-np.maximum(lo[:,1],y[0]))/w[:,1]
            if not np.any(dx*dy): continue
            for z in intervals[2]:
                dz=np.maximum(0.,np.minimum(hi[:,2],z[1])-np.maximum(lo[:,2],z[0]))/w[:,2]
                overlap=dx*dy*dz
                if not np.any(overlap): continue
                # Membership is constant in the interior of every partition.
                idx=np.flatnonzero(overlap)
                sample=np.column_stack([np.minimum(hi[idx,j],ab[1])/2+
                    np.maximum(lo[idx,j],ab[0])/2 for j,ab in enumerate((x,y,z))])
                result[idx]+=overlap[idx]*region._contains(sample)
    return np.clip(result,0.,1.)

def select_region(cells, region, *, method="center", subdivisions=4, chunk_size=65536):
    """Select an unchanged parent lattice. Center or fractional volume weighting.

    Box-only expressions use exact overlap. Other fractional geometries use uniform
    midpoint subcells per axis, with conservative interior/exterior shortcuts.
    Refine subdivisions and compare results for curved boundaries.
    """
    if not isinstance(cells,HydroCells) or not isinstance(region,Region):
        raise TypeError("Expected HydroCells and Region")
    if method not in ("center","fractional"):
        raise ValueError("method must be 'center' or 'fractional'")
    for val,name in ((subdivisions,"subdivisions"),(chunk_size,"chunk_size")):
        if isinstance(val,(bool,np.bool_)) or not isinstance(val,(int,np.integer)) or val<1:
            raise ValueError(f"{name} must be a positive integer")
    n=len(cells.cell_volume)
    if n==0 or len(cells.position_cm)!=3 or len(cells.width_cm)!=3:
        raise ValueError("Expected nonempty Cartesian cell geometry")
    if any(np.asarray(a).shape!=(n,) or np.any(~np.isfinite(a)) for a in (*cells.position_cm,*cells.width_cm,cells.cell_volume)):
        raise ValueError("Invalid aligned geometry")
    if any(np.any(a<=0) for a in cells.width_cm) or not np.allclose(cells.cell_volume,np.prod(cells.width_cm,axis=0),rtol=1e-8,atol=0):
        raise ValueError("Invalid cell widths or volumes")
    weights=np.zeros(n)
    planes=_box_boundaries(region) if method=="fractional" else None
    for start in range(0,n,chunk_size):
        stop=min(start+chunk_size,n)
        p=np.column_stack([x[start:stop] for x in cells.position_cm])
        w=np.column_stack([x[start:stop] for x in cells.width_cm])
        h=w/2
        if method=="center":
            weights[start:stop]=region._contains(p)
        elif region.kind=="box":
            lo,hi=region.parameters
            overlap=np.maximum(0.,np.minimum(p+h,hi)-np.maximum(p-h,lo))
            weights[start:stop]=np.prod(np.clip(overlap/w,0.,1.),axis=-1)
        elif planes is not None:
            weights[start:stop]=_exact_boxes(region,p,w,planes)
        else:
            inside,outside=region._bounds(p,h)
            local=inside.astype(float)
            idx=np.flatnonzero(~(inside|outside))
            if idx.size:
                pp,ww=p[idx],w[idx]
                count=np.zeros(idx.size,dtype=np.int64)
                offsets=(np.arange(subdivisions)+.5)/subdivisions-.5
                for x in offsets:
                    for y in offsets:
                        for z in offsets:
                            count+=region._contains(pp+ww*(x,y,z))
                local[idx]=count/float(subdivisions**3)
            weights[start:stop]=local
    return RegionSelection(cells,region,weights,method,int(subdivisions))
