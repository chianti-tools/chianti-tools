"""Physical cell predicates and conservative region-aware selection.

Predicates refer to the cell's original averaged state, not interpolated
subcell fields. Boolean expressions operate on masks before multiplication
by any geometric volume fraction.
"""
from __future__ import annotations
from dataclasses import dataclass, replace
import numpy as np
from .regions import RegionSelection, _axis, _vec
from .readers import HydroCells
from .readers._common import PC
from . import model
from .model import PlasmaState

_FIELDS = ("temperature","mass_density","pressure","hydrogen_density",
           "electron_density","nuclei_density","electron_per_hydrogen",
           "mean_molecular_weight","vx_kms","vy_kms","vz_kms","speed_kms",
           "los_velocity_kms","radial_velocity_kms","ion_fraction","ion_density",
           "passive_scalar")
_PLASMA = ("hydrogen_density","electron_density","nuclei_density",
           "electron_per_hydrogen","mean_molecular_weight","ion_fraction","ion_density")

@dataclass(frozen=True)
class PhysicalFilter:
    """Immutable Boolean expression; construct leaves with field_range."""
    kind: str
    parameters: tuple

    def _combine(self,other,kind):
        if not isinstance(other,PhysicalFilter): return NotImplemented
        return PhysicalFilter(kind,(self,other))
    def __and__(self,other): return self._combine(other,"and")
    def __or__(self,other): return self._combine(other,"or")
    def __sub__(self,other): return self._combine(other,"difference")
    def __invert__(self): return PhysicalFilter("not",(self,))

    def evaluate(self,source):
        """Evaluate an aligned Boolean mask on HydroCells or PlasmaState."""
        if not isinstance(source,(HydroCells,PlasmaState)):
            raise TypeError("Expected HydroCells or PlasmaState")
        return self._evaluate(source,{})

    def _evaluate(self,source,cache):
        k,a=self.kind,self.parameters
        if k=="not": return ~a[0]._evaluate(source,cache)
        if k in ("and","or","difference"):
            x=a[0]._evaluate(source,cache); y=a[1]._evaluate(source,cache)
            if k=="and": return x&y
            if k=="or": return x|y
            return x&~y
        if k!="range": raise ValueError(f"Unknown filter kind: {k}")
        field,lo,hi,ion,scalar,axis,center=a
        key=(field,ion,scalar,axis,center)
        if key not in cache:
            cache[key]=_values(source,*key)
        values=cache[key]
        result=np.ones(values.shape,dtype=bool)
        if lo is not None: result &= values>=lo
        if hi is not None: result &= values<=hi
        return result

def field_range(field, lower=None, upper=None, *, ion=None, scalar=None,
                axis=None, center_pc=None):
    """Inclusive range, with None for an unbounded end.

    temperature K; mass_density g/cm3; pressure dyn/cm2;
    hydrogen/electron/nuclei/ion_density cm^-3; fractions, electron/H
    and mean molecular weight dimensionless; velocities km/s. Explicit
    ion is required for ion_fraction/ion_density and scalar for
    passive_scalar. LOS direction and radial center are explicit.
    """
    if field not in _FIELDS: raise ValueError(f"Unknown physical field {field!r}; choose {_FIELDS}")
    if lower is None and upper is None: raise ValueError("Provide at least one bound")
    def bound(v):
        if v is None: return None
        if isinstance(v,(bool,np.bool_)): raise ValueError("Range bounds must be numeric")
        v=float(v)
        if not np.isfinite(v): raise ValueError("Range bounds must be finite or None")
        return v
    lo,hi=bound(lower),bound(upper)
    if lo is not None and hi is not None and lo>hi: raise ValueError("lower exceeds upper")
    if (ion is not None)!=(field in ("ion_fraction","ion_density")):
        raise ValueError("ion is required only for ion_fraction or ion_density")
    if ion is not None and (not isinstance(ion,str) or not ion.strip()): raise ValueError("ion must be a nonempty string")
    if (scalar is not None)!=(field=="passive_scalar"):
        raise ValueError("scalar is required only for passive_scalar")
    if scalar is not None and (not isinstance(scalar,str) or not scalar.strip()): raise ValueError("scalar must be a nonempty string")
    if (axis is not None)!=(field=="los_velocity_kms"):
        raise ValueError("axis is required only for los_velocity_kms")
    if (center_pc is not None)!=(field=="radial_velocity_kms"):
        raise ValueError("center_pc is required only for radial_velocity_kms")
    axis=_axis(axis) if axis is not None else None
    center=_vec(center_pc,"center_pc") if center_pc is not None else None
    return PhysicalFilter("range",(field,lo,hi,ion,scalar,axis,center))

def _values(source,field,ion,scalar,axis,center):
    plasma=source if isinstance(source,PlasmaState) else None
    cells=source.cells if plasma is not None else source
    if field in _PLASMA:
        if plasma is None: raise ValueError(f"{field} requires PlasmaState")
        a=plasma.ion_fraction(ion) if field=="ion_fraction" else plasma.ion_density(ion) if field=="ion_density" else getattr(plasma,field)
    elif field in ("temperature","mass_density","pressure"):
        a=getattr(cells,field)
    elif field=="passive_scalar":
        if scalar not in cells.passive_scalars:
            raise ValueError(f"Passive scalar {scalar!r} unavailable; available: {list(cells.passive_scalars)}")
        a=cells.passive_scalars[scalar]
    else:
        v=tuple(np.asarray(x,dtype=float)/1e5 for x in cells.velocity_cm_s)
        if len(v)!=3 or any(x.shape!=cells.cell_volume.shape or not np.isfinite(x).all() for x in v):
            raise ValueError("Invalid aligned velocity components")
        if field in ("vx_kms","vy_kms","vz_kms"):
            a=v["xyz".index(field[1])]
        elif field=="speed_kms":
            a=np.hypot(np.hypot(v[0],v[1]),v[2])
        elif field=="los_velocity_kms":
            a=sum(x*d for x,d in zip(v,axis))
        else:
            r=tuple(np.asarray(x,dtype=float)/PC-c for x,c in zip(cells.position_cm,center))
            if len(r)!=3 or any(x.shape!=cells.cell_volume.shape or not np.isfinite(x).all() for x in r):
                raise ValueError("Invalid aligned radial positions")
            radius=np.hypot(np.hypot(r[0],r[1]),r[2])
            a=np.zeros_like(radius)
            np.divide(sum(x*y for x,y in zip(v,r)),radius,out=a,where=radius>0)
    a=np.asarray(a,dtype=float)
    if a.shape!=cells.cell_volume.shape or not np.isfinite(a).all():
        raise ValueError(f"Nonfinite or unaligned physical field: {field}")
    return a

@dataclass(frozen=True)
class FilterSelection(RegionSelection):
    """Combined geometric weights and a binary physical-cell mask."""
    predicate: PhysicalFilter
    mask: np.ndarray
    geometry: RegionSelection | None
    source_plasma: model.PlasmaState | None

    def __post_init__(self):
        super().__post_init__()
        m=np.asarray(self.mask)
        if m.dtype!=np.bool_ or m.shape!=self.weights.shape: raise ValueError("Invalid physical mask")
        m=m.copy(); m.flags.writeable=False
        object.__setattr__(self,"mask",m)
        if self.geometry is not None and self.geometry.cells is not self.cells: raise ValueError("Geometry parent mismatch")
        if self.source_plasma is not None and self.source_plasma.cells is not self.cells: raise ValueError("Plasma parent mismatch")
        expected=m if self.geometry is None else self.geometry.weights*m
        if not np.array_equal(self.weights,expected): raise ValueError("Weights must equal geometric fractions times mask")

    @property
    def matching_cells(self):
        """Count of physical predicate matches before geometric selection."""
        return int(np.count_nonzero(self.mask))

    def state(self):
        """Attach to original plasma without recomputing atomic populations."""
        if self.source_plasma is None: raise ValueError("Hydro-only selection: use plasma_state(selection, composition)")
        return replace(self.source_plasma,selection=self)

    def apply(self,line):
        """Attach to an existing line on the same original plasma or cells."""
        from .emission import LineEmission
        if not isinstance(line,LineEmission) or line.plasma.cells is not self.cells:
            raise ValueError("Selection and line must share the same parent cells")
        if self.source_plasma is not None and line.plasma is not self.source_plasma:
            raise ValueError("Filter must be applied to the plasma used to evaluate it")
        if line.plasma.selection is not None and line.plasma.selection is not self.geometry:
            raise ValueError("Line already selected with a different selection")
        return replace(line,plasma=replace(line.plasma,selection=self))

def _select(source,predicate,geometry):
    if not isinstance(predicate,PhysicalFilter): raise TypeError("Expected PhysicalFilter")
    plasma=source if isinstance(source,PlasmaState) else None
    cells=source.cells if plasma is not None else source
    existing=plasma.selection if plasma is not None else None
    if isinstance(existing,FilterSelection): raise ValueError("Combine physical predicates before selecting, not sequentially")
    if geometry is None: geometry=existing
    if existing is not None and existing is not geometry: raise ValueError("Conflicting spatial selections")
    if geometry is not None and (not isinstance(geometry,RegionSelection) or isinstance(geometry,FilterSelection) or geometry.cells is not cells):
        raise ValueError("Use an unfiltered RegionSelection from the same cells")
    v=np.asarray(cells.cell_volume)
    if v.ndim!=1 or not v.size or not np.isfinite(v).all() or np.any(v<=0):
        raise ValueError("Invalid cell volumes")
    mask=predicate.evaluate(source)
    weights=mask.astype(float) if geometry is None else geometry.weights*mask
    return FilterSelection(cells,None if geometry is None else geometry.region,
        weights,"none" if geometry is None else geometry.method,
        1 if geometry is None else geometry.subdivisions,predicate,mask,geometry,plasma)

def filter_cells(cells,predicate,*,geometry=None):
    """Select hydro fields before constructing plasma; no ion fields allowed."""
    if not isinstance(cells,HydroCells): raise TypeError("Expected HydroCells")
    return _select(cells,predicate,geometry)

def filter_plasma(plasma,predicate,*,geometry=None):
    """Select plasma fields, optionally within an existing spatial selection."""
    if not isinstance(plasma,PlasmaState): raise TypeError("Expected PlasmaState")
    return _select(plasma,predicate,geometry)
