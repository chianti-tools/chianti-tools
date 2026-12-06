"""Shared physical cell representation for Cartesian simulations."""
from __future__ import annotations
from dataclasses import dataclass, field
from types import MappingProxyType
import numpy as np

PC = 3.0856775814913673e18
MYR = 3.15576e13
MSUN = 1.98847e33
MH = 1.6735575e-24
KB = 1.380649e-16

@dataclass(frozen=True)
class CodeUnits:
    length_cm: float = PC
    time_s: float = MYR
    mass_g: float = MSUN

    def __post_init__(self):
        if not all(np.isfinite(x) and x > 0 for x in (self.length_cm, self.time_s, self.mass_g)):
            raise ValueError("Code units must be finite and positive")

@dataclass(frozen=True)
class MeshInfo:
    """Per-cell mesh identity, aligned with HydroCells, in snapshot order.

    Level is relative to the root when known. IDs are snapshot-local; their
    provenance and local indexing convention are explicit. None means unknown.
    Geometry is always given by HydroCells, not inferred from the IDs.
    """
    level: np.ndarray | None
    grid_id: np.ndarray | None
    local_cell_id: np.ndarray | None
    provenance: str
    leaf_policy: str
    domain_left_cm: tuple | None = None
    domain_right_cm: tuple | None = None
    root_dimensions: tuple | None = None
    local_id_order: str = "x-fastest"

    def __post_init__(self):
        shapes = set()
        for name in ("level", "grid_id", "local_cell_id"):
            value = getattr(self, name)
            if value is None:
                continue
            a = np.asarray(value)
            if a.ndim != 1 or a.dtype.kind not in "iu" or np.any(a < 0):
                raise ValueError(f"Invalid mesh {name}: expected nonnegative integer vector")
            shapes.add(a.shape)
            a = a.view()
            a.flags.writeable = False
            object.__setattr__(self, name, a)
        if len(shapes) > 1:
            raise ValueError("Mesh identity arrays must align")
        if (self.domain_left_cm is None) != (self.domain_right_cm is None):
            raise ValueError("Both mesh domain edges must be supplied")
        if self.domain_left_cm is not None:
            lo, hi = np.asarray(self.domain_left_cm), np.asarray(self.domain_right_cm)
            if lo.shape != (3,) or hi.shape != (3,) or not np.all(np.isfinite([lo,hi])) or np.any(hi <= lo):
                raise ValueError("Invalid mesh domain")
            object.__setattr__(self, "domain_left_cm", tuple(float(x) for x in lo))
            object.__setattr__(self, "domain_right_cm", tuple(float(x) for x in hi))
        if self.root_dimensions is not None:
            dims = np.asarray(self.root_dimensions)
            if dims.shape != (3,) or dims.dtype.kind not in "iu" or np.any(dims <= 0):
                raise ValueError("Invalid mesh root dimensions")
            object.__setattr__(self, "root_dimensions", tuple(int(x) for x in dims))

@dataclass
class HydroCells:
    """Aligned leaf-cell arrays, in cgs except time_myr. No radial averaging."""
    position_cm: tuple
    width_cm: tuple
    velocity_cm_s: tuple
    mass_density: np.ndarray
    pressure: np.ndarray
    temperature: np.ndarray
    cell_volume: np.ndarray
    time_myr: float | None
    source: str
    mu: float
    passive_scalars: dict = field(default_factory=dict)

    mesh: MeshInfo | None = field(default=None)

    @property
    def refinement_level(self):
        return None if self.mesh is None else self.mesh.level

    @property
    def grid_id(self):
        return None if self.mesh is None else self.mesh.grid_id

    @property
    def local_cell_id(self):
        return None if self.mesh is None else self.mesh.local_cell_id

    def __post_init__(self):
        if self.mesh is not None:
            for a in (self.mesh.level, self.mesh.grid_id, self.mesh.local_cell_id):
                if a is not None and a.shape != self.cell_volume.shape:
                    raise ValueError("Mesh identity must align with HydroCells")
        values={}
        for name, data in self.passive_scalars.items():
            if not isinstance(name,str) or not name.strip():
                raise ValueError("Passive scalar names must be nonempty strings")
            a=np.array(data,dtype=float,copy=True)
            if a.shape!=self.cell_volume.shape or not np.isfinite(a).all():
                raise ValueError(f"Invalid aligned passive scalar: {name}")
            a.flags.writeable=False
            values[name]=a
        self.passive_scalars=MappingProxyType(values)

    def model_inputs(self, *, hydrogen_mass_fraction, electron_per_hydrogen):
        """Explicit composition convention; electron_per_hydrogen may be an array.
        For self-consistent CIE ne, supply a ratio derived from CIE populations.
        """
        X = np.asarray(hydrogen_mass_fraction, dtype=float)
        ratio = np.asarray(electron_per_hydrogen, dtype=float)
        if np.any(~np.isfinite(X)) or np.any((X <= 0) | (X > 1)):
            raise ValueError("Hydrogen mass fraction must be in (0,1]")
        if np.any(~np.isfinite(ratio)) or np.any(ratio < 0):
            raise ValueError("Electron/H ratio must be finite and nonnegative")
        nH = np.broadcast_to(self.mass_density * X / MH, self.mass_density.shape)
        ne = np.broadcast_to(nH * ratio, self.mass_density.shape)
        return dict(temperature=self.temperature, electron_density=ne, hydrogen_density=nH)

def physical_cells(pos, widths, vel, rho, p, *, units, mu, time, source, passive_scalars=None, mesh=None):
    """Convert native code units once; reject mismatched or invalid cells."""
    if not np.isfinite(mu) or mu <= 0:
        raise ValueError("mu must be finite and positive")
    rho = np.asarray(rho, dtype=float).reshape(-1)
    p = np.asarray(p, dtype=float).reshape(-1)
    shape = rho.shape
    if rho.size == 0:
        raise ValueError("No cells")
    def arr(x):
        x = np.asarray(x, dtype=float).reshape(-1)
        if x.shape != shape or np.any(~np.isfinite(x)):
            raise ValueError("Cell fields must have matching sizes and finite values")
        return x
    rho = arr(rho) * units.mass_g / units.length_cm**3
    p = arr(p) * units.mass_g / (units.length_cm * units.time_s**2)
    pos = tuple(arr(x)*units.length_cm for x in pos)
    widths = tuple(arr(x)*units.length_cm for x in widths)
    vel = tuple(arr(x)*units.length_cm/units.time_s for x in vel)
    if np.any(rho <= 0) or np.any(p < 0) or any(np.any(d <= 0) for d in widths):
        raise ValueError("Nonpositive density/cell width or negative pressure")
    T = p * mu * MH / (rho * KB)
    vol = widths[0]*widths[1]*widths[2]
    return HydroCells(pos,widths,vel,rho,p,T,vol,time,source,mu,
                      {name:arr(x) for name,x in (passive_scalars or {}).items()}, mesh=mesh)
