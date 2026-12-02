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

    def __post_init__(self):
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

def physical_cells(pos, widths, vel, rho, p, *, units, mu, time, source, passive_scalars=None):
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
                      {name:arr(x) for name,x in (passive_scalars or {}).items()})
