"""Composition and physical plasma state for optically thin synthesis.

Hydrodynamic temperature is preserved, independently of the post-processing
ionization state. Densities are in cm^-3; abundances are number ratios to H.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from types import MappingProxyType
from collections.abc import Mapping
import numpy as np

from .. import cie
from ..io import _Z_BY_ELEMENT
from .readers import HydroCells
from .readers._common import MH, KB

# Conventional atomic weights; mass per H uses weights relative to hydrogen,
# consistent with the existing reader's m_H convention. Electron/ion binding
# mass differences and isotope-specific mixtures are neglected.
_WEIGHTS = (0., 1.008, 4.002602, 6.94, 9.0121831, 10.81, 12.011,
            14.007, 15.999, 18.998403163, 20.1797, 22.98976928,
            24.305, 26.9815385, 28.085, 30.973761998, 32.06,
            35.45, 39.948, 39.0983, 40.078, 44.955908, 47.867,
            50.9415, 51.9961, 54.938044, 55.845, 58.933194,
            58.6934, 63.546, 65.38)

def _atomic_number(element):
    if isinstance(element, str):
        try:
            return _Z_BY_ELEMENT[element.strip().lower()]
        except KeyError as exc:
            raise ValueError(f"Unknown element: {element!r}") from exc
    if isinstance(element, (int, np.integer)) and not isinstance(element, (bool,np.bool_)):
        if 1 <= element < len(_WEIGHTS):
            return int(element)
    raise ValueError(f"Unsupported atomic number: {element!r}")

@dataclass(frozen=True)
class Composition:
    """Elemental number abundances (H=1), for elements H through Zn.

    Unlisted elements have abundance zero. No implicit solar mixture is used.
    Supply a CHIANTI abundance file or a mapping of linear number ratios.
    """
    abundances: Mapping
    source: str = "user"

    def __post_init__(self):
        values = {}
        for element, abundance in self.abundances.items():
            z = _atomic_number(element)
            a = float(abundance)
            if z in values:
                raise ValueError(f"Duplicate abundance for Z={z}")
            if not np.isfinite(a) or a < 0:
                raise ValueError("Abundances must be finite and nonnegative")
            values[z] = a
        if values.get(1) != 1.0:
            raise ValueError("Explicit hydrogen abundance must equal 1")
        object.__setattr__(self, "abundances", MappingProxyType(dict(sorted(values.items()))))

    @classmethod
    def hydrogen_helium(cls, helium_to_hydrogen=0.1):
        """Explicit H/He-only mixture; He/H is a number ratio."""
        return cls({"H": 1., "He": helium_to_hydrogen}, source="H/He-only")

    @classmethod
    def from_chianti(cls, path):
        """Load a CHIANTI .abund file (Z, log10 abundance with H=12)."""
        path = Path(path)
        vals = {}
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            words = line.split()
            if not words or words[0].startswith(("#","%",";")):
                continue
            if words[0] == "-1":
                break
            if len(words) < 2:
                raise ValueError(f"Malformed abundance record: {line!r}")
            z = _atomic_number(int(words[0]))
            if z in vals:
                raise ValueError(f"Duplicate abundance for Z={z}")
            loga = float(words[1].replace("D","E").replace("d","e"))
            if not np.isfinite(loga):
                raise ValueError("Nonfinite logarithmic abundance")
            vals[z] = 0.0 if loga <= -99 else 10.**(loga - 12.)
        return cls(vals, source=str(path.resolve()))

    @property
    def mass_per_hydrogen(self):
        """Mass per H nucleus in grams, on the reader's m_H convention."""
        return MH * sum(a * _WEIGHTS[z]/_WEIGHTS[1] for z,a in self.abundances.items())

    @property
    def hydrogen_mass_fraction(self):
        return MH / self.mass_per_hydrogen

    @property
    def nuclei_per_hydrogen(self):
        return sum(self.abundances.values())

    @property
    def max_electrons_per_hydrogen(self):
        return sum(z*a for z,a in self.abundances.items())

    def abundance(self, element):
        return self.abundances.get(_atomic_number(element), 0.)

def _normalized_stages(table, z):
    """Normalize rounding errors at each native temperature node.

    Missing stages are zero only when the remaining fractions sum to unity
    within the explicit tolerance. Reject absent or incomplete populations.
    """
    rows = np.stack([np.asarray(table.fractions.get((z,s), np.zeros_like(table.log_temperature)),
                                dtype=float) for s in range(1,z+2)])
    if not np.all(np.isfinite(rows)) or np.any(rows < 0) or np.any(rows > 1.005):
        raise ValueError(f"Invalid CIE fractions for Z={z}")
    totals = rows.sum(axis=0)
    if np.any(np.abs(totals-1) > 0.005):
        raise ValueError(f"Incomplete CIE ion populations for Z={z}: sum outside 1 +/- 0.005")
    return rows/totals

def _log_grid(table):
    grid = np.asarray(table.log_temperature, dtype=float)
    if grid.ndim != 1 or grid.size < 2 or np.any(~np.isfinite(grid)) or np.any(np.diff(grid)<=0):
        raise ValueError("Invalid CIE temperature grid")
    return grid

def _temperature_log(temperature, grid, bounds):
    logt = np.log10(temperature)
    outside = (logt < grid[0]) | (logt > grid[-1])
    count = int(np.count_nonzero(outside))
    if count and bounds == "raise":
        raise ValueError(f"{count} temperatures outside CIE table [{10**grid[0]:g}, {10**grid[-1]:g}] K")
    return logt, count

@dataclass
class PlasmaState:
    """Aligned plasma quantities; simulation temperature and pressure unchanged.

    mean_molecular_weight is the post-processing particle-count value, not
    necessarily the simulation's hydro_mu. See eos_pressure_ratio for the
    inferred ideal-gas pressure divided by the original hydro pressure.
    """
    cells: HydroCells
    composition: Composition
    ionization: str
    hydrogen_density: np.ndarray
    electron_density: np.ndarray
    electron_per_hydrogen: np.ndarray
    mean_molecular_weight: np.ndarray
    clipped_cells: int = 0
    ioneq_source: str | None = None
    _table: object = field(default=None, repr=False)
    _bounds: str = field(default="raise", repr=False)
    selection: object = field(default=None, repr=False)

    @property
    def temperature(self):
        return self.cells.temperature

    @property
    def hydro_mu(self):
        return self.cells.mu

    @property
    def nuclei_density(self):
        return self.hydrogen_density*self.composition.nuclei_per_hydrogen

    @property
    def eos_pressure_ratio(self):
        """Post-processing ideal-gas pressure / input gas pressure."""
        return (self.nuclei_density+self.electron_density)*KB*self.temperature/self.cells.pressure

    def ion_fraction(self, ion):
        """Normalized CIE fraction, computed on demand for a selected ion."""
        if self._table is None:
            raise ValueError("Ion fractions require ionization='cie'")
        z, stage, _ = cie.ion_to_z_stage(ion)
        grid = _log_grid(self._table)
        logt, _ = _temperature_log(self.temperature, grid, self._bounds)
        return np.interp(logt, grid, _normalized_stages(self._table,z)[stage-1])

    def ion_density(self, ion):
        """Number density of the specified ion in cm^-3."""
        z, _, _ = cie.ion_to_z_stage(ion)
        return self.hydrogen_density*self.composition.abundance(z)*self.ion_fraction(ion)

def plasma_state(cells, composition, *, ionization="cie", electron_per_hydrogen=None,
                 root=None, ioneq_path=None, bounds="raise"):
    """Build an aligned plasma state without changing simulation fields.

    ionization: 'cie' (CHIANTI table), 'fully_ionized' (all nuclei stripped),
    or 'fixed' (explicit electron/H scalar or cell-shaped array).
    bounds: 'raise' or 'clip' for temperatures outside the CIE table.
    root and ioneq_path select the same data as chianti_tools.cie.read_ioneq.
    cells may be a RegionSelection; the full parent state is retained and
    region fractions affect only luminosity integration, not CIE densities.
    A hydro-only FilterSelection is also accepted; a plasma-dependent
    FilterSelection must use its state() method to preserve its composition.
    """
    from .regions import RegionSelection
    from .filters import FilterSelection
    if isinstance(cells,FilterSelection) and cells.source_plasma is not None:
        raise ValueError("Use selection.state() for plasma-dependent filters")
    selection = cells if isinstance(cells, RegionSelection) else None
    if selection is not None:
        cells = selection.cells
    if not isinstance(cells, HydroCells) or not isinstance(composition, Composition):
        raise TypeError("Expected HydroCells and Composition")
    if ionization not in ("cie","fully_ionized","fixed"):
        raise ValueError("Unknown ionization mode")
    if bounds not in ("raise","clip"):
        raise ValueError("bounds must be 'raise' or 'clip'")
    rho = np.asarray(cells.mass_density,dtype=float)
    temperature = np.asarray(cells.temperature,dtype=float)
    pressure = np.asarray(cells.pressure,dtype=float)
    if rho.ndim != 1 or not rho.size or temperature.shape != rho.shape or pressure.shape != rho.shape:
        raise ValueError("Expected aligned flat density, temperature and pressure arrays")
    if any(np.any(~np.isfinite(x)) or np.any(x <= 0) for x in (rho,temperature,pressure)):
        raise ValueError("Plasma density, temperature and pressure must be finite and positive")
    nh = rho/composition.mass_per_hydrogen
    table = None
    clipped = 0
    if ionization != "fixed" and electron_per_hydrogen is not None:
        raise ValueError("electron_per_hydrogen is only valid for fixed ionization")
    if ionization == "cie":
        table = cie.read_ioneq(root=root,path=ioneq_path)
        grid = _log_grid(table)
        logt, clipped = _temperature_log(temperature,grid,bounds)
        charge_grid = np.zeros_like(grid)
        # Interpolate once per cell, not once per stage or element. This is
        # equivalent to summing individually linearly interpolated fractions.
        for z,a in composition.abundances.items():
            if a:
                charge_grid += a*(np.arange(z+1) @ _normalized_stages(table,z))
        ratio = np.interp(logt,grid,charge_grid)
    else:
        value = composition.max_electrons_per_hydrogen if ionization=="fully_ionized" else electron_per_hydrogen
        if value is None:
            raise ValueError("fixed ionization requires electron_per_hydrogen")
        ratio = np.broadcast_to(np.asarray(value,dtype=float),rho.shape).copy()
        if np.any(~np.isfinite(ratio)) or np.any(ratio < 0) or np.any(ratio > composition.max_electrons_per_hydrogen):
            raise ValueError("Electron/H ratio outside physical composition bounds")
    ne = nh*ratio
    mu = (composition.mass_per_hydrogen/MH)/(composition.nuclei_per_hydrogen+ratio)
    return PlasmaState(cells,composition,ionization,nh,ne,ratio,mu,clipped,
                       str(table.path) if table is not None else None,table,bounds,selection)
