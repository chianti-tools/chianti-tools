"""Python test helpers equivalent to proEQUIB IDL recomb_n_ii_new/recomb_o_ii_new.

These functions are intended for benchmarking chianti-tools against AtomNeb-py
and the private proEQUIB IDL routines.  They accept AtomNeb-py-style arrays or
mappings returned by functions such as::

    atomneb.read_aeff_n_ii_fsl13(...)
    atomneb.read_aeff_o_ii_ssb17(...)

The input atomic-data objects can be dicts, Astropy tables, NumPy structured
arrays, or record arrays, provided they expose fields named like
``wavelength``/``Wavelength`` and ``aeff``/``Aeff``.

The implemented equations follow the attached IDL code:

    abundance = I_obs / (100 * line_emissivity / Hbeta_emissivity)

where I_obs is an Hbeta=100 relative line intensity.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

H_PLANCK = 6.62606957e-27  # erg s
C_LIGHT = 2.99792458e10    # cm s^-1


@dataclass(frozen=True)
class ORLResult:
    """Detailed output for one ORL abundance calculation."""

    abundance: float
    intensity_for_abundance_1: float
    emissivity: float
    hbeta_emissivity: float
    wavelength: float
    matched_index: int


def _field(data: Any, names: Sequence[str]) -> np.ndarray:
    """Return a column/field from dict, Astropy Table, recarray, or object."""

    # Mapping/dict-like
    if isinstance(data, Mapping):
        lower = {str(k).lower(): k for k in data.keys()}
        for name in names:
            key = lower.get(name.lower())
            if key is not None:
                return np.asarray(data[key])

    # Astropy Table / numpy structured array / recarray
    dtype_names = getattr(getattr(data, "dtype", None), "names", None)
    colnames = getattr(data, "colnames", None)
    candidates: Iterable[str] = colnames if colnames is not None else (dtype_names or [])
    lower = {str(k).lower(): k for k in candidates}
    for name in names:
        key = lower.get(name.lower())
        if key is not None:
            return np.asarray(data[key])

    # Attribute-style access
    for name in names:
        for attr in {name, name.lower(), name.upper(), name.capitalize()}:
            if hasattr(data, attr):
                return np.asarray(getattr(data, attr))

    raise KeyError(f"Could not find any of fields {names!r} in data object")


def _match_wavelength(data: Any, wavelength: float, tol: float = 0.01) -> int:
    """IDL-like wavelength match.

    The IDL code selects all rows within 0.01 A.  If more than one row is found,
    it chooses the row with the minimum matching wavelength, then the first row.
    """

    waves = np.asarray(_field(data, ["wavelength", "Wavelength", "wave", "Wave"]), dtype=float)
    loc = np.where(np.abs(waves - float(wavelength)) <= tol)[0]
    if loc.size == 0:
        nearest = int(np.argmin(np.abs(waves - float(wavelength))))
        raise ValueError(
            f"No line within {tol:g} A of {wavelength:g}; nearest is "
            f"{waves[nearest]:g} A at index {nearest}"
        )
    if loc.size > 1:
        min_wave = np.min(waves[loc])
        loc = loc[waves[loc] == min_wave]
    return int(loc[0])


def _row_aeff(data: Any, idx: int) -> np.ndarray:
    """Return the Aeff/emissivity grid for one line."""

    aeff = _field(data, ["aeff", "Aeff", "emissivity", "Emissivity"])
    arr = np.asarray(aeff[idx], dtype=float)
    return np.squeeze(arr)


def _interp2d_linear(z: np.ndarray, x_grid: np.ndarray, y_grid: np.ndarray, x: float, y: float) -> float:
    """Bilinear interpolation on a regular grid.

    Accepts z shaped either (len(x_grid), len(y_grid)) or (len(y_grid), len(x_grid)).
    The IDL comments say "Bilinearly interpolate"; this helper intentionally uses
    linear interpolation for reproducibility and no SciPy dependency.
    """

    z = np.asarray(z, dtype=float)
    x_grid = np.asarray(x_grid, dtype=float)
    y_grid = np.asarray(y_grid, dtype=float)

    if z.ndim == 1:
        if z.size != x_grid.size * y_grid.size:
            raise ValueError(
                f"Flat grid has {z.size} values but expected {x_grid.size * y_grid.size}"
            )
        z = z.reshape((x_grid.size, y_grid.size))
    elif z.shape == (y_grid.size, x_grid.size):
        z = z.T
    elif z.shape != (x_grid.size, y_grid.size):
        raise ValueError(
            f"Unsupported grid shape {z.shape}; expected {(x_grid.size, y_grid.size)} "
            f"or {(y_grid.size, x_grid.size)}"
        )

    x = float(np.clip(x, x_grid.min(), x_grid.max()))
    y = float(np.clip(y, y_grid.min(), y_grid.max()))

    ix = int(np.searchsorted(x_grid, x, side="right") - 1)
    iy = int(np.searchsorted(y_grid, y, side="right") - 1)
    ix = max(0, min(ix, x_grid.size - 2))
    iy = max(0, min(iy, y_grid.size - 2))

    x0, x1 = x_grid[ix], x_grid[ix + 1]
    y0, y1 = y_grid[iy], y_grid[iy + 1]
    tx = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
    ty = 0.0 if y1 == y0 else (y - y0) / (y1 - y0)

    z00 = z[ix, iy]
    z10 = z[ix + 1, iy]
    z01 = z[ix, iy + 1]
    z11 = z[ix + 1, iy + 1]
    return float((1 - tx) * (1 - ty) * z00 + tx * (1 - ty) * z10 + (1 - tx) * ty * z01 + tx * ty * z11)


def _hbeta_emissivity(temperature: float, density: float, h_i_aeff_data: Any = None, hbeta_emissivity: float | None = None) -> float:
    """Return Hbeta emissivity using chianti-tools if not supplied explicitly."""

    if hbeta_emissivity is not None:
        return float(hbeta_emissivity)
    try:
        from chianti_tools import rc

        return float(rc.calc_emiss_h_beta(float(temperature), float(density), h_i_aeff_data=h_i_aeff_data))
    except Exception as exc:  # pragma: no cover - depends on local data install
        raise RuntimeError(
            "hbeta_emissivity was not provided and chianti_tools.rc.calc_emiss_h_beta "
            "could not be used. Pass hbeta_emissivity=... explicitly."
        ) from exc


def recomb_n_ii_new(
    n_ii_rc_data_br: Any,
    n_ii_rc_data: Any,
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    wavelength: float,
    iobs: float,
    *,
    hbeta_emissivity: float | None = None,
    return_details: bool = False,
) -> float | ORLResult:
    """Python equivalent of the IDL ``recomb_n_ii_new`` abundance function.

    Parameters match the IDL routine.  ``iobs`` is the observed dereddened line
    intensity relative to Hbeta=100.  The FSL13 N II grid is clipped to
    125--20000 K and 100--100000 cm^-3, as in the IDL code.
    """

    te = float(np.clip(float(temperature), 125.0, 20000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))

    # Branching-ratio table is matched for IDL parity, but the IDL routine does
    # not multiply by the branching ratio in the final emissivity expression.
    _ = _match_wavelength(n_ii_rc_data_br, wavelength, tol=0.01)
    idx = _match_wavelength(n_ii_rc_data, wavelength, tol=0.01)
    lamb = float(_field(n_ii_rc_data, ["wavelength", "Wavelength", "wave", "Wave"])[idx])
    aeff_grid = _row_aeff(n_ii_rc_data, idx)

    dens_grid = np.log10(np.array([1.0e2, 1.0e3, 1.0e4, 1.0e5], dtype=float))
    temp_grid = np.log10(np.array([125.0, 500.0, 1000.0, 5000.0, 10000.0, 15000.0, 20000.0], dtype=float))

    # IDL call: _interp2d(n_ii_ems1, temp_grid, dens_grid, temp_log, dens_log)
    aeff0 = _interp2d_linear(aeff_grid, temp_grid, dens_grid, np.log10(te), np.log10(ne))
    line_emissivity = aeff0 * 1.0e-15 * (H_PLANCK * C_LIGHT * 1.0e8 / lamb)

    hbeta = _hbeta_emissivity(temperature, density, h_i_aeff_data, hbeta_emissivity)
    intensity_for_abundance_1 = 100.0 * line_emissivity / hbeta
    abundance = float(iobs) / intensity_for_abundance_1

    if return_details:
        return ORLResult(abundance, intensity_for_abundance_1, line_emissivity, hbeta, lamb, idx)
    return float(abundance)


def recomb_o_ii_new(
    o_ii_rc_data_br: Any,
    o_ii_rc_data: Any,
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    wavelength: float,
    iobs: float,
    *,
    hbeta_emissivity: float | None = None,
    return_details: bool = False,
) -> float | ORLResult:
    """Python equivalent of the IDL ``recomb_o_ii_new`` abundance function.

    Parameters match the IDL routine.  ``iobs`` is the observed dereddened line
    intensity relative to Hbeta=100.  The SSB17 O II grid is clipped to
    100--25000 K and 100--100000 cm^-3, as in the IDL code.
    """

    te = float(np.clip(float(temperature), 100.0, 25000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))

    # Branching-ratio table is matched for IDL parity, but the IDL routine does
    # not multiply by Br_A/Br_B/Br_C in the final emissivity expression.
    _ = _match_wavelength(o_ii_rc_data_br, wavelength, tol=0.01)
    idx = _match_wavelength(o_ii_rc_data, wavelength, tol=0.01)
    lamb = float(_field(o_ii_rc_data, ["wavelength", "Wavelength", "wave", "Wave"])[idx])
    emiss_grid = _row_aeff(o_ii_rc_data, idx)

    dens_grid = 0.2 * np.arange(16, dtype=float) + 2.0
    temp_grid = 0.1 * np.arange(25, dtype=float) + 2.0

    # IDL call: _interp2d(o_ii_ems1, dens_grid, temp_grid, dens_log, temp_log)
    line_emissivity = _interp2d_linear(emiss_grid, dens_grid, temp_grid, np.log10(ne), np.log10(te))

    hbeta = _hbeta_emissivity(temperature, density, h_i_aeff_data, hbeta_emissivity)
    intensity_for_abundance_1 = 100.0 * line_emissivity / hbeta
    abundance = float(iobs) / intensity_for_abundance_1

    if return_details:
        return ORLResult(abundance, intensity_for_abundance_1, line_emissivity, hbeta, lamb, idx)
    return float(abundance)


# Aliases with names that make the benchmark intent explicit.
calc_abund_n_ii_fsl13_like_proequib = recomb_n_ii_new
calc_abund_o_ii_ssb17_like_proequib = recomb_o_ii_new
