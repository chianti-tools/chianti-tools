#!/usr/bin/env python3
"""Benchmark chianti-tools against ChiantiPy on the same CHIANTI database.

This example is intended as an optional validation script.  It requires
ChiantiPy and a CHIANTI database selected through the standard ``XUVTOP``
environment variable used by ChiantiPy.  The same path is passed to
``chianti_tools.set_root`` so that both packages read the same atomic data.

Example
-------

    export XUVTOP=/path/to/CHIANTI_11.0.2_database
    python examples/benchmark_chiantipy.py

The script compares:

* [S II] temperature from (6716 + 6731) / 4069.
* [S II] density from 6716 / 6731.
* [O III] 5007 emissivity.
* S II level populations.
* chianti-tools S II critical densities as a secondary diagnostic.

Important convention
--------------------

ChiantiPy ``ion.emiss()`` returns line emissivities per steradian and includes
the electron-density factor.  ``chianti_tools.calc_emissivity`` returns the
nebular coefficient per ion per electron, in erg cm^3 s^-1.  Therefore the
ChiantiPy value is converted using ``4*pi / Ne`` before comparison.
"""

from __future__ import annotations

import os
import sys
from typing import Callable

import numpy as np
from scipy.optimize import brentq

try:
    import ChiantiPy.core as ch
except ImportError as exc:  # pragma: no cover - optional example dependency
    raise SystemExit(
        "This example requires ChiantiPy. Install ChiantiPy and set XUVTOP "
        "before running examples/benchmark_chiantipy.py."
    ) from exc

import chianti_tools as ct


def require_xuvtop() -> str:
    """Return the CHIANTI root selected by ChiantiPy's XUVTOP variable."""
    root = os.environ.get("XUVTOP")
    if not root:
        raise SystemExit(
            "Set XUVTOP to a CHIANTI database path before running this example, "
            "for example: export XUVTOP=/path/to/CHIANTI_11.0.2_database"
        )
    return root


def line_axis_emiss_array(emiss_dict: dict) -> np.ndarray:
    """Return a ChiantiPy emissivity array with the line axis first."""
    wavelengths = np.asarray(emiss_dict["wvl"], dtype=float)
    emiss = np.asarray(emiss_dict["emiss"], dtype=float)

    if emiss.ndim == 1:
        if emiss.shape[0] != len(wavelengths):
            raise RuntimeError(
                f"Cannot identify line axis: emiss shape={emiss.shape}, "
                f"nlines={len(wavelengths)}"
            )
        return emiss

    axes = [axis for axis, size in enumerate(emiss.shape) if size == len(wavelengths)]
    if not axes:
        raise RuntimeError(
            f"Cannot identify line axis: emiss shape={emiss.shape}, "
            f"nlines={len(wavelengths)}"
        )
    return np.moveaxis(emiss, axes[0], 0)


def chiantipy_transition_emissivity(
    ion_name: str,
    temperature: float,
    density: float,
    *,
    lower: int,
    upper: int,
    wavelength_hint: float | None = None,
    window: float = 5.0,
) -> tuple[float, float]:
    """Return ChiantiPy emissivity for a transition ``upper -> lower``.

    ``lower`` and ``upper`` are 1-based CHIANTI level numbers.  The level-pair
    matching avoids mistakes from assuming a fixed axis/index convention in
    ``ion.Emiss['emiss']``.
    """
    ion = ch.ion(ion_name, temperature=temperature, eDensity=density)
    ion.emiss()

    wavelengths = np.asarray(ion.Emiss["wvl"], dtype=float)
    emiss = line_axis_emiss_array(ion.Emiss)
    lvl1 = np.asarray(ion.Emiss.get("lvl1", []), dtype=int)
    lvl2 = np.asarray(ion.Emiss.get("lvl2", []), dtype=int)

    if lvl1.size == len(wavelengths) and lvl2.size == len(wavelengths):
        matches = np.where((lvl1 == int(lower)) & (lvl2 == int(upper)))[0]
        if matches.size == 0:
            raise RuntimeError(f"No ChiantiPy transition {upper}->{lower} for {ion_name}.")
        if wavelength_hint is not None and matches.size > 1:
            idx = int(matches[np.argmin(np.abs(wavelengths[matches] - wavelength_hint))])
        else:
            idx = int(matches[0])
    else:
        if wavelength_hint is None:
            raise RuntimeError(
                "ChiantiPy Emiss has no lvl1/lvl2 arrays; provide wavelength_hint."
            )
        idx = int(np.argmin(np.abs(wavelengths - wavelength_hint)))
        if abs(wavelengths[idx] - wavelength_hint) > window:
            raise RuntimeError(
                f"No line near {wavelength_hint} A; nearest is {wavelengths[idx]} A."
            )

    value = np.squeeze(np.asarray(emiss[idx], dtype=float))
    if value.size != 1:
        raise RuntimeError(
            f"Expected scalar emissivity for {ion_name} {upper}->{lower}; "
            f"got shape {value.shape}."
        )
    return float(wavelengths[idx]), float(value)


def chiantipy_sii_temperature_ratio(temperature: float, density: float = 2550.0) -> float:
    """Return ChiantiPy (S II 2->1 + 3->1) / (5->1)."""
    _, e21 = chiantipy_transition_emissivity(
        "s_2", temperature, density, lower=1, upper=2, wavelength_hint=6716.0
    )
    _, e31 = chiantipy_transition_emissivity(
        "s_2", temperature, density, lower=1, upper=3, wavelength_hint=6731.0
    )
    _, e51 = chiantipy_transition_emissivity(
        "s_2", temperature, density, lower=1, upper=5, wavelength_hint=4068.0
    )
    return (e21 + e31) / e51


def chiantipy_sii_density_ratio(density: float, temperature: float = 7000.0) -> float:
    """Return ChiantiPy S II 2->1 / 3->1, matching chianti-tools inputs."""
    _, e21 = chiantipy_transition_emissivity(
        "s_2", temperature, density, lower=1, upper=2, wavelength_hint=6716.0
    )
    _, e31 = chiantipy_transition_emissivity(
        "s_2", temperature, density, lower=1, upper=3, wavelength_hint=6731.0
    )
    return e21 / e31


def find_log_bracket(
    func: Callable[[float], float],
    xmin: float,
    xmax: float,
    *,
    ngrid: int = 200,
    label: str = "root",
) -> tuple[float, float]:
    """Find a logarithmic bracket for a scalar root."""
    xs = np.linspace(np.log10(xmin), np.log10(xmax), ngrid)
    ys = np.array([func(x) for x in xs], dtype=float)
    finite = np.isfinite(ys)
    xs = xs[finite]
    ys = ys[finite]
    if xs.size < 2:
        raise RuntimeError(f"No finite values found for {label}.")

    for i in range(xs.size - 1):
        if ys[i] == 0.0:
            return float(xs[i]), float(xs[i])
        if ys[i] * ys[i + 1] < 0.0:
            return float(xs[i]), float(xs[i + 1])

    raise RuntimeError(
        f"No sign change found for {label}; sampled range was "
        f"[{np.nanmin(ys)}, {np.nanmax(ys)}]."
    )


def solve_chiantipy_temperature(target_ratio: float = 10.753, density: float = 2550.0) -> float:
    """Solve the [S II] temperature benchmark using ChiantiPy."""

    def residual(log_temperature: float) -> float:
        temperature = 10.0**log_temperature
        return chiantipy_sii_temperature_ratio(temperature, density=density) - target_ratio

    a, b = find_log_bracket(residual, 3000.0, 30000.0, label="S II temperature")
    return float(10.0 ** brentq(residual, a, b))


def solve_chiantipy_density(target_ratio: float = 1.506, temperature: float = 7000.0) -> float:
    """Solve the [S II] density benchmark using ChiantiPy."""

    def residual(log_density: float) -> float:
        density = 10.0**log_density
        return chiantipy_sii_density_ratio(density, temperature=temperature) - target_ratio

    a, b = find_log_bracket(residual, 10.0, 1.0e6, label="S II density")
    return float(10.0 ** brentq(residual, a, b))


def chiantipy_population(
    ion_name: str, temperature: float, density: float, level_num: int | None = None
) -> np.ndarray:
    """Return normalized ChiantiPy level populations."""
    ion = ch.ion(ion_name, temperature=temperature, eDensity=density)
    ion.populate()
    pop = np.squeeze(np.asarray(ion.Population["population"], dtype=float))
    if pop.ndim > 1:
        pop = pop[0]
    if level_num is not None:
        pop = pop[:level_num]
    return pop / np.sum(pop)


def population_grid_axis(population_dict: dict, density_grid: np.ndarray, level_num: int) -> np.ndarray:
    """Return ChiantiPy populations as ``(n_density, n_level)``.

    ChiantiPy population arrays can differ in axis order between versions and
    depending on whether scalar or vector temperature/density inputs are used.
    This helper identifies the density axis from the requested density grid and
    then keeps the first available level axis.
    """
    pop = np.asarray(population_dict["population"], dtype=float)
    pop = np.squeeze(pop)

    if pop.ndim == 1:
        raise RuntimeError(
            "Expected a density-grid population array, but ChiantiPy returned "
            f"a 1D array with shape {pop.shape}."
        )

    n_density = len(density_grid)
    density_axes = [axis for axis, size in enumerate(pop.shape) if size == n_density]
    if not density_axes:
        raise RuntimeError(
            f"Cannot identify density axis in ChiantiPy population array: "
            f"shape={pop.shape}, n_density={n_density}."
        )

    pop = np.moveaxis(pop, density_axes[0], 0)
    pop = np.squeeze(pop)

    if pop.ndim != 2:
        raise RuntimeError(
            "Expected ChiantiPy density-grid populations to reduce to a 2D "
            f"array; got shape {pop.shape}."
        )

    # After moving the density axis first, the remaining axis should be levels.
    if pop.shape[0] != n_density and pop.shape[1] == n_density:
        pop = pop.T
    if pop.shape[0] != n_density or pop.shape[1] < level_num:
        raise RuntimeError(
            f"Unexpected ChiantiPy population array shape after axis handling: "
            f"shape={pop.shape}, n_density={n_density}, level_num={level_num}."
        )
    return pop[:, :level_num]


def chiantipy_critical_densities_from_population_turnover(
    ion_name: str,
    temperature: float,
    *,
    level_num: int = 5,
    density_min: float = 1.0,
    density_max: float = 1.0e9,
    n_density: int = 500,
    low_density_points: int = 12,
) -> np.ndarray:
    """Estimate critical densities from ChiantiPy density-grid populations.

    This is an indirect, public-API comparison.  For each excited level, the
    low-density population is approximately linear in electron density.  The
    returned density is where the ChiantiPy population first falls to one half
    of that low-density linear extrapolation.  For a two-level atom this is the
    usual critical-density criterion; for a multi-level ion it is a useful
    benchmark proxy rather than a replacement for an explicit rate-matrix sum.
    """
    density_grid = np.logspace(np.log10(density_min), np.log10(density_max), n_density)
    ion = ch.ion(ion_name, temperature=temperature, eDensity=density_grid)
    ion.populate()
    pop = population_grid_axis(ion.Population, density_grid, level_num)

    ncrit = np.zeros(level_num, dtype=float)
    for ilev in range(1, level_num):
        y = np.asarray(pop[:, ilev], dtype=float)
        finite = np.isfinite(y) & (y > 0.0)
        if finite.sum() < low_density_points + 2:
            ncrit[ilev] = np.nan
            continue

        d = density_grid[finite]
        y = y[finite]
        nlow = min(low_density_points, len(d) // 4)
        slope = np.median(y[:nlow] / d[:nlow])
        if not np.isfinite(slope) or slope <= 0.0:
            ncrit[ilev] = np.nan
            continue

        turnover = y / (slope * d)
        crossing = np.where(turnover <= 0.5)[0]
        if crossing.size == 0:
            ncrit[ilev] = np.nan
            continue

        i = int(crossing[0])
        if i == 0:
            ncrit[ilev] = d[0]
            continue

        # Interpolate in log density against turnover ratio near 0.5.
        x0, x1 = np.log10(d[i - 1]), np.log10(d[i])
        y0, y1 = turnover[i - 1], turnover[i]
        if y1 == y0:
            log_ncrit = x1
        else:
            log_ncrit = x0 + (0.5 - y0) * (x1 - x0) / (y1 - y0)
        ncrit[ilev] = 10.0**log_ncrit

    return ncrit


def chiantipy_to_nebular_coeff(emiss_chiantipy: float, density: float) -> float:
    """Convert ChiantiPy ``ion.emiss()`` output to erg cm^3 s^-1."""
    return float(emiss_chiantipy * 4.0 * np.pi / density)


def main() -> int:
    chianti_root = require_xuvtop()
    ct.set_root(chianti_root)
    print(f"CHIANTI root: {chianti_root}")

    # chianti-tools values.
    ct_te = ct.calc_temperature(
        "s_ii",
        line_flux_ratio=np.float64(10.753),
        density=np.float64(2550.0),
        upper_levels="1,2,1,3/",
        lower_levels="1,5/",
        level_num=5,
    )
    ct_ne = ct.calc_density(
        "s_ii",
        line_flux_ratio=np.float64(1.506),
        temperature=np.float64(7000.0),
        upper_levels="1,2/",
        lower_levels="1,3/",
        level_num=5,
    )
    ct_o3 = ct.calc_emissivity(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        atomic_levels="3,4/",
        level_num=5,
    )
    ct_pop = ct.calc_populations(
        "s_ii", temperature=np.float64(10000.0), density=np.float64(1000.0), level_num=5
    )
    ct_ncrit = ct.calc_crit_density(
        "s_ii", temperature=np.float64(10000.0), level_num=5
    )

    # ChiantiPy values.
    ch_te = solve_chiantipy_temperature(target_ratio=10.753, density=2550.0)
    ch_ne = solve_chiantipy_density(target_ratio=1.506, temperature=7000.0)
    ch_w5007, ch_o3_raw = chiantipy_transition_emissivity(
        "o_3", 10000.0, 5000.0, lower=3, upper=4, wavelength_hint=5007.0
    )
    ch_o3_coeff = chiantipy_to_nebular_coeff(ch_o3_raw, density=5000.0)
    ch_pop = chiantipy_population("s_2", temperature=10000.0, density=1000.0, level_num=5)
    ch_ncrit = chiantipy_critical_densities_from_population_turnover(
        "s_2", temperature=10000.0, level_num=5
    )

    print("\n--- Temperature from [S II] ---")
    print(f"chianti-tools : {ct_te:.12g} K")
    print(f"ChiantiPy     : {ch_te:.12g} K")
    print(f"relative diff : {(ct_te / ch_te - 1.0):+.3e}")

    print("\n--- Density from [S II] ---")
    print(f"chianti-tools : {ct_ne:.12g} cm^-3")
    print(f"ChiantiPy     : {ch_ne:.12g} cm^-3")
    print(f"relative diff : {(ct_ne / ch_ne - 1.0):+.3e}")

    print("\n--- O III 5007 emissivity ---")
    print(f"chianti-tools coefficient        : {ct_o3:.12e} erg cm^3 s^-1")
    print(f"ChiantiPy raw emissivity          : {ch_o3_raw:.12e} at {ch_w5007:.3f} A")
    print(f"ChiantiPy converted coefficient   : {ch_o3_coeff:.12e} erg cm^3 s^-1")
    print(f"ratio chianti-tools / ChiantiPy   : {ct_o3 / ch_o3_coeff:.12g}")

    print("\n--- S II populations, first 5 levels ---")
    print("chianti-tools:", ct_pop)
    print("ChiantiPy    :", ch_pop)
    print("difference   :", ct_pop - ch_pop)

    print("\n--- S II critical densities ---")
    print("method      : ChiantiPy values are estimated indirectly from a density-grid")
    print("              population-turnover criterion, not from a direct public")
    print("              critical-density API.")
    print("chianti-tools:", ct_ncrit)
    print("ChiantiPy    :", ch_ncrit)
    print("difference   :", ct_ncrit - ch_ncrit)
    print("relative diff:", np.divide(ct_ncrit, ch_ncrit, out=np.full_like(ct_ncrit, np.nan), where=ch_ncrit != 0.0) - 1.0)

    return 0


if __name__ == "__main__":
    sys.exit(main())
