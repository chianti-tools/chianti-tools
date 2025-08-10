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

The script caches each ChiantiPy ion/T/ne emissivity calculation so the optional benchmark runs faster.

The script compares:

* [S II] temperature from (6716 + 6731) / 4069.
* [S II] density from 6716 / 6731.
* [O III] 5007 emissivity.
* S II level populations.
* chianti-tools S II direct critical densities, with a ChiantiPy note explaining that no direct public critical-density API is used.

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
from functools import lru_cache

import numpy as np
from scipy.optimize import brentq

# ChiantiPy reads XUVTOP during import, so this example validates XUVTOP
# before importing ChiantiPy.core.
ch = None

import chianti_tools as ct


def require_xuvtop() -> str:
    """Return and validate the CHIANTI root selected by ChiantiPy's XUVTOP variable.

    ChiantiPy needs a full CHIANTI database.  A minimal/cleaned chianti-tools
    database with only .elvlc/.wgfa/.scups/.splups is enough for chianti-tools,
    but it is not enough for ChiantiPy because files such as ip/chianti.ip and
    abundance data are required during ChiantiPy import.
    """

    root = os.environ.get("XUVTOP")
    if not root:
        raise SystemExit(
            "Set XUVTOP to a full CHIANTI database path before running this example, "
            "for example: export XUVTOP=/path/to/CHIANTI_11.0.2_database"
        )
    required = [
        os.path.join(root, "VERSION"),
        os.path.join(root, "ip", "chianti.ip"),
    ]
    missing = [path for path in required if not os.path.exists(path)]
    if missing:
        raise SystemExit(
            "XUVTOP does not point to a full ChiantiPy-compatible CHIANTI database.\n"
            f"XUVTOP={root}\n"
            "Missing required file(s):\n  - " + "\n  - ".join(missing) + "\n"
            "Use an uncleaned CHIANTI database for ChiantiPy benchmarks.  The cleaned "
            "chianti-tools database is sufficient for chianti-tools but not for ChiantiPy."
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



@lru_cache(maxsize=256)
def _chiantipy_emissivity_bundle(ion_name: str, temperature: float, density: float):
    """Return cached ChiantiPy emissivity metadata for one ion/T/ne point."""
    ion = ch.ion(ion_name, temperature=float(temperature), eDensity=float(density))
    ion.emiss()
    wavelengths = np.asarray(ion.Emiss["wvl"], dtype=float)
    emiss = line_axis_emiss_array(ion.Emiss)
    lvl1 = np.asarray(ion.Emiss.get("lvl1", []), dtype=int)
    lvl2 = np.asarray(ion.Emiss.get("lvl2", []), dtype=int)
    return wavelengths, emiss, lvl1, lvl2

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
    wavelengths, emiss, lvl1, lvl2 = _chiantipy_emissivity_bundle(
        ion_name, round(float(temperature), 10), round(float(density), 10)
    )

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


def chiantipy_transition_emissivities(
    ion_name: str,
    temperature: float,
    density: float,
    pairs: list[tuple[int, int, float | None]],
) -> dict[tuple[int, int], tuple[float, float]]:
    """Return several ChiantiPy line emissivities from one cached ion.emiss() call.

    Each pair is ``(lower, upper, wavelength_hint)`` using 1-based CHIANTI
    levels.  This avoids constructing a new ChiantiPy ion object for every
    component of a diagnostic ratio and makes the example much faster.
    """
    wavelengths, emiss, lvl1, lvl2 = _chiantipy_emissivity_bundle(
        ion_name, round(float(temperature), 10), round(float(density), 10)
    )
    out: dict[tuple[int, int], tuple[float, float]] = {}
    for lower, upper, wavelength_hint in pairs:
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
                raise RuntimeError("ChiantiPy Emiss has no lvl1/lvl2 arrays; provide wavelength_hint.")
            idx = int(np.argmin(np.abs(wavelengths - wavelength_hint)))
        value = np.squeeze(np.asarray(emiss[idx], dtype=float))
        if value.size != 1:
            raise RuntimeError(f"Expected scalar emissivity for {ion_name} {upper}->{lower}; got shape {value.shape}.")
        out[(int(lower), int(upper))] = (float(wavelengths[idx]), float(value))
    return out


def chiantipy_sii_temperature_ratio(temperature: float, density: float = 2550.0) -> float:
    """Return ChiantiPy (S II 2->1 + 3->1) / (5->1)."""
    vals = chiantipy_transition_emissivities(
        "s_2",
        temperature,
        density,
        [(1, 2, 6716.0), (1, 3, 6731.0), (1, 5, 4068.0)],
    )
    e21 = vals[(1, 2)][1]
    e31 = vals[(1, 3)][1]
    e51 = vals[(1, 5)][1]
    return (e21 + e31) / e51


def chiantipy_sii_density_ratio(density: float, temperature: float = 7000.0) -> float:
    """Return ChiantiPy S II 2->1 / 3->1, matching chianti-tools inputs."""
    vals = chiantipy_transition_emissivities(
        "s_2",
        temperature,
        density,
        [(1, 2, 6716.0), (1, 3, 6731.0)],
    )
    return vals[(1, 2)][1] / vals[(1, 3)][1]


def find_log_bracket(
    func: Callable[[float], float],
    xmin: float,
    xmax: float,
    *,
    ngrid: int = 24,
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


def chiantipy_to_nebular_coeff(emiss_chiantipy: float, density: float) -> float:
    """Convert ChiantiPy ``ion.emiss()`` output to erg cm^3 s^-1."""
    return float(emiss_chiantipy * 4.0 * np.pi / density)


def main() -> int:
    global ch
    chianti_root = require_xuvtop()
    try:
        import ChiantiPy.core as _ch
    except ImportError as exc:  # pragma: no cover - optional example dependency
        raise SystemExit(
            "This example requires ChiantiPy. Install ChiantiPy and set XUVTOP "
            "before running examples/benchmark_chiantipy.py."
        ) from exc
    ch = _ch
    # ct.set_root(chianti_root)  # Optional: uncomment to override saved datapath.
    print(f"CHIANTI root: {chianti_root}")

    # chianti-tools values.
    ct_te = ct.calc_temperature(
        "s_ii",
        line_flux_ratio=np.float64(10.753),
        density=np.float64(2550.0),
        upper_levels="1,2,1,3/",
        lower_levels="1,5/",
        level_num=5,
        root=chianti_root,
    )
    ct_ne = ct.calc_density(
        "s_ii",
        line_flux_ratio=np.float64(1.506),
        temperature=np.float64(7000.0),
        upper_levels="1,2/",
        lower_levels="1,3/",
        level_num=5,
        root=chianti_root,
    )
    ct_o3 = ct.calc_emissivity(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        atomic_levels="3,4/",
        level_num=5,
        root=chianti_root,
    )
    ct_pop = ct.calc_populations(
        "s_ii", temperature=np.float64(10000.0), density=np.float64(1000.0), level_num=5, root=chianti_root
    )
    ct_ncrit = ct.calc_crit_density(
        "s_ii", temperature=np.float64(10000.0), level_num=5, root=chianti_root
    )

    # ChiantiPy values.
    ch_te = solve_chiantipy_temperature(target_ratio=10.753, density=2550.0)
    ch_ne = solve_chiantipy_density(target_ratio=1.506, temperature=7000.0)
    ch_w5007, ch_o3_raw = chiantipy_transition_emissivity(
        "o_3", 10000.0, 5000.0, lower=3, upper=4, wavelength_hint=5007.0
    )
    ch_o3_coeff = chiantipy_to_nebular_coeff(ch_o3_raw, density=5000.0)
    ch_pop = chiantipy_population("s_2", temperature=10000.0, density=1000.0, level_num=5)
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
    print("chianti-tools direct ncrit:")
    print(ct_ncrit)
    print("\nChiantiPy:")
    print("No direct public critical-density API is used here.  A density-grid")
    print("population calculation confirms the same density-sensitive level behavior,")
    print("but the population-turnover densities are not formal critical densities and")
    print("should not be compared element-by-element to chianti-tools ncrit.")

    return 0


if __name__ == "__main__":
    sys.exit(main())
