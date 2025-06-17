"""PyNeb/pyEQUIB-like diagnostic utilities."""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np

from .emissivity import calc_emissivity, line_ratio, wavelength_for_pair
from .solver import HC_ERG_A, calc_crit_density, calc_populations


def _solve_log_grid(func, lo: float, hi: float, target: float, n_iter: int = 80) -> float:
    xs = np.logspace(np.log10(lo), np.log10(hi), 200)
    ys = np.array([func(x) for x in xs], dtype=float) - target
    ok = np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    if len(xs) < 2:
        return np.nan
    for i in range(len(xs) - 1):
        if ys[i] == 0:
            return float(xs[i])
        if ys[i] * ys[i + 1] <= 0:
            a, b = float(xs[i]), float(xs[i + 1])
            fa = float(ys[i])
            for _ in range(n_iter):
                m = (a * b) ** 0.5
                fm = float(func(m) - target)
                if fa * fm <= 0:
                    b = m
                else:
                    a = m
                    fa = fm
            return float((a * b) ** 0.5)
    return float(xs[int(np.nanargmin(np.abs(ys)))])


def calc_temperature(
    line_flux_ratio: float,
    density: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    temp_min: float = 100.0,
    temp_max: float = 1.0e7,
    nlevels: int | None = None,
    level_num: int | None = None,
) -> float:
    """Solve electron temperature from a line-ratio diagnostic.

    Use ``level_num=5`` to reproduce traditional five-level pyEQUIB/PyNeb-like
    nebular diagnostics when the input atomic data contain many more levels.
    """

    if nlevels is None:
        nlevels = level_num

    def f(T):
        return line_ratio(T, density, upper_levels, lower_levels, elj_data, omij_data, aij_data, nlevels=nlevels)

    return _solve_log_grid(f, temp_min, temp_max, float(line_flux_ratio))


def calc_density(
    line_flux_ratio: float,
    temperature: float,
    upper_levels: str | Sequence[int],
    lower_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    dens_min: float = 1.0,
    dens_max: float = 1.0e8,
    nlevels: int | None = None,
    level_num: int | None = None,
) -> float:
    """Solve electron density from a line-ratio diagnostic.

    Use ``level_num=5`` to reproduce traditional five-level pyEQUIB/PyNeb-like
    nebular diagnostics when the input atomic data contain many more levels.
    """

    if nlevels is None:
        nlevels = level_num

    def f(ne):
        return line_ratio(temperature, ne, upper_levels, lower_levels, elj_data, omij_data, aij_data, nlevels=nlevels)

    return _solve_log_grid(f, dens_min, dens_max, float(line_flux_ratio))


def hbeta_emissivity_from_sh95(
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    hbeta_column: int | None = None,
) -> float:
    """Return H-beta emissivity from SH95-like H I recombination data.

    ``rc.read_h_i_aeff()`` returns compact data by default:
    ``temperature``, ``density``, and ``aeff`` without the first two columns.
    In the SH95 H I table, the H-beta coefficient corresponds to compact
    column 293, equivalent to full AtomNeb-style column 295 when the first two
    temperature/density columns are included.
    """

    if h_i_aeff_data is None:
        return np.nan
    if isinstance(h_i_aeff_data, dict):
        arr = np.asarray(h_i_aeff_data.get("aeff", []), dtype=float)
        temps = np.asarray(h_i_aeff_data.get("temperature", []), dtype=float)
        dens = np.asarray(h_i_aeff_data.get("density", []), dtype=float)
        atomneb_compatible = bool(h_i_aeff_data.get("atomneb_compatible", False))
    else:
        arr = np.asarray(h_i_aeff_data, dtype=float)
        temps = arr[:, 0] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        dens = arr[:, 1] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        atomneb_compatible = arr.ndim == 2 and arr.shape[1] >= 302

    if arr.ndim != 2 or arr.size == 0:
        return np.nan

    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 302:
            temps = arr[:, 0]
            dens = arr[:, 1]
            atomneb_compatible = True
        else:
            return np.nan

    if hbeta_column is None:
        hbeta_column = 295 if atomneb_compatible or arr.shape[1] >= 302 else 293

    if hbeta_column < 0 or hbeta_column >= arr.shape[1]:
        return np.nan

    vals = arr[:, hbeta_column]
    T0 = max(float(temperature), 1.0e-300)
    ne0 = max(float(density), 1.0e-300)

    # Use the nearest density grid, then interpolate in log(T).
    positive_dens = np.maximum(dens, 1.0e-300)
    unique_dens = np.unique(positive_dens[np.isfinite(positive_dens)])
    if unique_dens.size == 0:
        return np.nan
    nearest_density = unique_dens[np.argmin(np.abs(np.log10(unique_dens) - np.log10(ne0)))]
    mask = (
        np.isfinite(temps)
        & np.isfinite(positive_dens)
        & np.isfinite(vals)
        & (temps > 0)
        & (positive_dens == nearest_density)
        & (vals > 0)
    )
    if mask.sum() >= 2:
        order = np.argsort(temps[mask])
        tt = temps[mask][order]
        vv = vals[mask][order]
        return float(np.interp(np.log10(T0), np.log10(tt), vv))
    if mask.any():
        return float(vals[mask][0])
    return np.nan

def calc_abundance(
    temperature: float,
    density: float,
    line_flux: float,
    atomic_levels: str | Sequence[int],
    elj_data: dict[str, Any],
    omij_data: dict[str, Any],
    aij_data: dict[str, Any],
    h_i_aeff_data: Any = None,
    hbeta_flux: float = 100.0,
    nlevels: int | None = None,
    level_num: int | None = None,
) -> float:
    """Estimate ionic abundance relative to H+ from a CEL/H-beta ratio."""

    if nlevels is None:
        nlevels = level_num
    j_line = calc_emissivity(temperature, density, atomic_levels, elj_data, omij_data, aij_data, nlevels=nlevels)
    j_hb = hbeta_emissivity_from_sh95(h_i_aeff_data, temperature, density, hbeta_column=hbeta_column)
    if not np.isfinite(j_hb) or j_hb <= 0:
        raise ValueError("A valid H-beta emissivity coefficient is required for abundance calculation.")
    ratio = float(line_flux) / float(hbeta_flux)
    return float(ratio * j_hb / j_line) if j_line > 0 else np.nan


def print_ionic(
    ion_or_temperature,
    temperature: float | None = None,
    density: float | None = None,
    elj_data: dict[str, Any] | None = None,
    omij_data: dict[str, Any] | None = None,
    aij_data: dict[str, Any] | None = None,
    h_i_aeff_data: Any = None,
    nlevels: int | None = None,
    level_num: int | None = None,
    root: str | None = None,
    rc_root: str | None = None,
) -> None:
    """Print a pyEQUIB-like ionic summary.

    Two call styles are supported.

    Explicit data style::

        print_ionic(10000.0, 1000.0, elj, omij, aij, h_i_aeff_data=hi)

    Ion-name style using configured roots::

        chianti_tools.set_root("../chianti11")
        chianti_tools.rc.set_rc_root("../rc_data")
        print_ionic("o_iii", 10000.0, 1000.0)

    In ion-name style, H I recombination data are read with
    ``rc.read_h_i_aeff(case="b")`` by default.
    """

    if nlevels is None:
        nlevels = level_num

    # Backward-compatible positional call:
    # print_ionic(temperature, density, elj, omij, aij, ...)
    if not isinstance(ion_or_temperature, str):
        temp_val = float(ion_or_temperature)
        dens_val = float(temperature)
        # The old positional arguments arrive shifted:
        # density -> elj_data, elj_data -> omij_data, omij_data -> aij_data.
        if isinstance(density, dict) and isinstance(elj_data, dict) and isinstance(omij_data, dict):
            real_elj = density
            real_omij = elj_data
            real_aij = omij_data
        else:
            real_elj = elj_data
            real_omij = omij_data
            real_aij = aij_data
    else:
        ion_name = ion_or_temperature
        if temperature is None or density is None:
            raise ValueError("For ion-name style, use print_ionic('o_iii', temperature, density).")
        temp_val = float(temperature)
        dens_val = float(density)
        from . import io
        from . import rc

        try:
            real_elj = elj_data if elj_data is not None else io.read_elj(ion_name, root=root, level_num=nlevels)
            real_aij = aij_data if aij_data is not None else io.read_aij(ion_name, root=root, level_num=nlevels)
            real_omij = omij_data if omij_data is not None else io.read_omij(ion_name, root=root, level_num=nlevels)
        except ValueError as exc:
            raise ValueError(
                "CHIANTI root is not set. Pass root=... or call chianti_tools.set_root(...)."
            ) from exc

        if h_i_aeff_data is None:
            try:
                h_i_aeff_data = rc.read_h_i_aeff(rc_root=rc_root, case="b")
            except ValueError as exc:
                raise ValueError(
                    "rc_data root is not set. Pass rc_root=... or call chianti_tools.rc.set_rc_root(...)."
                ) from exc

    if real_elj is None or real_omij is None or real_aij is None:
        raise ValueError("elj_data, omij_data, and aij_data are required.")

    effective_nlevels = level_num or nlevels
    pop = calc_populations(temp_val, dens_val, real_elj, real_omij, real_aij, nlevels=effective_nlevels)
    ncrit = calc_crit_density(temp_val, real_elj, real_omij, real_aij, nlevels=len(pop))
    A = np.asarray(real_aij["aij"], dtype=float)

    print(f"Temperature = {float(temp_val):9.1f} K")
    print(f"Density = {float(dens_val):9.1f} cm-3")
    print()
    print("Level    Populations   Critical Densities")
    for i, (p, nc) in enumerate(zip(pop, ncrit), start=1):
        print(f"Level {i}:   {p:9.3E}   {nc:9.3E}")
    print()

    for upper in range(2, len(pop) + 1):
        avals, waves, labels, emis = [], [], [], []
        for lower in range(1, upper):
            aval = float(A[lower - 1, upper - 1])
            avals.append(aval)
            wave = wavelength_for_pair(real_aij, lower, upper)
            waves.append(wave)
            labels.append(f"({upper}-->{lower})")
            emis.append(pop[upper - 1] * aval * HC_ERG_A / wave / max(float(dens_val), 1.0e-300) if aval > 0 and np.isfinite(wave) and wave > 0 else 0.0)
        print(" ".join(f"{x:10.3E}" for x in avals))
        print(" ".join(_format_wavelength(w) for w in waves))
        print(" ".join(f"{lab:>10s}" for lab in labels))
        print(" ".join(f"{x:10.3E}" for x in emis))
        print()

    if h_i_aeff_data is not None:
        hb = hbeta_emissivity_from_sh95(h_i_aeff_data, temp_val, dens_val)
        print(f"H-beta emissivity: {hb:.3E} N(H+) Ne  [erg/s]")

def _format_wavelength(wave: float) -> str:
    if not np.isfinite(wave) or wave <= 0:
        return f"{'':>10s}"
    if wave >= 1.0e4:
        return f"{wave/1.0e4:9.2f}um"
    return f"{wave:9.2f}A"
