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
) -> float:
    """Solve electron temperature from a line-ratio diagnostic."""

    def f(T):
        return line_ratio(T, density, upper_levels, lower_levels, elj_data, omij_data, aij_data)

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
) -> float:
    """Solve electron density from a line-ratio diagnostic."""

    def f(ne):
        return line_ratio(temperature, ne, upper_levels, lower_levels, elj_data, omij_data, aij_data)

    return _solve_log_grid(f, dens_min, dens_max, float(line_flux_ratio))


def hbeta_emissivity_from_sh95(h_i_aeff_data: Any, temperature: float, density: float) -> float:
    """Return a simple H-beta proxy from SH95-like ASCII data.

    This starter implementation accepts dictionaries returned by
    :func:`chianti_tools.rc.read_h_i_aeff`.  It uses the first positive
    coefficient column as a placeholder unless a more specific selector is added.
    Validate the selected H-beta coefficient before production abundance work.
    """

    if h_i_aeff_data is None:
        return np.nan
    if isinstance(h_i_aeff_data, dict) and "aeff" in h_i_aeff_data:
        arr = np.asarray(h_i_aeff_data["aeff"], dtype=float)
    else:
        arr = np.asarray(h_i_aeff_data, dtype=float)
    if arr.size == 0:
        return np.nan
    if arr.ndim == 2 and arr.shape[1] >= 3:
        T = arr[:, 0]
        vals2d = arr[:, 2:]
        idx = np.where(np.isfinite(vals2d) & (vals2d > 0))
        if len(idx[0]) == 0:
            return np.nan
        col = int(idx[1][0])
        vals = vals2d[:, col]
        mask = np.isfinite(T) & np.isfinite(vals) & (vals > 0) & (T > 0)
        if mask.sum() >= 2:
            return float(np.interp(np.log10(float(temperature)), np.log10(T[mask]), vals[mask]))
        return float(vals[mask][0]) if mask.any() else np.nan
    return float(np.ravel(arr)[0])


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
) -> float:
    """Estimate ionic abundance relative to H+ from a CEL/H-beta ratio."""

    j_line = calc_emissivity(temperature, density, atomic_levels, elj_data, omij_data, aij_data)
    j_hb = hbeta_emissivity_from_sh95(h_i_aeff_data, temperature, density)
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
            real_elj = elj_data if elj_data is not None else io.read_elj(ion_name, root=root)
            real_aij = aij_data if aij_data is not None else io.read_aij(ion_name, root=root)
            real_omij = omij_data if omij_data is not None else io.read_omij(ion_name, root=root)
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

    pop = calc_populations(temp_val, dens_val, real_elj, real_omij, real_aij, nlevels=nlevels)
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
            emis.append(pop[upper - 1] * aval * HC_ERG_A / wave if aval > 0 and np.isfinite(wave) and wave > 0 else 0.0)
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
