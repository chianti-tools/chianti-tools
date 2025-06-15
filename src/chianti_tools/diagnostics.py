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


def hbeta_emissivity_from_sh95(h_i_aeff_data: Any, temperature: float, density: float, column: int = 0) -> float:
    """Return an H-beta emissivity coefficient from SH95-like data.

    ``rc.read_h_i_aeff()`` returns ``temperature``, ``density`` and ``aeff``
    separately by default.  This function interpolates the first coefficient
    column (``column=0``) at the requested temperature and nearest available
    density.  Use ``atomneb_compatible=True`` in the RC reader if you need the
    legacy table where temperature and density are included in ``aeff``.
    """

    if h_i_aeff_data is None:
        return np.nan

    if isinstance(h_i_aeff_data, dict) and "aeff" in h_i_aeff_data:
        aeff = np.asarray(h_i_aeff_data["aeff"], dtype=float)
        T = np.asarray(h_i_aeff_data.get("temperature", []), dtype=float)
        ne = np.asarray(h_i_aeff_data.get("density", []), dtype=float)
        # Backward compatibility: atomneb-compatible aeff includes T, ne in columns 0, 1.
        if (T.size == 0 or ne.size == 0) and aeff.ndim == 2 and aeff.shape[1] >= 3:
            T = aeff[:, 0]
            ne = aeff[:, 1]
            aeff = aeff[:, 2:]
    else:
        aeff = np.asarray(h_i_aeff_data, dtype=float)
        if aeff.ndim == 2 and aeff.shape[1] >= 3:
            T = aeff[:, 0]
            ne = aeff[:, 1]
            aeff = aeff[:, 2:]
        else:
            return float(np.ravel(aeff)[0]) if aeff.size else np.nan

    if aeff.size == 0 or T.size == 0:
        return np.nan
    if aeff.ndim == 1:
        vals = aeff
    else:
        col = int(column)
        if col < 0 or col >= aeff.shape[1]:
            col = 0
        vals = aeff[:, col]

    T = np.asarray(T, dtype=float).reshape(-1)
    vals = np.asarray(vals, dtype=float).reshape(-1)
    if ne.size:
        ne = np.asarray(ne, dtype=float).reshape(-1)
        good_ne = np.isfinite(ne) & (ne > 0)
        if good_ne.any():
            target_log_ne = np.log10(max(float(density), 1.0e-300))
            nearest = ne[good_ne][np.argmin(np.abs(np.log10(ne[good_ne]) - target_log_ne))]
            dens_mask = np.isclose(ne, nearest, rtol=0.0, atol=max(abs(nearest) * 1e-12, 1e-30))
        else:
            dens_mask = np.ones_like(T, dtype=bool)
    else:
        dens_mask = np.ones_like(T, dtype=bool)

    mask = dens_mask & np.isfinite(T) & (T > 0) & np.isfinite(vals) & (vals > 0)
    if mask.sum() >= 2:
        return float(np.interp(np.log10(float(temperature)), np.log10(T[mask]), vals[mask]))
    if mask.any():
        return float(vals[mask][0])
    # last fallback: first finite positive coefficient
    good = np.isfinite(vals) & (vals > 0)
    return float(vals[good][0]) if good.any() else np.nan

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
