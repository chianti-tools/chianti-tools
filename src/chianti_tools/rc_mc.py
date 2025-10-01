"""Reusable recombination-line ionic-abundance Monte Carlo helpers and example CLI.

This module backs ``examples/orl_abundance_monte_carlo.py`` and the PB 6 ORL benchmark.

Demonstrate recombination-line ionic-abundance Monte Carlo propagation.

This example is the recombination-line counterpart of
``cel_abundance_monte_carlo.py``.  It samples synthetic uncertainties in
line intensity, H-beta intensity, electron temperature, and electron density,
then propagates them through cached recombination-line emissivity grids.  The
Monte Carlo loop uses vectorized NumPy interpolation when a supported cached
source is available, falling back to the public scalar ``rc.calc_abund_rl(...)``
path only for unsupported/custom sources.

The example uses ionic-abundance labels such as ``He+``, ``O++``, and
``N2+``.  For heavy-element ORLs, the label names the recombining ion
abundance: O II lines measure O++/H+, N II lines measure N2+/H+, C II lines
measure C++/H+, C III lines measure C3+/H+, and N III lines measure N3+/H+.

O++ defaults to the Storey, Sochi & Bastin (2017) O II source (SSB17), and
N2+ defaults to Fang, Storey & Liu (2013) N II source (FSL13).  Alternative
sources can be selected with the ``source`` entry in the line list or via the
command-line ``--o-ii-source`` and ``--n-ii-source`` options.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from typing import Iterable

import numpy as np

import chianti_tools as ct
from chianti_tools import rc

# Local physical constants used by the vectorized ORL emissivity path.
# Keep these local instead of relying on private/public names in chianti_tools.rc.
H_PLANCK = 6.62606957e-27  # erg s
C_LIGHT = 2.99792458e10    # cm s^-1


@dataclass(frozen=True)
class RLLine:
    ion: str
    wavelength: float
    line_flux: float
    line_err: float
    source: str | None = None
    label: str | None = None



@dataclass
class RLLineCache:
    """Preloaded atomic data for one ORL line/source.

    The first version of this example intentionally used the public generic
    dispatcher for every MC draw.  That is simple but slow because data readers
    may be called repeatedly.  This cache keeps the example pedagogical while
    making the MC loop use preloaded rc_data objects.
    """

    source: str | None
    kwargs: dict


def _normalize_ion_label(ion: str) -> str:
    return str(ion).strip().lower().replace(" ", "").replace("_", "")


def _line_source(line: RLLine, o_ii_source: str, n_ii_source: str) -> str | None:
    source = line.source
    key = _normalize_ion_label(line.ion)
    if source is None and key in {"o++", "o2+"}:
        source = o_ii_source
    if source is None and key in {"n2+", "n++"}:
        source = n_ii_source
    return source


def _prepare_rl_line_cache(line: RLLine, *, h_i_aeff_data, o_ii_source: str, n_ii_source: str) -> RLLineCache:
    """Load source-specific ORL atomic data once for a line.

    This avoids re-reading H I and metal/He recombination tables inside every
    Monte Carlo sample.  It keeps the numerical path identical to the public
    rc.calc_abund_* functions, but passes preloaded data objects through.
    """

    source = _line_source(line, o_ii_source, n_ii_source)
    key = _normalize_ion_label(line.ion)
    kwargs = {"h_i_aeff_data": h_i_aeff_data}

    if key in {"he+", "he1", "hei"}:
        kwargs["he_i_aeff_data"] = rc.read_he_i_aeff(source=source or "PFSD13")
    elif key in {"he++", "he2+", "heii"}:
        # SH95 is the default for He II 4686.  PPB91 uses a separate line table.
        chosen = str(source or "SH95").strip().lower()
        if chosen in {"ppb91", "ppb", "pequignot1991"}:
            kwargs["he_ii_line_data"] = rc.read_he_ii_line_data()
        else:
            # Use the native chianti-tools SH95 Case-B reader object.
            # Do not use the AtomNeb-compatible compact array here: the direct
            # abundance path for He II 4686 is Case B, and the cached path must
            # carry the same native metadata so _sh95_emissivity reconstructs
            # the correct temperature/density grid.
            kwargs["he_ii_aeff_data"] = rc.read_he_ii_aeff(case="b")
    elif key in {"c++", "c2+", "cii"}:
        kwargs["c_ii_rc_data"] = rc.read_c_ii_rc_data()
    elif key in {"c3+", "c+++", "ciii"}:
        kwargs["c_iii_rc_data"] = rc.read_c_iii_rc_data(source=source or "PPB91")
    elif key in {"n2+", "n++", "nii"}:
        src = str(source or "FSL13").strip().lower()
        if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
            n_data, n_br = rc.read_n_ii_rc_data()
            kwargs["n_ii_rc_data"] = n_data
            kwargs["n_ii_rc_br"] = n_br
        else:
            kwargs["n_ii_rc_data"] = rc.read_n_ii_fsl13_data()
    elif key in {"n3+", "n+++", "niii"}:
        kwargs["n_iii_rc_data"] = rc.read_n_iii_rc_data(source=source or "PPB91")
    elif key in {"o++", "o2+", "oii"}:
        src = str(source or "SSB17").strip().lower()
        if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
            o_data, o_br = rc.read_o_ii_rc_data()
            kwargs["o_ii_rc_data"] = o_data
            kwargs["o_ii_rc_br"] = o_br
        else:
            kwargs["o_ii_rc_data"] = rc.read_o_ii_ssb17_data(o_ii_source=source or "SSB17")
    return RLLineCache(source=source, kwargs=kwargs)


def _calc_rl_abundance_scalar(line: RLLine, *, temperature: float, density: float, hbeta_flux: float, source: str | None, cache_kwargs: dict | None = None) -> float:
    """Evaluate one nominal ORL abundance, optionally using preloaded cache data."""

    kwargs = dict(cache_kwargs or {})
    return float(rc.calc_abund_rl(
        line.ion,
        float(temperature),
        float(density),
        line.wavelength,
        line_flux=float(line.line_flux),
        hbeta_flux=float(hbeta_flux),
        source=source,
        **kwargs,
    ))


def _check_cached_abundance_matches_direct(
    line: RLLine,
    *,
    temperature: float,
    density: float,
    hbeta_flux: float,
    cache: RLLineCache,
    rtol: float = 1.0e-10,
    atol: float = 1.0e-30,
) -> tuple[float, float, float]:
    """Return direct/cached nominal abundances and raise on disagreement."""

    direct = _calc_rl_abundance_scalar(
        line,
        temperature=temperature,
        density=density,
        hbeta_flux=hbeta_flux,
        source=cache.source,
        cache_kwargs=None,
    )
    cached = _calc_rl_abundance_scalar(
        line,
        temperature=temperature,
        density=density,
        hbeta_flux=hbeta_flux,
        source=cache.source,
        cache_kwargs=cache.kwargs,
    )
    diff = abs(cached - direct)
    scale = max(abs(direct), atol)
    if diff > atol + rtol * scale:
        label = line.label or f"{line.wavelength:.2f}"
        raise RuntimeError(
            f"Cached ORL abundance path disagrees with direct path for {line.ion} {label}: "
            f"direct={direct:.16e}, cached={cached:.16e}, rel={diff / scale:.3e}."
        )
    return direct, cached, diff


def _sample_symmetric(value: float, err: float, nsample: int, rng: np.random.Generator, distribution: str) -> np.ndarray:
    value = float(value)
    err = abs(float(err))
    if err == 0.0:
        return np.full(nsample, value, dtype=float)
    if distribution == "uniform":
        samples = rng.uniform(value - err, value + err, size=nsample)
    else:
        samples = rng.normal(value, err, size=nsample)
    return np.clip(samples, 0.0, None)


def _summarize(samples: np.ndarray, ci: float) -> tuple[float, float, float]:
    samples = np.asarray(samples, dtype=float)
    samples = samples[np.isfinite(samples)]
    if samples.size == 0:
        return float("nan"), float("nan"), float("nan")
    alpha = (100.0 - float(ci)) / 2.0
    lo, med, hi = np.percentile(samples, [alpha, 50.0, 100.0 - alpha])
    return float(med), float(med - lo), float(hi - med)



def _interp2d_regular_vectorized(tab, x_samples, y_samples, x_grid, y_grid):
    """Vectorized bilinear interpolation matching rc._interp2d_pyequib.

    ``tab`` is indexed as ``tab[ix, iy]`` on regular coordinates ``x_grid`` and
    ``y_grid``.  Inputs outside the grid are clipped, as in the scalar rc helper.
    """

    tab = np.asarray(tab, dtype=float)
    x_grid = np.asarray(x_grid, dtype=float)
    y_grid = np.asarray(y_grid, dtype=float)
    x = np.asarray(x_samples, dtype=float)
    y = np.asarray(y_samples, dtype=float)
    if tab.ndim != 2 or x_grid.size < 2 or y_grid.size < 2:
        raise ValueError("vectorized interpolation requires a 2-D table and two grid points per axis")
    if tab.shape != (x_grid.size, y_grid.size):
        if tab.T.shape == (x_grid.size, y_grid.size):
            tab = tab.T
        else:
            nx = min(tab.shape[0], x_grid.size)
            ny = min(tab.shape[1], y_grid.size)
            tab = tab[:nx, :ny]
            x_grid = x_grid[:nx]
            y_grid = y_grid[:ny]
    x = np.clip(x, np.nanmin(x_grid), np.nanmax(x_grid))
    y = np.clip(y, np.nanmin(y_grid), np.nanmax(y_grid))
    ix = np.searchsorted(x_grid, x, side="right") - 1
    iy = np.searchsorted(y_grid, y, side="right") - 1
    ix = np.clip(ix, 0, x_grid.size - 2).astype(int)
    iy = np.clip(iy, 0, y_grid.size - 2).astype(int)
    dx = x_grid[ix + 1] - x_grid[ix]
    dy = y_grid[iy + 1] - y_grid[iy]
    fx = 1.0 - np.divide(x - x_grid[ix], dx, out=np.zeros_like(x, dtype=float), where=dx != 0)
    fy = 1.0 - np.divide(y - y_grid[iy], dy, out=np.zeros_like(y, dtype=float), where=dy != 0)
    return (
        tab[ix, iy] * fx * fy
        + tab[ix + 1, iy] * (1.0 - fx) * fy
        + tab[ix, iy + 1] * fx * (1.0 - fy)
        + tab[ix + 1, iy + 1] * (1.0 - fx) * (1.0 - fy)
    )


def _hbeta_emissivity_vectorized(h_i_aeff_data, te_samples, ne_samples):
    """Vectorized H beta emissivity for the SH95-style H I grid."""

    if h_i_aeff_data is None:
        raise ValueError("H I effective-recombination data are required")
    if isinstance(h_i_aeff_data, dict):
        arr = np.asarray(h_i_aeff_data.get("aeff", []), dtype=float)
        temps = np.asarray(h_i_aeff_data.get("temperature", []), dtype=float)
        dens = np.asarray(h_i_aeff_data.get("density", []), dtype=float)
        atomneb_compatible = bool(h_i_aeff_data.get("atomneb_compatible", False))
    else:
        arr = np.asarray(h_i_aeff_data, dtype=float)
        dens = arr[:, 0] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        temps = arr[:, 1] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        atomneb_compatible = arr.ndim == 2 and arr.shape[1] >= 302
    if arr.ndim != 2 or arr.size == 0:
        raise ValueError("invalid H I effective-recombination grid")
    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 302:
            dens = arr[:, 0]
            temps = arr[:, 1]
            atomneb_compatible = True
        else:
            raise ValueError("could not infer H I temperature/density coordinates")
    hbeta_column = 297 if atomneb_compatible or arr.shape[1] >= 302 else 295
    if hbeta_column >= arr.shape[1]:
        raise ValueError("H beta column is outside the H I grid")
    vals = arr[:, hbeta_column]
    if not np.any(np.isfinite(vals) & (vals > 0)):
        for fallback_col in (295, 293, 297):
            if 0 <= fallback_col < arr.shape[1]:
                fallback_vals = arr[:, fallback_col]
                if np.any(np.isfinite(fallback_vals) & (fallback_vals > 0)):
                    vals = fallback_vals
                    break
    te = np.maximum(np.asarray(te_samples, dtype=float), 1.0e-300)
    ne = np.maximum(np.asarray(ne_samples, dtype=float), 1.0e-300)
    dens_arr = np.asarray(dens, dtype=float)
    finite_dens = dens_arr[np.isfinite(dens_arr)]
    if finite_dens.size == 0:
        raise ValueError("H I density grid is empty")
    use_log_density_grid = np.nanmax(finite_dens) <= 20.0 and np.nanmin(finite_dens) >= -5.0
    density_target = np.log10(ne)
    density_coord = dens_arr if use_log_density_grid else np.log10(np.maximum(dens_arr, 1.0e-300))
    unique_coord = np.unique(density_coord[np.isfinite(density_coord)])
    out = np.full(te.shape, np.nan, dtype=float)
    # Match the scalar helper: choose the nearest density slice, then interpolate in log10(T).
    nearest_idx = np.argmin(np.abs(density_target[:, None] - unique_coord[None, :]), axis=1)
    for j, coord in enumerate(unique_coord):
        smask = nearest_idx == j
        if not np.any(smask):
            continue
        mask = (
            np.isfinite(temps)
            & np.isfinite(density_coord)
            & np.isfinite(vals)
            & (temps > 0)
            & (density_coord == coord)
            & (vals > 0)
        )
        if mask.sum() >= 2:
            order = np.argsort(temps[mask])
            out[smask] = np.interp(np.log10(te[smask]), np.log10(temps[mask][order]), vals[mask][order])
        elif mask.any():
            out[smask] = vals[mask][0]
    return out


def _emiss_from_alpha_vectorized(alpha, wavelength):
    return np.asarray(alpha, dtype=float) * H_PLANCK * C_LIGHT * 1.0e8 / float(wavelength)


def _select_row_by_wavelength(data, wavelength: float, tolerance: float = 0.01):
    idx = rc._select_index_by_wavelength(data, wavelength, tolerance=tolerance)
    if isinstance(data, dict) and "rows" in data:
        return idx, data["rows"][idx]
    return idx, None


def _line_emissivity_vectorized(line: RLLine, cache: RLLineCache, te_samples, ne_samples):
    """Return vectorized ORL line emissivities for supported cached sources.

    This function intentionally mirrors the scalar formulas in ``chianti_tools.rc``
    but evaluates all Monte Carlo samples in one NumPy call.  Unsupported sources
    raise ``NotImplementedError`` so the caller can use the scalar cached path.
    """

    key = _normalize_ion_label(line.ion)
    source = str(cache.source or "").strip().lower()
    te = np.asarray(te_samples, dtype=float)
    ne = np.asarray(ne_samples, dtype=float)

    if key in {"he+", "he1", "hei"}:
        data = cache.kwargs.get("he_i_aeff_data")
        selected_source = cache.source or "PFSD13"
        src = rc._normalize_he_i_source(selected_source)
        if src == "ppb91":
            raise NotImplementedError("vectorized PPB91 He I is not implemented in this example")
        resolved_linenum = rc._resolve_he_i_linenum(line.wavelength, wavelength=line.wavelength)
        arr = rc._as_array_data(data)
        if arr.ndim != 2:
            raise NotImplementedError("unsupported He I data layout")
        if arr.shape[1] < arr.shape[0] and arr.shape[0] == 46:
            arr = arr.T
        line_col = int(resolved_linenum) - 1
        if arr.shape[1] <= line_col + 2:
            raise NotImplementedError("compact He I grid is not implemented in vectorized example path")
        T_values = np.asarray(arr[:, 0], dtype=float)
        ne_values = np.asarray(arr[:, 1], dtype=float)
        logne_values = ne_values if np.nanmax(ne_values) <= 20 else np.log10(np.maximum(ne_values, 1e-300))
        temp_grid = np.unique(T_values[np.isfinite(T_values)])
        dens_grid = np.unique(logne_values[np.isfinite(logne_values)])
        if len(temp_grid) < 2 or len(dens_grid) < 2:
            raise NotImplementedError("one-dimensional He I grids are not implemented in vectorized example path")
        ems = np.full((len(temp_grid), len(dens_grid)), np.nan, dtype=float)
        for row, T, lgne in zip(arr, T_values, logne_values):
            ti = np.where(temp_grid == T)[0]
            ni = np.where(dens_grid == lgne)[0]
            if ti.size and ni.size and line_col + 2 < len(row):
                ems[int(ti[0]), int(ni[0])] = row[line_col + 2]
        if np.any(~np.isfinite(ems)):
            finite = ems[np.isfinite(ems)]
            fill = float(finite[0]) if finite.size else np.nan
            ems = np.where(np.isfinite(ems), ems, fill)
        teh = np.clip(te, np.nanmin(temp_grid), np.nanmax(temp_grid))
        neh = np.clip(ne, 10.0 ** np.nanmin(dens_grid), 10.0 ** np.nanmax(dens_grid))
        log_emiss = _interp2d_regular_vectorized(ems, teh, np.log10(neh), temp_grid, dens_grid)
        return 10.0 ** log_emiss

    if key in {"he++", "he2+", "heii"}:
        if source in {"ppb91", "ppb", "pequignot1991"}:
            raise NotImplementedError("vectorized PPB91 He II is not implemented in this example")
        data = cache.kwargs.get("he_ii_aeff_data")
        arr = rc._as_array_data(data)
        if isinstance(data, dict):
            vals = np.asarray(data.get("aeff", []), dtype=float)
            temps = np.asarray(data.get("temperature", []), dtype=float)
            dens = np.asarray(data.get("density", []), dtype=float)
            atomneb_compatible = bool(data.get("atomneb_compatible", False))
            if vals.ndim == 2 and temps.size == vals.shape[0] and dens.size == vals.shape[0]:
                arr = np.column_stack([dens, temps, vals]) if not atomneb_compatible else vals
        if arr.ndim != 2:
            raise NotImplementedError("unsupported He II SH95 layout")
        if arr.shape[1] < arr.shape[0] and arr.shape[0] in (302,):
            arr = arr.T
        line1 = rc.find_aeff_sh95_column(4, 3, 25) - 1
        temp_grid = np.array([500., 1000., 3000., 5000., 7500., 10000., 12500., 15000., 20000., 30000., 50000., 100000.])
        dens_grid = np.arange(13, dtype=float) + 2.0
        ems = np.zeros((len(temp_grid), 13), dtype=float)
        for row in arr[:min(156, arr.shape[0])]:
            if row.size <= line1:
                continue
            loc = np.where(temp_grid == row[1])[0]
            if loc.size == 0:
                continue
            npos = int(round(np.log10(max(row[0], 1.0e-300)) - 2.0))
            if 0 <= npos < 13:
                ems[int(loc[0]), npos] = row[line1]
        teh = np.clip(te, temp_grid[0] * 1.1 if temp_grid[0] == 500 else temp_grid[0], temp_grid[-1])
        neh = np.clip(ne, 1.1e2, 1.0e14)
        return _interp2d_regular_vectorized(ems, teh, np.log10(neh), temp_grid, dens_grid)

    if key in {"n2+", "n++", "nii"} and source in {"fsl13", "fsl", "fang", "fangstoreyliu"}:
        data = cache.kwargs.get("n_ii_rc_data")
        _idx, row = _select_row_by_wavelength(data, line.wavelength, tolerance=0.01)
        tab = np.asarray(row["Aeff"], dtype=float)
        coeff = _interp2d_regular_vectorized(
            tab,
            np.log10(np.clip(te, 125.0, 20000.0)),
            np.log10(np.clip(ne, 100.0, 100000.0)),
            np.log10(data["temperature_grid"]),
            data["density_grid_log10"],
        )
        return _emiss_from_alpha_vectorized(coeff * 1.0e-15, float(row["Wavelength"]))

    if key in {"o++", "o2+", "oii"} and source not in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        data = cache.kwargs.get("o_ii_rc_data")
        _idx, row = _select_row_by_wavelength(data, line.wavelength, tolerance=0.01)
        coeff = _interp2d_regular_vectorized(
            np.asarray(row["Aeff"], dtype=float),
            np.log10(np.clip(te, 100.0, 25000.0)),
            np.log10(np.clip(ne, 100.0, 100000.0)),
            data["temperature_grid_log10"],
            data["density_grid_log10"],
        )
        return coeff

    # Analytic collection/PPB91-style sources.  These are cheap but vectorize well.
    if key in {"c++", "c2+", "cii"}:
        if source not in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
            raise NotImplementedError(f"vectorized C II is only implemented for collection, got {cache.source!r}")
        data = cache.kwargs.get("c_ii_rc_data")
        idx = rc._select_index_by_wavelength(data, line.wavelength, tolerance=0.05)
        temp4 = te / 10000.0
        a = float(rc._value(data, "a", idx)); b = float(rc._value(data, "b", idx))
        c = float(rc._value(data, "c", idx)); d = float(rc._value(data, "d", idx)); f = float(rc._value(data, "f", idx))
        br = float(rc._value(data, "br", idx, rc._value(data, "BR", idx, 1.0)))
        aeff = 1.0e-14 * (a * (temp4 ** f)) * br
        aeff *= (1.0 + b * (1.0 - temp4) + c * (1.0 - temp4) ** 2 + d * (1.0 - temp4) ** 3)
        return _emiss_from_alpha_vectorized(aeff, float(rc._get_wavelengths(data)[idx]))

    if key in {"c3+", "c+++", "ciii"}:
        if source not in {"ppb91", "ppb", "pequignot1991"}:
            raise NotImplementedError(f"vectorized C III is only implemented for PPB91, got {cache.source!r}")
        data = cache.kwargs.get("c_iii_rc_data")
        idx = rc._case_b_index(data, line.wavelength, tolerance=0.05)
        temp4 = 1.0e-4 * te / (3.0 ** 2)
        a = float(rc._value(data, "a", idx)); b = float(rc._value(data, "b", idx))
        c = float(rc._value(data, "c", idx)); d = float(rc._value(data, "d", idx))
        br = float(rc._value(data, "br", idx, rc._value(data, "BR", idx, 1.0)))
        alpha = 1e-13 * 3.0 * a * (temp4 ** b) / (1.0 + c * (temp4 ** d)) * br
        return _emiss_from_alpha_vectorized(alpha, float(rc._get_wavelengths(data)[idx]))

    if key in {"n3+", "n+++", "niii"}:
        if source not in {"ppb91", "ppb", "pequignot1991"}:
            raise NotImplementedError(f"vectorized N III is only implemented for PPB91, got {cache.source!r}")
        data = cache.kwargs.get("n_iii_rc_data")
        idx = rc._case_b_index(data, line.wavelength, tolerance=0.05)
        # N III PPB91 follows the same z=3 convention used by
        # rc.calc_emiss_n_iii_rl / rc._ppb91_coeff.  This is intentionally
        # z=3, not the recombining ion charge 4.
        temp4 = 1.0e-4 * te / (3.0 ** 2)
        a = float(rc._value(data, "a", idx)); b = float(rc._value(data, "b", idx))
        c = float(rc._value(data, "c", idx)); d = float(rc._value(data, "d", idx))
        br = float(rc._value(data, "br", idx, rc._value(data, "BR", idx, 1.0)))
        alpha = 1e-13 * 3.0 * a * (temp4 ** b) / (1.0 + c * (temp4 ** d)) * br
        return _emiss_from_alpha_vectorized(alpha, float(rc._get_wavelengths(data)[idx]))

    raise NotImplementedError(f"vectorized RL interpolation is not implemented for {line.ion} source={cache.source!r}")


def _calc_rl_abundance_mc_vectorized(
    line: RLLine,
    *,
    te_samples: np.ndarray,
    ne_samples: np.ndarray,
    hbeta_samples: np.ndarray,
    nsample: int,
    ci: float,
    distribution: str,
    rng: np.random.Generator,
    keep_samples: bool,
    cache: RLLineCache,
) -> ct.DiagnosticResult:
    flux_samples = _sample_symmetric(line.line_flux, line.line_err, nsample, rng, distribution)
    line_emiss = _line_emissivity_vectorized(line, cache, te_samples, ne_samples)
    hbeta_emiss = _hbeta_emissivity_vectorized(cache.kwargs.get("h_i_aeff_data"), te_samples, ne_samples)
    abund_samples = (flux_samples / hbeta_samples) * hbeta_emiss / line_emiss
    abund_samples = np.where(np.isfinite(abund_samples) & (line_emiss > 0) & (hbeta_emiss > 0), abund_samples, np.nan)
    value, err_minus, err_plus = _summarize(abund_samples, ci)
    return ct.DiagnosticResult(
        value=value,
        err_minus=err_minus,
        err_plus=err_plus,
        unit=None,
        samples=abund_samples if keep_samples else None,
        ratio=float(line.line_flux) / 100.0,
        ratio_samples=flux_samples / hbeta_samples if keep_samples else None,
        info={
            "ion": line.ion,
            "wavelength": line.wavelength,
            "source": cache.source,
            "line_flux": line.line_flux,
            "line_err": line.line_err,
            "hbeta_flux": 100.0,
            "ci": ci,
            "sample_distribution": distribution,
            "mc_backend": "vectorized_numpy",
        },
    )

def _calc_rl_abundance_mc(
    line: RLLine,
    *,
    te_samples: np.ndarray,
    ne_samples: np.ndarray,
    hbeta_samples: np.ndarray,
    nsample: int,
    ci: float,
    distribution: str,
    rng: np.random.Generator,
    keep_samples: bool,
    cache: RLLineCache,
) -> ct.DiagnosticResult:
    flux_samples = _sample_symmetric(line.line_flux, line.line_err, nsample, rng, distribution)
    abund_samples = np.empty(nsample, dtype=float)

    # Scalar fallback used only for unsupported/custom source layouts.  The default
    # example lines use the vectorized NumPy path in _calc_rl_abundance_mc_vectorized.
    for i in range(nsample):
        abund_samples[i] = rc.calc_abund_rl(
            line.ion,
            float(te_samples[i]),
            float(ne_samples[i]),
            line.wavelength,
            line_flux=float(flux_samples[i]),
            hbeta_flux=float(hbeta_samples[i]),
            source=cache.source,
            **cache.kwargs,
        )

    value, err_minus, err_plus = _summarize(abund_samples, ci)
    return ct.DiagnosticResult(
        value=value,
        err_minus=err_minus,
        err_plus=err_plus,
        unit=None,
        samples=abund_samples if keep_samples else None,
        ratio=float(line.line_flux) / 100.0,
        ratio_samples=flux_samples / hbeta_samples if keep_samples else None,
        info={
            "ion": line.ion,
            "wavelength": line.wavelength,
            "source": cache.source,
            "line_flux": line.line_flux,
            "line_err": line.line_err,
            "hbeta_flux": 100.0,
            "ci": ci,
            "sample_distribution": distribution,
        },
    )


# Backward-compatible aliases for code written against the v0.2.38 module names.
ORLLine = RLLine
ORLLineCache = RLLineCache
_prepare_orl_line_cache = _prepare_rl_line_cache
_calc_orl_abundance_scalar = _calc_rl_abundance_scalar
_calc_orl_abundance_mc_vectorized = _calc_rl_abundance_mc_vectorized
_calc_orl_abundance_mc = _calc_rl_abundance_mc

def _default_lines() -> list[RLLine]:
    return [
        RLLine("He+", 5875.66, 12.0, 0.4, source="PFSD13", label="He I 5876"),
        RLLine("He++", 4686.0, 0.40, 0.03, source="SH95", label="He II 4686"),
        RLLine("C++", 6151.43, 0.028, 0.004, source="collection", label="C II 6151"),
        RLLine("C3+", 4647.42, 0.030, 0.004, source="PPB91", label="C III 4647"),
        RLLine("N2+", 5679.56, 0.35, 0.03, source=None, label="N II 5679"),
        RLLine("N3+", 4640.64, 0.040, 0.006, source="PPB91", label="N III 4641"),
        RLLine("O++", 4649.13, 1.20, 0.10, source=None, label="O II 4649"),
    ]


def _print_sources() -> None:
    print("Available RL source families:")
    try:
        for ion, sources in rc.available_rl_sources().items():
            print(f"  {ion:6s}: {', '.join(sources)}")
    except Exception as exc:
        print(f"  could not list sources: {exc}")


def main(argv: Iterable[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Synthetic ORL ionic-abundance Monte Carlo example.")
    parser.add_argument("--temperature", type=float, default=10000.0, help="Nominal electron temperature in K.")
    parser.add_argument("--temperature-err", type=float, default=500.0, help="Symmetric 1-sigma or half-width Te uncertainty.")
    parser.add_argument("--density", type=float, default=5000.0, help="Nominal electron density in cm^-3.")
    parser.add_argument("--density-err", type=float, default=1000.0, help="Symmetric 1-sigma or half-width density uncertainty.")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="Nominal H-beta intensity normalization.")
    parser.add_argument("--hbeta-err", type=float, default=2.0, help="Symmetric H-beta uncertainty.")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples.")
    parser.add_argument("--sample-distribution", choices=["normal", "uniform"], default="normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval percentage.")
    parser.add_argument("--seed", type=int, default=123, help="Random seed.")
    parser.add_argument("--keep-samples", action="store_true", help="Keep sample arrays in returned DiagnosticResult objects.")
    parser.add_argument("--o-ii-source", default="SSB17", help="O II source for O++ ORL abundance; default SSB17.")
    parser.add_argument("--n-ii-source", default="FSL13", help="N II source for N2+ ORL abundance; default FSL13.")
    parser.add_argument("--list-sources", action="store_true", help="Print supported RL sources before running.")
    parser.add_argument("--no-cache-check", action="store_true", help="Skip direct-vs-cached nominal abundance consistency checks.")
    args = parser.parse_args(list(argv) if argv is not None else None)

    if args.nsample <= 0:
        raise ValueError("--nsample must be positive")

    rng = np.random.default_rng(args.seed)
    te_samples = _sample_symmetric(args.temperature, args.temperature_err, args.nsample, rng, args.sample_distribution)
    ne_samples = _sample_symmetric(args.density, args.density_err, args.nsample, rng, args.sample_distribution)
    hbeta_samples = _sample_symmetric(args.hbeta_flux, args.hbeta_err, args.nsample, rng, args.sample_distribution)

    # H beta data are shared by every abundance calculation.  Read once.
    h_i_aeff_data = rc.read_h_i_aeff()

    print("ORL ionic-abundance Monte Carlo example")
    print("--------------------------------------")
    print(f"temperature        : {args.temperature:g} +/- {args.temperature_err:g} K")
    print(f"density            : {args.density:g} +/- {args.density_err:g} cm^-3")
    print(f"Hbeta              : {args.hbeta_flux:g} +/- {args.hbeta_err:g}")
    print(f"nsample            : {args.nsample}")
    print(f"distribution       : {args.sample_distribution}")
    print(f"ci                 : {args.ci:g}%")
    print(f"O II source         : {args.o_ii_source}")
    print(f"N II source         : {args.n_ii_source}")
    print(f"keep_samples       : {args.keep_samples}")
    print("cache              : preloaded H I and source-specific RL data")
    print("MC backend          : vectorized NumPy interpolation when supported")
    print()

    if args.list_sources:
        _print_sources()
        print()

    print(f"{'Ion':8s} {'Line':14s} {'Source':12s} {'Nominal':>14s} {'MC median':>14s} {'-err':>12s} {'+err':>12s} {'samples':>8s}")
    print("-" * 103)
    for line in _default_lines():
        try:
            cache = _prepare_rl_line_cache(
                line,
                h_i_aeff_data=h_i_aeff_data,
                o_ii_source=args.o_ii_source,
                n_ii_source=args.n_ii_source,
            )
            if args.no_cache_check:
                nominal = _calc_rl_abundance_scalar(
                    line,
                    temperature=args.temperature,
                    density=args.density,
                    hbeta_flux=args.hbeta_flux,
                    source=cache.source,
                    cache_kwargs=cache.kwargs,
                )
            else:
                nominal, _cached_nominal, _cache_diff = _check_cached_abundance_matches_direct(
                    line,
                    temperature=args.temperature,
                    density=args.density,
                    hbeta_flux=args.hbeta_flux,
                    cache=cache,
                )
            try:
                result = _calc_rl_abundance_mc_vectorized(
                    line,
                    te_samples=te_samples,
                    ne_samples=ne_samples,
                    hbeta_samples=hbeta_samples,
                    nsample=args.nsample,
                    ci=args.ci,
                    distribution=args.sample_distribution,
                    rng=rng,
                    keep_samples=args.keep_samples,
                    cache=cache,
                )
            except NotImplementedError:
                result = _calc_rl_abundance_mc(
                    line,
                    te_samples=te_samples,
                    ne_samples=ne_samples,
                    hbeta_samples=hbeta_samples,
                    nsample=args.nsample,
                    ci=args.ci,
                    distribution=args.sample_distribution,
                    rng=rng,
                    keep_samples=args.keep_samples,
                    cache=cache,
                )
        except Exception as exc:
            label = line.label or f"{line.wavelength:.2f}"
            source = _line_source(line, args.o_ii_source, args.n_ii_source) or "default"
            print(f"{line.ion:8s} {label:14s} {source:12s} skipped: {exc}")
            continue
        label = line.label or f"{line.wavelength:.2f}"
        source = str(result.info.get("source", "default") if result.info else "default")
        ns = 0 if result.samples is None else len(result.samples)
        print(
            f"{line.ion:8s} {label:14s} {source:12s} "
            f"{nominal:14.6e} {result.value:14.6e} {result.err_minus:12.3e} {result.err_plus:12.3e} {ns:8d}"
        )

    print()
    print("Notes")
    print("-----")
    print("* This is a synthetic API example, not a PB 6 reproduction benchmark.")
    print("* O++ uses O II recombination lines; N2+ uses N II recombination lines.")
    print("* O II SSB17 and N II FSL13 are the default modern optical sources.")
    print("* Use --sample-distribution uniform --ci 90 for paper-style uniform intervals.")
    print("* The Nominal column is the direct scalar abundance at central Te/ne/flux values.")
    print("* Cached nominal abundances are checked against direct rc.calc_abund_rl calls by default.")
    print("* The MC loop uses vectorized NumPy interpolation for supported cached RL sources.")
    print("* The example preloads H I and source-specific RL data once; the first run may still")
    print("  spend time reading large rc_data files such as the O II SSB17 cache.")
    print("* Some optional lines may be skipped if the corresponding rc_data source is not installed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
