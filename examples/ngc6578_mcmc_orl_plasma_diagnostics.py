#!/usr/bin/env python3
"""NGC 6578 heavy-element ORL plasma-diagnostic benchmark.

This example reads the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58), selects the NGC 6578 ORL diagnostic line sets
listed in table8, and compares the resulting C II, O II, and N II ORL plasma
diagnostics with the published table8 values.

By default the uncertainty limits are computed from the diagnostic chi-square
surface, using the lower and upper grid limits where the least-squares surface
normalized by its minimum reaches min+1.  This follows the prescription
described by Storey & Sochi (2013) and Danehkar (2021).  A Monte Carlo mode is
kept as an optional stress test, but it is not the method used for the published
ORL Te-Ne uncertainties.

The diagnostic implementation uses ``abundance_mode="iterative"`` by default,
matching the IDL-style iterative abundance/Te/Ne workflow used by
``run_abund_v3.pro`` more closely than a per-grid-point best-fit abundance.

Usage
-----
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat \
    --uncertainty-method chi2_profile

python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat \
    --uncertainty-method mc --nsample 200 --sample-distribution uniform --ci 90

Data
----
Download the CDS/VizieR tables from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Any

import numpy as np

from chianti_tools import obs, rc


DIAGNOSTICS = {
    "C II": {
        "ion": "c_ii",
        "kind": "temperature",
        "waves": [6151.43, 6461.95],
        "temperature_grid": np.logspace(2.0, 4.4, 180),
        "density_grid": None,
        "density": 2400.0,
    },
    "O II": {
        "ion": "o_ii",
        "kind": "plasma",
        "waves": [4477.90, 4491.23, 4602.13, 4661.63, 4890.86],
        "temperature_grid": np.logspace(2.0, 4.4, 80),
        "density_grid": np.logspace(2.0, 5.0, 70),
        "density": None,
    },
    "N II": {
        "ion": "n_ii",
        "kind": "plasma",
        "waves": [4432.73, 4788.13, 5676.02, 5686.21, 5927.81, 5941.65],
        "temperature_grid": np.logspace(2.0, 4.4, 80),
        "density_grid": np.logspace(2.0, 5.0, 70),
        "density": None,
    },
}


def _read_table4(path: str | Path):
    try:
        return obs.read_line_table(path, format="apjs257_58_table4")
    except Exception:
        return obs.read_line_table(path, format="cds")


def _read_table8(path: str | Path | None, *, name: str = "NGC 6578", png: str | None = None):
    """Read Danehkar (2021) table8 plasma diagnostics."""

    if path is None:
        return {}
    out: dict[tuple[str, str], tuple[float, float, float, str]] = {}
    name_norm = name.strip().lower() if name else None
    png_norm = png.strip().lower() if png else None
    with Path(path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("|")]
            if len(parts) != 8:
                continue
            row_png, row_name, kind, ion, diagnos, value, err_low, err_high = parts
            if name_norm and row_name.strip().lower() != name_norm:
                continue
            if png_norm and row_png.strip().lower() != png_norm:
                continue
            if ion not in {"C II", "O II", "N II"}:
                continue
            if kind not in {"Te", "Ne"}:
                continue
            try:
                out[(ion, kind)] = (float(value), float(err_low), float(err_high), diagnos)
            except ValueError:
                continue
    return out


def _find_line_row(table, *, ion: str, wavelength: float, tolerance: float = 2.0):
    target = obs.parse_line_label(obs.make_line_label(ion, wavelength))["ion"] if "_" not in ion else ion
    candidates = []
    for row in table:
        if row.get("is_blend"):
            continue
        if row.get("ion") != target:
            continue
        wave = row.get("wavelength_lab")
        val = row.get("intensity_dered")
        if wave is None or val is None:
            continue
        delta = abs(float(wave) - float(wavelength))
        if delta <= tolerance:
            candidates.append((delta, row))
    if not candidates:
        raise KeyError(f"No table4 line found for ion={ion!r}, wavelength={wavelength!r}")
    candidates.sort(key=lambda item: item[0])
    return candidates[0][1]


def _line_fluxes_from_table(table, *, ion: str, wavelengths: list[float], tolerance: float = 2.0):
    """Return line flux dictionary and a printable row summary."""

    fluxes: dict[float, tuple[float, float, float]] = {}
    rows: list[dict[str, Any]] = []
    for wave in wavelengths:
        row = _find_line_row(table, ion=ion, wavelength=float(wave), tolerance=tolerance)
        value = float(row["intensity_dered"])
        low_pct = abs(float(row.get("intensity_err_low_percent") or 0.0))
        high_pct = abs(float(row.get("intensity_err_high_percent") or low_pct))
        err_low = value * low_pct / 100.0
        err_high = value * high_pct / 100.0
        fluxes[float(wave)] = (value, err_low, err_high)
        rows.append(
            {
                "wave": float(wave),
                "matched_wave": float(row.get("wavelength_lab")),
                "ion": row.get("ion_print") or ion,
                "intensity": value,
                "err_low_percent": low_pct,
                "err_high_percent": high_pct,
                "row": row,
            }
        )
    return fluxes, rows


def _sample_asymmetric(value, err_low, err_high, rng, distribution: str) -> float:
    value = float(value)
    err_low = abs(float(err_low))
    err_high = abs(float(err_high))
    if distribution == "uniform":
        out = rng.uniform(value - err_low, value + err_high)
    else:
        sigma = 0.5 * (err_low + err_high)
        out = rng.normal(value, sigma)
    return max(float(out), 0.0)


def _sample_line_fluxes(line_fluxes, rng, distribution: str):
    out = {}
    for wave, (value, err_low, err_high) in line_fluxes.items():
        sampled = _sample_asymmetric(value, err_low, err_high, rng, distribution)
        sigma = max(0.5 * (abs(err_low) + abs(err_high)), 1.0e-12)
        out[wave] = (sampled, sigma)
    return out


def _summarize(samples, *, ci: float):
    arr = np.asarray(samples, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return (np.nan, np.nan, np.nan, 0)
    low_q = 50.0 - float(ci) / 2.0
    high_q = 50.0 + float(ci) / 2.0
    lo, med, hi = np.percentile(arr, [low_q, 50.0, high_q])
    return (float(med), float(med - lo), float(hi - med), int(arr.size))


def _fmt_mc(summary, *, unit: str = "") -> str:
    med, em, ep, n = summary
    if not np.isfinite(med):
        return f"{'nan':>9} {'':>16} {n:7d}"
    if unit == "cm^-3":
        return f"{med:9.0f} -{em:7.0f} +{ep:7.0f} {n:7d}"
    return f"{med:9.0f} -{em:7.0f} +{ep:7.0f} {n:7d}"


def _fmt_pub(pub):
    if pub is None:
        return "        ...        "
    value, err_low, err_high, _diagnos = pub
    return f"{value:9.0f} {err_low:7.0f} +{err_high:7.0f}"



def _normalise_flux_dict(line_fluxes, *, min_error_fraction: float):
    """Normalize original or sampled line-flux dictionaries.

    Original table4 inputs use ``(value, err_low, err_high)`` triples, while
    Monte Carlo samples use faster ``(sampled_value, sigma)`` pairs.  The fast
    MC path must accept both; otherwise every MC sample is rejected and the
    printed confidence limits become NaN.
    """

    waves = np.array(list(line_fluxes.keys()), dtype=float)
    observed = []
    sigma = []
    for wave in waves:
        item = line_fluxes[float(wave)]
        if len(item) >= 3:
            value, err_low, err_high = item[:3]
            sig = 0.5 * (abs(float(err_low)) + abs(float(err_high)))
        elif len(item) == 2:
            value, sig = item
            sig = abs(float(sig))
        else:
            value = item[0]
            sig = 0.0
        value = float(value)
        sig = max(float(sig), float(min_error_fraction) * abs(value), 1.0e-12)
        observed.append(value)
        sigma.append(sig)
    return waves, np.asarray(observed, dtype=float), np.asarray(sigma, dtype=float)


def _diagnostic_from_precomputed_grid(
    nominal,
    line_fluxes,
    *,
    abundance_mode: str,
    min_error_fraction: float,
    max_iter: int,
):
    """Fast ORL diagnostic solve using a precomputed model-unit grid.

    This avoids recomputing recombination emissivities for every Monte Carlo
    sample.  It reproduces the same grid-scanning algebra used by
    rc.calc_orl_plasma_diagnostic for the fixed line set and grid.
    """

    if "model_unit_grid" not in nominal:
        raise RuntimeError("nominal result does not contain model_unit_grid; run with return_chi2_grid=True")

    _, observed, sigma = _normalise_flux_dict(line_fluxes, min_error_fraction=min_error_fraction)
    unit = np.asarray(nominal["model_unit_grid"], dtype=float)
    temps = np.asarray(nominal["temperature_grid"], dtype=float)
    densities = np.asarray(nominal["density_grid"], dtype=float)
    invvar = np.where(sigma > 0, 1.0 / sigma**2, 0.0)
    invvar_sum = float(np.sum(invvar[invvar > 0]))

    def _valid_count(model):
        return np.sum(np.isfinite(model) & np.isfinite(observed)[None, None, :] & (invvar[None, None, :] > 0), axis=2)

    def _abundance_best_fit():
        valid = np.isfinite(unit) & (unit > 0) & np.isfinite(observed)[None, None, :] & (invvar[None, None, :] > 0)
        w = invvar[None, None, :]
        num = np.nansum(np.where(valid, w * observed[None, None, :] * unit, 0.0), axis=2)
        den = np.nansum(np.where(valid, w * unit * unit, 0.0), axis=2)
        with np.errstate(invalid="ignore", divide="ignore"):
            abund = num / den
        abund = np.where((den > 0) & np.isfinite(abund) & (abund > 0), abund, np.nan)
        return abund

    def _abundance_from_index(it, jn):
        u = unit[int(it), int(jn), :]
        valid = np.isfinite(u) & (u > 0) & np.isfinite(observed)
        if not np.any(valid):
            return np.nan
        line_abund = observed[valid] / u[valid]
        weights = u[valid].copy()
        good = np.isfinite(weights) & (weights > 0)
        if not np.any(good):
            return float(np.nanmean(line_abund))
        wmin = float(np.nanmin(weights[good]))
        if wmin > 0:
            weights = np.rint(weights / wmin)
            weights = np.where(weights > 0, weights, 1.0)
        return float(np.nansum(line_abund * weights) / np.nansum(weights))

    def _chi_for_abundance(abund):
        model = abund[:, :, None] * unit if np.ndim(abund) == 2 else float(abund) * unit
        valid = np.isfinite(model) & np.isfinite(observed)[None, None, :] & (invvar[None, None, :] > 0)
        resid = observed[None, None, :] - model
        if np.ndim(abund) == 2:
            chi = np.nansum(np.where(valid, (resid / sigma[None, None, :]) ** 2, 0.0), axis=2)
        else:
            chi = np.nansum(np.where(valid, resid * resid * invvar[None, None, :], 0.0), axis=2) / max(invvar_sum, 1.0e-300)
        chi = np.where(np.sum(valid, axis=2) >= 2, chi, np.nan)
        return chi, model

    mode = str(abundance_mode).lower().strip()
    if mode in {"iterative", "idl", "idl_iterative", "fixed_abundance"}:
        it = len(temps) // 2
        jn = len(densities) // 2
        abundance = np.nan
        chi = model = None
        for _ in range(max(1, int(max_iter))):
            abundance = _abundance_from_index(it, jn)
            if not np.isfinite(abundance) or abundance <= 0:
                raise RuntimeError("No finite ORL abundance found for MC sample")
            chi, model = _chi_for_abundance(abundance)
            if not np.any(np.isfinite(chi)):
                raise RuntimeError("No finite ORL chi-square grid found for MC sample")
            new_it, new_jn = np.unravel_index(int(np.nanargmin(chi)), chi.shape)
            if new_it == it and new_jn == jn:
                break
            it, jn = int(new_it), int(new_jn)
        abundance_grid = np.full_like(chi, float(abundance), dtype=float)
    else:
        abundance_grid = _abundance_best_fit()
        chi, model = _chi_for_abundance(abundance_grid)
        if not np.any(np.isfinite(chi)):
            raise RuntimeError("No finite ORL chi-square grid found for MC sample")

    best_i, best_j = np.unravel_index(int(np.nanargmin(chi)), chi.shape)
    best_abund = float(abundance_grid[best_i, best_j])
    return float(temps[best_i]), float(densities[best_j]), best_abund, float(chi[best_i, best_j])

def _run_one(spec, line_fluxes, *, args, rng, h_i_aeff_data):
    kwargs = dict(
        hbeta_flux=100.0,
        h_i_aeff_data=h_i_aeff_data,
        min_error_fraction=args.min_error_fraction,
        wavelength_tolerance=args.wavelength_tolerance,
        abundance_mode=args.abundance_mode,
        max_iter=args.max_iter,
        return_chi2_grid=args.return_chi2_grid,
    )
    if spec["kind"] == "temperature":
        return rc.calc_orl_temperature_diagnostic(
            spec["ion"],
            line_fluxes,
            density=args.cii_density,
            temperature_grid=spec["temperature_grid"],
            **kwargs,
        )
    return rc.calc_orl_plasma_diagnostic(
        spec["ion"],
        line_fluxes,
        temperature_grid=spec["temperature_grid"],
        density_grid=spec["density_grid"],
        **kwargs,
    )



def _profile_summary_from_chi2(result, *, quantity: str, delta: float = 1.0):
    """Return best, -err, +err from normalized chi-square profile limits.

    The paper prescription is applied to the least-squares surface normalized by
    its minimum: accepted points satisfy chi2/chi2_min <= 1 + delta.  If the
    minimum is numerically zero, the function falls back to chi2 <= chi2_min +
    delta.
    """

    if "chi2_grid" not in result:
        return (np.nan, np.nan, np.nan, 0)
    chi = np.asarray(result["chi2_grid"], dtype=float)
    finite = np.isfinite(chi)
    if not np.any(finite):
        return (np.nan, np.nan, np.nan, 0)
    chi_min = float(np.nanmin(chi[finite]))
    if chi_min > 0:
        surface = chi / chi_min
        threshold = 1.0 + float(delta)
    else:
        surface = chi
        threshold = chi_min + float(delta)

    if quantity == "Te":
        values = np.asarray(result["temperature_grid"], dtype=float)
        profile = np.nanmin(surface, axis=1)
        best = float(result["temperature"] if isinstance(result, dict) else result.temperature)
    elif quantity == "Ne":
        values = np.asarray(result["density_grid"], dtype=float)
        profile = np.nanmin(surface, axis=0)
        best = float(result["density"] if isinstance(result, dict) else result.density)
    else:
        raise ValueError("quantity must be 'Te' or 'Ne'")

    mask = np.isfinite(values) & np.isfinite(profile) & (profile <= threshold)
    if not np.any(mask) or not np.isfinite(best):
        return (best, np.nan, np.nan, 0)
    low = float(np.nanmin(values[mask]))
    high = float(np.nanmax(values[mask]))
    return (best, max(0.0, best - low), max(0.0, high - best), int(np.count_nonzero(mask)))


def _abundance_profile_summary_from_chi2(result, *, delta: float = 1.0):
    """Return abundance limits over the same normalized chi-square region."""

    if "chi2_grid" not in result or "abundance_grid" not in result:
        return (np.nan, np.nan, np.nan, 0)
    chi = np.asarray(result["chi2_grid"], dtype=float)
    abund = np.asarray(result["abundance_grid"], dtype=float)
    finite = np.isfinite(chi)
    if not np.any(finite):
        return (float(result.abundance), np.nan, np.nan, 0)
    chi_min = float(np.nanmin(chi[finite]))
    if chi_min > 0:
        surface = chi / chi_min
        threshold = 1.0 + float(delta)
    else:
        surface = chi
        threshold = chi_min + float(delta)
    mask = np.isfinite(surface) & (surface <= threshold) & np.isfinite(abund)
    best = float(result["abundance"] if isinstance(result, dict) else result.abundance)
    if not np.any(mask) or not np.isfinite(best):
        return (best, np.nan, np.nan, 0)
    low = float(np.nanmin(abund[mask]))
    high = float(np.nanmax(abund[mask]))
    return (best, max(0.0, best - low), max(0.0, high - best), int(np.count_nonzero(mask)))


def _profile_diagnostic(spec, line_fluxes, *, args, rng, h_i_aeff_data):
    """Nominal solve plus Storey--Sochi-style chi-square profile intervals."""

    nominal_fluxes = {
        wave: (value, max(0.5 * (abs(lo) + abs(hi)), 1.0e-12))
        for wave, (value, lo, hi) in line_fluxes.items()
    }

    old_return = args.return_chi2_grid
    args.return_chi2_grid = True
    try:
        nominal = _run_one(spec, nominal_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
    finally:
        args.return_chi2_grid = old_return

    te_sum = _profile_summary_from_chi2(nominal, quantity="Te", delta=args.chi2_delta)
    ne_sum = _profile_summary_from_chi2(nominal, quantity="Ne", delta=args.chi2_delta)
    ab_sum = _abundance_profile_summary_from_chi2(nominal, delta=args.chi2_delta)

    if not old_return:
        nominal.pop("chi2_grid", None)
        nominal.pop("abundance_grid", None)
        nominal.pop("model_unit_grid", None)

    return nominal, te_sum, ne_sum, ab_sum, 0


def _mc_diagnostic(spec, line_fluxes, *, args, rng, h_i_aeff_data):
    """Nominal + fast MC samples for one ORL diagnostic.

    The expensive recombination emissivity grid is computed once for the
    nominal line set.  Each MC sample then reuses the precomputed model-unit
    grid and only repeats the algebraic abundance/chi-square scan.
    """

    nominal_fluxes = {
        wave: (value, max(0.5 * (abs(lo) + abs(hi)), 1.0e-12))
        for wave, (value, lo, hi) in line_fluxes.items()
    }

    # Force return_chi2_grid=True for the nominal solve so MC samples can reuse
    # the precomputed model_unit_grid.  This is the key speed improvement.
    old_return = args.return_chi2_grid
    args.return_chi2_grid = True
    try:
        nominal = _run_one(spec, nominal_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
    finally:
        args.return_chi2_grid = old_return

    temps = []
    dens = []
    abunds = []
    failures = 0
    for _ in range(int(args.nsample)):
        # sampled values are compact (flux, sigma) pairs; the fast grid solver
        # accepts both these pairs and the original (flux, err_low, err_high)
        # table triples.
        sampled = _sample_line_fluxes(line_fluxes, rng, args.sample_distribution)
        try:
            te, ne, abundance, _chi = _diagnostic_from_precomputed_grid(
                nominal,
                sampled,
                abundance_mode=args.abundance_mode,
                min_error_fraction=args.min_error_fraction,
                max_iter=args.max_iter,
            )
        except Exception:
            failures += 1
            continue
        temps.append(te)
        dens.append(ne)
        abunds.append(abundance)

    # Drop heavy grids unless explicitly requested.
    if not old_return:
        nominal.pop("chi2_grid", None)
        nominal.pop("abundance_grid", None)
        nominal.pop("model_unit_grid", None)

    return nominal, _summarize(temps, ci=args.ci), _summarize(dens, ci=args.ci), _summarize(abunds, ci=args.ci), failures


def main() -> int:
    parser = argparse.ArgumentParser(description="NGC 6578 ORL plasma-diagnostic benchmark against Danehkar (2021) table8.dat")
    parser.add_argument("table4", help="Path to Danehkar 2021 ApJS 257, 58 table4.dat")
    parser.add_argument("table8", nargs="?", default=None, help="Optional path to table8.dat with published ORL diagnostics")
    parser.add_argument("--name", default="NGC 6578", help="Object name, default: NGC 6578")
    parser.add_argument("--png", default="PNG010.8-01.8", help="PNG identifier, default: PNG010.8-01.8")
    parser.add_argument("--uncertainty-method", default="chi2_profile", choices=["chi2_profile", "mc"], help="Uncertainty method: chi2_profile follows Storey & Sochi/Danehkar; mc is optional, default: chi2_profile")
    parser.add_argument("--chi2-delta", type=float, default=1.0, help="Delta applied to normalized chi-square profile, default: 1")
    parser.add_argument("--nsample", type=int, default=100, help="Number of Monte Carlo samples when --uncertainty-method mc, default: 100")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed, default: 12345")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central MC confidence interval in percent, default: 68")
    parser.add_argument("--cii-density", type=float, default=2400.0, help="Fixed density for C II temperature diagnostic, default: 2400 cm^-3")
    parser.add_argument("--abundance-mode", default="iterative", choices=["iterative", "best_fit", "idl_iterative"], help="ORL abundance mode, default: iterative")
    parser.add_argument("--min-error-fraction", type=float, default=0.05, help="Minimum fractional line error used in fits, default: 0.05")
    parser.add_argument("--wavelength-tolerance", type=float, default=1.5, help="Wavelength matching tolerance in Angstrom, default: 1.5")
    parser.add_argument("--max-iter", type=int, default=10, help="Maximum iterative abundance/diagnostic iterations, default: 10")
    parser.add_argument("--rc-root", default=None, help="Optional AtomNeb/rc2atomneb recombination-data root")
    parser.add_argument("--return-chi2-grid", action="store_true", help="Keep chi-square grids in nominal result objects")
    args = parser.parse_args()

    t_start = time.perf_counter()
    if args.rc_root:
        rc.set_rc_root(args.rc_root)
    table = _read_table4(args.table4)
    obj = obs.select_object(table, name=args.name, png=args.png)
    published = _read_table8(args.table8, name=args.name, png=args.png)
    rng = np.random.default_rng(args.seed)
    try:
        h_i_aeff_data = rc.read_h_i_aeff()
    except Exception as exc:
        print("This example requires AtomNeb/rc2atomneb recombination data.")
        print("Set the rc_data path with --rc-root /path/to/rc_data,")
        print("call chianti_tools.rc.set_rc_root(...), or run chianti_tools.download_rc().")
        print(f"Reason: {exc}")
        return 1

    print("NGC 6578 Monte Carlo heavy-element ORL plasma diagnostics")
    print("---------------------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table8       : {args.table8 if args.table8 else 'not supplied'}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"uncertainty : {args.uncertainty_method}")
    if args.uncertainty_method == "chi2_profile":
        print(f"chi2 delta   : {args.chi2_delta:g} on normalized chi-square")
    else:
        print(f"nsample      : {args.nsample}")
        print(f"distribution : {args.sample_distribution}")
        print(f"ci           : {args.ci:g}%")
    print(f"abund. mode  : {args.abundance_mode}")
    print(f"C II density : {args.cii_density:g} cm^-3")
    print()

    print("Selected ORL lines from table4")
    print("------------------------------")
    diagnostic_data = {}
    for label, spec in DIAGNOSTICS.items():
        line_fluxes, rows = _line_fluxes_from_table(obj, ion=spec["ion"], wavelengths=spec["waves"])
        diagnostic_data[label] = (spec, line_fluxes, rows)
        print(f"{label}:")
        for row in rows:
            print(
                f"  {row['wave']:8.2f} A matched={row['matched_wave']:8.2f} "
                f"I={row['intensity']:9.4g} "
                f"-{row['err_low_percent']:5.1f}% +{row['err_high_percent']:5.1f}%"
            )
    print()

    print("Comparison with published table8 ORL diagnostics")
    print("------------------------------------------------")
    interval_label = "Profile -err +err n" if args.uncertainty_method == "chi2_profile" else "MC median -err +err n"
    print(f"{'Ion':<6} {'Quantity':<4} {'Nominal':>12} {interval_label:<33} {'Published table8':<27} {'Delta':>10} {'fail':>6}")
    print("-" * 108)

    for label, (spec, line_fluxes, _rows) in diagnostic_data.items():
        t_diag = time.perf_counter()
        try:
            if args.uncertainty_method == "mc":
                nominal, te_sum, ne_sum, ab_sum, failures = _mc_diagnostic(spec, line_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
            else:
                nominal, te_sum, ne_sum, ab_sum, failures = _profile_diagnostic(spec, line_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
        except Exception as exc:
            print(f"{label:<6} {'...':<4} skipped: {exc}")
            continue

        rows_to_print = [("Te", nominal.temperature, te_sum, "K")]
        if spec["kind"] == "plasma":
            rows_to_print.append(("Ne", nominal.density, ne_sum, "cm^-3"))

        for quantity, nominal_value, summary, unit in rows_to_print:
            pub = published.get((label, quantity))
            delta = "..."
            if pub is not None and np.isfinite(nominal_value):
                delta = f"{nominal_value - pub[0]:+.0f}"
            print(
                f"{label:<6} {quantity:<4} {nominal_value:12.0f} "
                f"{_fmt_mc(summary, unit=unit):<33} {_fmt_pub(pub):<27} {delta:>10} {failures:6d}"
            )
        print(f"{label:<6} {'X/H':<4} {nominal.abundance:12.5e} {_fmt_mc(ab_sum):<33} {'...':<27} {'...':>10} {failures:6d}")
        print(f"{label:<6} {'time':<4} {time.perf_counter() - t_diag:12.3f} s")

    print()
    print(f"Elapsed time : {time.perf_counter() - t_start:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
