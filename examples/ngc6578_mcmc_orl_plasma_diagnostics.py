#!/usr/bin/env python3
"""NGC 6578 heavy-element ORL plasma-diagnostic Monte Carlo benchmark.

This example reads the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58), selects the NGC 6578 ORL diagnostic line sets
listed in table8, propagates table4 line-intensity uncertainties with Monte
Carlo sampling, and compares the resulting C II, O II, and N II ORL plasma
diagnostics with the published table8 values.

The diagnostic implementation uses ``abundance_mode="iterative"`` by default,
matching the IDL-style iterative abundance/Te/Ne workflow used by
``run_abund_v3.pro`` more closely than a per-grid-point best-fit abundance.

Usage
-----
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat \
    --nsample 200 --sample-distribution uniform --ci 90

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


def _mc_diagnostic(spec, line_fluxes, *, args, rng, h_i_aeff_data):
    """Nominal + MC samples for one ORL diagnostic."""

    nominal_fluxes = {
        wave: (value, max(0.5 * (abs(lo) + abs(hi)), 1.0e-12))
        for wave, (value, lo, hi) in line_fluxes.items()
    }
    nominal = _run_one(spec, nominal_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)

    temps = []
    dens = []
    abunds = []
    failures = 0
    for _ in range(int(args.nsample)):
        sampled = _sample_line_fluxes(line_fluxes, rng, args.sample_distribution)
        try:
            result = _run_one(spec, sampled, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
        except Exception:
            failures += 1
            continue
        temps.append(result.temperature)
        dens.append(result.density)
        abunds.append(result.abundance)

    return nominal, _summarize(temps, ci=args.ci), _summarize(dens, ci=args.ci), _summarize(abunds, ci=args.ci), failures


def main() -> int:
    parser = argparse.ArgumentParser(description="NGC 6578 ORL plasma-diagnostic MC benchmark against Danehkar (2021) table8.dat")
    parser.add_argument("table4", help="Path to Danehkar 2021 ApJS 257, 58 table4.dat")
    parser.add_argument("table8", nargs="?", default=None, help="Optional path to table8.dat with published ORL diagnostics")
    parser.add_argument("--name", default="NGC 6578", help="Object name, default: NGC 6578")
    parser.add_argument("--png", default="PNG010.8-01.8", help="PNG identifier, default: PNG010.8-01.8")
    parser.add_argument("--nsample", type=int, default=100, help="Number of Monte Carlo samples, default: 100")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed, default: 12345")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent, default: 68")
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
    print(f"{'Ion':<6} {'Quantity':<4} {'Nominal':>12} {'MC median -err +err n':<33} {'Published table8':<27} {'Delta':>10} {'fail':>6}")
    print("-" * 108)

    for label, (spec, line_fluxes, _rows) in diagnostic_data.items():
        t_diag = time.perf_counter()
        try:
            nominal, te_sum, ne_sum, ab_sum, failures = _mc_diagnostic(spec, line_fluxes, args=args, rng=rng, h_i_aeff_data=h_i_aeff_data)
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
