#!/usr/bin/env python3
"""Benchmark PB 6 He I recombination-temperature MC against table7.

This example reads He I line intensities from Danehkar (2021, ApJS, 257, 58)
``table4.dat``, propagates flux and density uncertainties through the
proEQUIB-style He I fitted temperature diagnostic, and compares the result with
published ``table7.dat`` values.

Usage
-----
python examples/pb6_mcmc_he_i_temperature.py table4.dat table7.dat --nsample 1000
python examples/pb6_mcmc_he_i_temperature.py table4.dat table7.dat --nsample 10000 --sample-distribution uniform --ci 90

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

import chianti_tools as ct
from chianti_tools import rc
from chianti_tools import obs


RATIOS = [
    ("5876/4471", [5875.66, 4471.50], "(5875.66)/(4471.50)"),
    ("6678/4471", [6678.16, 4471.50], "(6678.16)/(4471.50)"),
]


def _read_table4(path: str | Path):
    try:
        return obs.read_line_table(path, format="apjs257_58_table4")
    except Exception:
        return obs.read_line_table(path, format="cds")


def _read_table7(path: str | Path | None, *, name: str = "PB 6", png: str | None = None):
    """Read He I temperatures from table7.dat.

    Returns mapping from diagnostic text to ``(value, err_low, err_high)``.
    ``err_low`` is kept with its table sign, e.g. negative lower error.
    """
    if path is None:
        return {}
    out: dict[str, tuple[float, float, float]] = {}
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
            if kind != "Te" or ion != "He I":
                continue
            try:
                out[diagnos] = (float(value), float(err_low), float(err_high))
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
    fluxes: dict[str, tuple[float, float, float]] = {}
    for wave in wavelengths:
        row = _find_line_row(table, ion=ion, wavelength=float(wave), tolerance=tolerance)
        value = float(row["intensity_dered"])
        low_pct = abs(float(row.get("intensity_err_low_percent") or 0.0))
        high_pct = abs(float(row.get("intensity_err_high_percent") or low_pct))
        err_low = value * low_pct / 100.0
        err_high = value * high_pct / 100.0
        key = str(int(round(float(wave))))
        fluxes[key] = (value, err_low, err_high)
    return fluxes


def _summarize_samples(samples, *, ci: float, keep_samples: bool):
    arr = np.asarray(samples, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return ct.DiagnosticResult(np.nan, np.nan, np.nan, unit="K", samples=None)
    low_q = 50.0 - float(ci) / 2.0
    high_q = 50.0 + float(ci) / 2.0
    lo, med, hi = np.percentile(arr, [low_q, 50.0, high_q])
    return ct.DiagnosticResult(float(med), float(med - lo), float(hi - med), unit="K", samples=arr if keep_samples else None)


def _fmt_result(result: ct.DiagnosticResult) -> str:
    return f"{result.value:9.0f} -{result.err_minus:6.0f} +{result.err_plus:6.0f}"


def _fmt_published(pub: tuple[float, float, float] | None) -> str:
    if pub is None:
        return "        ...        "
    value, err_low, err_high = pub
    return f"{value:9.0f} {err_low:7.0f} +{err_high:6.0f}"


def _delta_text(result: ct.DiagnosticResult, pub: tuple[float, float, float] | None) -> str:
    if pub is None or not np.isfinite(result.value):
        return "..."
    return f"{result.value - pub[0]:+.0f}"


def main() -> None:
    parser = argparse.ArgumentParser(description="PB 6 He I recombination-temperature MC benchmark against ApJS 257, 58 table7.dat")
    parser.add_argument("table4", help="Path to Danehkar 2021 ApJS 257, 58 table4.dat")
    parser.add_argument("table7", nargs="?", default=None, help="Optional path to table7.dat with published He I temperatures")
    parser.add_argument("--name", default="PB 6", help="Object name, default: PB 6")
    parser.add_argument("--png", default="PNG278.8+04.9", help="PNG identifier, default: PNG278.8+04.9")
    parser.add_argument("--density", type=float, default=1800.0, help="Electron density in cm^-3, default: 1800")
    parser.add_argument("--density-err", type=float, default=400.0, help="Symmetric density uncertainty in cm^-3, default: 400")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples, default: 1000")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed, default: 12345")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux/density MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent, default: 68")
    parser.add_argument("--coeff-set", default="porter", choices=["porter", "benjamin"], help="He I coefficient branch, default: porter")
    parser.add_argument("--keep-samples", action="store_true", help="Keep MC samples inside result objects")
    args = parser.parse_args()

    t_start = time.perf_counter()
    table = _read_table4(args.table4)
    obj = obs.select_object(table, name=args.name, png=args.png)
    published = _read_table7(args.table7, name=args.name, png=args.png)

    print("PB 6 Monte Carlo He I temperature benchmark")
    print("--------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table7       : {args.table7 if args.table7 else 'not supplied'}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"density      : {args.density:g} +/- {args.density_err:g} cm^-3")
    print(f"coefficients : {args.coeff_set}")
    print(f"nsample      : {args.nsample}")
    print(f"distribution : {args.sample_distribution}")
    print(f"ci           : {args.ci:g}%")
    print("backend      : NumPy/proEQUIB-style fitted He I ratio; no C++/Fortran solver")
    print()

    results: dict[str, ct.DiagnosticResult] = {}
    print("Comparison with published table7 He I temperatures")
    print("---------------------------------------------------")
    print(f"{'Diagnostic':<30} {'chianti-tools MC':<27} {'Published table7':<25} {'Delta':>8} {'samples':>8}")
    print("-" * 104)
    for ratio, waves, table7_key in RATIOS:
        line_fluxes = _line_fluxes_from_table(obj, ion="he_i", wavelengths=waves)
        result = rc.calc_he_i_temperature(
            density=(args.density, args.density_err),
            line_fluxes=line_fluxes,
            ratio=ratio,
            coeff_set=args.coeff_set,
            error_method="mc",
            nsample=args.nsample,
            sample_distribution=args.sample_distribution,
            ci=args.ci,
            seed=args.seed + len(results) + 1,
            keep_samples=True,
        )
        samples = result.samples
        if not args.keep_samples:
            result.samples = None
        results[table7_key] = result
        n_samples = 0 if result.samples is None else len(result.samples)
        pub = published.get(table7_key)
        print(f"{table7_key:<30} {_fmt_result(result):<27} {_fmt_published(pub):<25} {_delta_text(result, pub):>8} {n_samples:8d}")

    # Table 7 reports a mean of the two He I temperature diagnostics used for
    # PB 6.  Reproduce it by averaging paired MC samples when available.
    if all(key in results for _, _, key in RATIOS):
        sample_list = []
        for _, _, key in RATIOS:
            # Recompute with samples if they were dropped by output settings.
            # This keeps the displayed sample count controlled by --keep-samples
            # while preserving sample-wise propagation for the mean.
            res = results[key]
            if res.samples is not None:
                sample_list.append(np.asarray(res.samples, dtype=float))
        if len(sample_list) != len(RATIOS):
            tmp_samples = []
            for i, (ratio, waves, _key) in enumerate(RATIOS):
                line_fluxes = _line_fluxes_from_table(obj, ion="he_i", wavelengths=waves)
                tmp = rc.calc_he_i_temperature(
                    density=(args.density, args.density_err),
                    line_fluxes=line_fluxes,
                    ratio=ratio,
                    coeff_set=args.coeff_set,
                    error_method="mc",
                    nsample=args.nsample,
                    sample_distribution=args.sample_distribution,
                    ci=args.ci,
                    seed=args.seed + i + 1,
                    keep_samples=True,
                )
                tmp_samples.append(np.asarray(tmp.samples, dtype=float))
            sample_list = tmp_samples
        mean_samples = np.nanmean(np.vstack(sample_list), axis=0)
        mean_result = _summarize_samples(mean_samples, ci=args.ci, keep_samples=args.keep_samples)
        pub = published.get("Mean")
        n_samples = 0 if mean_result.samples is None else len(mean_result.samples)
        print(f"{'Mean':<30} {_fmt_result(mean_result):<27} {_fmt_published(pub):<25} {_delta_text(mean_result, pub):>8} {n_samples:8d}")

    print()
    print("Notes")
    print("-----")
    print("* This is a He I recombination-temperature benchmark, not a CEL diagnostic.")
    print("* The line ratios are built from dereddened table4 intensities and compared with table7.")
    print("* The default density is Ne([S II])=1800 +/- 400 cm^-3, consistent with the PB 6 table10 ORL assumptions.")
    print("* Use --coeff-set benjamin to test the alternate Benjamin coefficient block retained in the IDL routine.")
    print("* Download data from https://doi.org/10.26093/cds/vizier.22570058 or https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58")
    print(f"* Elapsed time: {time.perf_counter() - t_start:.3f} s")


if __name__ == "__main__":
    main()
