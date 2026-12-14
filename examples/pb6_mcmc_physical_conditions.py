#!/usr/bin/env python3
"""Benchmark PB 6 Te/ne Monte Carlo diagnostics against ApJS 257, 58 table6.

This example reads the observed line intensities in Danehkar (2021, ApJS,
257, 58) ``table4.dat``, perturbs the individual dereddened line intensities,
solves the standard CEL diagnostics, and compares the resulting median and
asymmetric errors with the published diagnostic values in ``table6.dat``.

Usage
-----
python examples/pb6_mcmc_physical_conditions.py table4.dat table6.dat --nsample 1000
python examples/pb6_mcmc_physical_conditions.py table4.dat table6.dat --nsample 10000 --sample-distribution uniform --ci 90

Data
----
This example uses the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58).  The required files are not distributed with
chianti-tools.  Download ``table4.dat`` and ``table6.dat`` from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Notes
-----
The example samples line intensities first and forms diagnostic ratios for each
Monte Carlo draw.  This is the preferred workflow for propagating measurement
errors because it preserves the nonlinear behavior of summed denominators such
as [O III] 4363/(4959+5007).
"""

from __future__ import annotations

import argparse
import math
import time
from pathlib import Path
from typing import Any

import chianti_tools as ct
from chianti_tools import obs


PB6_PUBLISHED_FALLBACK = {
    ("Te", "[N II]"): (11300.0, -260.0, 200.0),
    ("Te", "[O III]"): (14220.0, -90.0, 110.0),
    ("Ne", "[S II]"): (1800.0, -320.0, 400.0),
    ("Ne", "[Ar IV]"): (1370.0, -100.0, 70.0),
    ("Ne", "[Cl III]"): (2190.0, -270.0, 390.0),
}


def _read_table4(path: str | Path):
    """Read the ApJS 257, 58 table4.dat line-list file."""

    try:
        return obs.read_line_table(path, format="apjs257_58_table4")
    except Exception:
        # v0.1.93--v0.2.05 used the broader historical name.
        return obs.read_line_table(path, format="cds")


def _read_table6(path: str | Path | None, *, name: str = "PB 6", png: str | None = None):
    """Read published physical conditions from table6.dat.

    The returned mapping is keyed by ``(kind, ion_label)`` and contains
    ``(value, lower_error, upper_error)``.  ``Te_rc`` rows are skipped because
    this example compares uncorrected CEL diagnostics.
    """

    if path is None:
        return dict(PB6_PUBLISHED_FALLBACK)

    out: dict[tuple[str, str], tuple[float, float, float]] = {}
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
            if kind == "Te_rc":
                continue
            try:
                out[(kind, ion)] = (float(value), float(err_low), float(err_high))
            except ValueError:
                continue
    if not out and name == "PB 6":
        return dict(PB6_PUBLISHED_FALLBACK)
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
    """Build a ``line_fluxes`` dictionary from table4 dereddened intensities.

    The uncertainty columns in table4 are percent lower/upper errors.  They are
    converted to absolute lower/upper errors and passed through to the
    ``chianti-tools`` split-normal Monte Carlo sampler.
    """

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


def _fmt_result(result: ct.DiagnosticResult) -> str:
    return f"{result.value:9.0f} -{result.err_minus:6.0f} +{result.err_plus:6.0f}"


def _fmt_published(pub: tuple[float, float, float] | None) -> str:
    if pub is None:
        return "        ...        "
    value, err_low, err_high = pub
    return f"{value:9.0f} {err_low:7.0f} +{err_high:6.0f}"


def _delta_text(result: ct.DiagnosticResult, pub: tuple[float, float, float] | None) -> str:
    if pub is None:
        return "..."
    return f"{result.value - pub[0]:+.0f}"


def main() -> None:
    parser = argparse.ArgumentParser(description="PB 6 MCMC benchmark against ApJS 257, 58 table6.dat")
    parser.add_argument("table4", help="Path to Danehkar 2021 ApJS 257, 58 table4.dat")
    parser.add_argument("table6", nargs="?", default=None, help="Optional path to table6.dat with published Te/ne values")
    parser.add_argument("--name", default="PB 6", help="Object name, default: PB 6")
    parser.add_argument("--png", default="PNG278.8+04.9", help="PNG identifier, default: PNG278.8+04.9")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples, default: 1000")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed, default: 12345")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent, default: 68")
    parser.add_argument("--level-num", type=int, default=5, help="Number of low levels to use, default: 5")
    parser.add_argument("--diag-solver", default="cpp_fast", choices=["equib", "cpp", "cpp_fast", "f90", "f90_fast"], help="Diagnostic solver, default: cpp_fast")
    parser.add_argument("--keep-samples", action="store_true", help="Keep MC samples inside result objects")
    args = parser.parse_args()

    t_start = time.perf_counter()
    table = _read_table4(args.table4)
    obj = obs.select_object(table, name=args.name, png=args.png)
    published = _read_table6(args.table6, name=args.name, png=args.png)

    print("PB 6 Monte Carlo physical-condition benchmark")
    print("------------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table6       : {args.table6 if args.table6 else 'built-in PB 6 fallback values'}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"nsample      : {args.nsample}")
    print(f"diag_solver  : {args.diag_solver}")
    print(f"distribution : {args.sample_distribution}")
    print(f"ci           : {args.ci:g}%")
    print(f"level_num    : {args.level_num}")
    print()

    # Temperature line-flux dictionaries from table4.  Diagnostic ratio forms
    # use the auroral/nebular direction expected by calc_temperature.
    n2_fluxes = _line_fluxes_from_table(obj, ion="n_ii", wavelengths=[5754.60, 6548.10, 6583.50])
    o3_fluxes = _line_fluxes_from_table(obj, ion="o_iii", wavelengths=[4363.21, 4958.91, 5006.84])
    s2_fluxes = _line_fluxes_from_table(obj, ion="s_ii", wavelengths=[6730.82, 6716.44])
    ar4_fluxes = _line_fluxes_from_table(obj, ion="ar_iv", wavelengths=[4740.17, 4711.37])
    cl3_fluxes = _line_fluxes_from_table(obj, ion="cl_iii", wavelengths=[5537.60, 5517.66])

    # Start temperatures from a representative PB 6 density.  This mirrors the
    # deterministic diagnostic example and keeps the Te diagnostics independent
    # of the density diagnostics for a direct comparison with table6 rows.
    te_n2 = ct.calc_temperature(
        "n_ii",
        density=1800.0,
        wave_ratio="5755/(6548+6584)",
        line_fluxes=n2_fluxes,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 1,
        keep_samples=True,
        level_num=args.level_num,
        diag_solver=args.diag_solver,
    )
    te_o3 = ct.calc_temperature(
        "o_iii",
        density=1800.0,
        wave_ratio="4363/(4959+5007)",
        line_fluxes=o3_fluxes,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 2,
        keep_samples=True,
        level_num=args.level_num,
        diag_solver=args.diag_solver,
    )

    # Density diagnostics propagate temperature uncertainty.  Use low-ionization
    # Te([N II]) for [S II] and [Cl III], and high-ionization Te([O III]) for
    # [Ar IV].
    ne_s2 = ct.calc_density(
        "s_ii",
        temperature=te_n2,
        wave_ratio="6731/6716",
        line_fluxes=s2_fluxes,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 3,
        keep_samples=args.keep_samples,
        level_num=args.level_num,
        diag_solver=args.diag_solver,
    )
    ne_ar4 = ct.calc_density(
        "ar_iv",
        temperature=te_o3,
        wave_ratio="4740/4711",
        line_fluxes=ar4_fluxes,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 4,
        keep_samples=args.keep_samples,
        level_num=args.level_num,
        diag_solver=args.diag_solver,
    )
    ne_cl3 = ct.calc_density(
        "cl_iii",
        temperature=te_n2,
        wave_ratio="5538/5518",
        line_fluxes=cl3_fluxes,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 5,
        keep_samples=args.keep_samples,
        level_num=args.level_num,
        diag_solver=args.diag_solver,
    )

    if not args.keep_samples:
        te_n2.samples = None
        te_o3.samples = None

    rows = [
        ("Te", "[N II]", "5755/(6548+6584)", te_n2),
        ("Te", "[O III]", "4363/(4959+5007)", te_o3),
        ("Ne", "[S II]", "6731/6716", ne_s2),
        ("Ne", "[Ar IV]", "4740/4711", ne_ar4),
        ("Ne", "[Cl III]", "5538/5518", ne_cl3),
    ]

    print("Comparison with published table6 values")
    print("---------------------------------------")
    print(f"{'Kind':<4} {'Ion':<9} {'Diagnostic':<19} {'chianti-tools MC':<25} {'Published':<24} {'Delta':>8}")
    print("-" * 94)
    for kind, ion_label, diagnostic, result in rows:
        pub = published.get((kind, ion_label))
        print(
            f"{kind:<4} {ion_label:<9} {diagnostic:<19} "
            f"{_fmt_result(result):<25} {_fmt_published(pub):<24} {_delta_text(result, pub):>8}"
        )

    print()
    print("Nominal diagnostic ratios")
    print("-------------------------")
    for kind, ion_label, diagnostic, result in rows:
        print(f"{kind:<4} {ion_label:<9} {diagnostic:<19} ratio={result.ratio:.8g}")

    print()
    print("Notes")
    print("-----")
    print("* Line intensities are sampled before diagnostic ratios are constructed.")
    print("* table4 uncertainty columns are treated as lower/upper percent intensity errors.")
    print("* The published values used 90% intervals and may use different atomic data,")
    print("  correction choices, and convergence details; exact equality is not expected.")
    print("* Use --nsample 10000 for final validation; --nsample 1000 is suitable for quick tests.")
    print(f"* Elapsed time: {time.perf_counter() - t_start:.3f} s")


if __name__ == "__main__":
    main()
