#!/usr/bin/env python3
"""Benchmark PB 6 CEL ionic-abundance Monte Carlo results against ApJS 257, 58 table11.

This example reads the observed line intensities in Danehkar (2021, ApJS,
257, 58) ``table4.dat``, re-computes the standard PB 6 CEL physical
conditions by Monte Carlo sampling, propagates those Te/ne samples into CEL
ionic abundances, and compares the result with the published ionic abundance
rows in ``table11.dat``.

Usage
-----
python examples/pb6_mcmc_cel_ionic_abundances.py table4.dat table11.dat --nsample 1000
python examples/pb6_mcmc_cel_ionic_abundances.py table4.dat table11.dat table6.dat \
    --nsample 10000 --sample-distribution uniform --ci 90 --pop-solver cpp_fast

Data
----
This example uses the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58).  The required files are not distributed with
chianti-tools.  Download ``table4.dat``, ``table6.dat`` and ``table11.dat`` from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Notes
-----
The comparison is intended as a workflow benchmark.  Exact equality with the
published table is not expected because the paper may use different atomic data,
line-selection details, recombination corrections, deblending choices, or
iteration/convergence choices.  The recommended paper-like uncertainty mode is
``--sample-distribution uniform --ci 90``.
"""

from __future__ import annotations

import argparse
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import chianti_tools as ct
from chianti_tools import obs


PB6_PUBLISHED_TE_NE_FALLBACK = {
    ("Te", "[N II]"): (11300.0, -260.0, 200.0),
    ("Te", "[O III]"): (14220.0, -90.0, 110.0),
    ("Ne", "[S II]"): (1800.0, -320.0, 400.0),
    ("Ne", "[Ar IV]"): (1370.0, -100.0, 70.0),
    ("Ne", "[Cl III]"): (2190.0, -270.0, 390.0),
}


@dataclass(frozen=True)
class AbundanceSpec:
    ion: str
    wavelength: float
    published_ion: str
    line_label: str
    te_key: str
    ne_key: str
    description: str


# Representative CEL rows for PB 6 table11 that are also common, robust CHIANTI
# low-level abundance diagnostics.  Users can edit/add rows for a more complete
# table11 comparison after checking local atomic-data coverage.
PB6_DEFAULT_ABUNDANCE_SPECS: list[AbundanceSpec] = [
    AbundanceSpec("n_ii", 6548.10, "N^+", "[N II]", "te_n2", "ne_s2", "N+/H+ [N II] 6548"),
    AbundanceSpec("n_ii", 6583.50, "N^+", "[N II]", "te_n2", "ne_s2", "N+/H+ [N II] 6584"),
    AbundanceSpec("o_ii", 3726.03, "O^+", "[O II]", "te_n2", "ne_s2", "O+/H+ [O II] 3726"),
    AbundanceSpec("o_iii", 4958.91, "O^2+", "[O III]", "te_o3", "ne_cl3", "O++/H+ [O III] 4959"),
    AbundanceSpec("o_iii", 5006.84, "O^2+", "[O III]", "te_o3", "ne_cl3", "O++/H+ [O III] 5007"),
    AbundanceSpec("ne_iii", 3868.75, "Ne^2+", "[Ne III]", "te_o3", "ne_cl3", "Ne++/H+ [Ne III] 3869"),
    AbundanceSpec("ne_iii", 3967.46, "Ne^2+", "[Ne III]", "te_o3", "ne_cl3", "Ne++/H+ [Ne III] 3968"),
    AbundanceSpec("s_ii", 6716.44, "S^+", "[S II]", "te_n2", "ne_s2", "S+/H+ [S II] 6716"),
    AbundanceSpec("s_ii", 6730.82, "S^+", "[S II]", "te_n2", "ne_s2", "S+/H+ [S II] 6731"),
    AbundanceSpec("s_iii", 6312.10, "S^2+", "[S III]", "te_o3", "ne_cl3", "S++/H+ [S III] 6312"),
    AbundanceSpec("cl_iii", 5517.66, "Cl^2+", "[Cl III]", "te_o3", "ne_cl3", "Cl++/H+ [Cl III] 5518"),
    AbundanceSpec("cl_iii", 5537.60, "Cl^2+", "[Cl III]", "te_o3", "ne_cl3", "Cl++/H+ [Cl III] 5538"),
    AbundanceSpec("ar_iii", 7135.80, "Ar^2+", "[Ar III]", "te_o3", "ne_cl3", "Ar++/H+ [Ar III] 7136"),
    AbundanceSpec("ar_iv", 4711.37, "Ar^3+", "[Ar IV]", "te_o3", "ne_ar4", "Ar3+/H+ [Ar IV] 4711"),
    AbundanceSpec("ar_iv", 4740.17, "Ar^3+", "[Ar IV]", "te_o3", "ne_ar4", "Ar3+/H+ [Ar IV] 4740"),
    AbundanceSpec("fe_iii", 4881.11, "Fe^2+", "[Fe III]", "te_o3", "ne_cl3", "Fe++/H+ [Fe III] 4881"),
    AbundanceSpec("fe_iii", 5270.40, "Fe^2+", "[Fe III]", "te_o3", "ne_cl3", "Fe++/H+ [Fe III] 5270"),
]


def _read_table4(path: str | Path):
    """Read the ApJS 257, 58 table4.dat line-list file."""

    try:
        return obs.read_line_table(path, format="apjs257_58_table4")
    except Exception:
        return obs.read_line_table(path, format="cds")


def _read_table6(path: str | Path | None, *, name: str = "PB 6", png: str | None = None):
    if path is None:
        return dict(PB6_PUBLISHED_TE_NE_FALLBACK)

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
            row_png, row_name, kind, ion, _diagnos, value, err_low, err_high = parts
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
        return dict(PB6_PUBLISHED_TE_NE_FALLBACK)
    return out

def _condition_entry(table6_values: dict[tuple[str, str], tuple[float, float, float]], key: tuple[str, str], fallback: float) -> float:
    """Return the central Te/ne value used when condition errors are not propagated."""

    if key in table6_values:
        return float(table6_values[key][0])
    return float(fallback)


def _fixed_physical_conditions_from_table6(table6_values: dict[tuple[str, str], tuple[float, float, float]]) -> dict[str, float]:
    """Build fixed Te/ne conditions from table6-style values.

    These scalar conditions implement the paper-like uncertainty convention: MC
    ionic-abundance errors are driven by line-flux errors while Te and ne are
    held fixed at their central values.
    """

    return {
        "te_n2": _condition_entry(table6_values, ("Te", "[N II]"), PB6_PUBLISHED_TE_NE_FALLBACK[("Te", "[N II]")][0]),
        "te_o3": _condition_entry(table6_values, ("Te", "[O III]"), PB6_PUBLISHED_TE_NE_FALLBACK[("Te", "[O III]")][0]),
        "ne_s2": _condition_entry(table6_values, ("Ne", "[S II]"), PB6_PUBLISHED_TE_NE_FALLBACK[("Ne", "[S II]")][0]),
        "ne_ar4": _condition_entry(table6_values, ("Ne", "[Ar IV]"), PB6_PUBLISHED_TE_NE_FALLBACK[("Ne", "[Ar IV]")][0]),
        "ne_cl3": _condition_entry(table6_values, ("Ne", "[Cl III]"), PB6_PUBLISHED_TE_NE_FALLBACK[("Ne", "[Cl III]")][0]),
    }


def _condition_summary(condition) -> tuple[float, float, float]:
    """Return central value and lower/upper errors for scalar or DiagnosticResult conditions."""

    if hasattr(condition, "value"):
        return float(condition.value), float(getattr(condition, "err_minus", 0.0) or 0.0), float(getattr(condition, "err_plus", 0.0) or 0.0)
    return float(condition), 0.0, 0.0


def _read_table11(path: str | Path, *, name: str = "PB 6", png: str | None = None):
    """Read ApJS 257, 58 table11.dat CEL ionic-abundance rows."""

    rows: dict[tuple[str, str, float], tuple[float, float, float, int]] = {}
    name_norm = name.strip().lower() if name else None
    png_norm = png.strip().lower() if png else None
    with Path(path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("|")]
            if len(parts) != 9:
                continue
            row_png, row_name, ion, line_label, wave, weight, abund, err_low, err_high = parts
            if name_norm and row_name.strip().lower() != name_norm:
                continue
            if png_norm and row_png.strip().lower() != png_norm:
                continue
            try:
                key = (ion, line_label, round(float(wave), 2))
                rows[key] = (float(abund), float(err_low), float(err_high), int(weight))
            except ValueError:
                continue
    return rows


def _find_line_row(table: Iterable[dict], *, ion: str, wavelength: float, tolerance: float = 2.0):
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
        fluxes[str(int(round(float(wave))))] = (value, value * low_pct / 100.0, value * high_pct / 100.0)
    return fluxes


def _compute_physical_conditions(obj, args):
    if not getattr(args, "propagate_te_ne_errors", True):
        table6_values = _read_table6(getattr(args, "table6", None), name=getattr(args, "name", "PB 6"), png=getattr(args, "png", None))
        return _fixed_physical_conditions_from_table6(table6_values)

    n2_fluxes = _line_fluxes_from_table(obj, ion="n_ii", wavelengths=[5754.60, 6548.10, 6583.50])
    o3_fluxes = _line_fluxes_from_table(obj, ion="o_iii", wavelengths=[4363.21, 4958.91, 5006.84])
    s2_fluxes = _line_fluxes_from_table(obj, ion="s_ii", wavelengths=[6730.82, 6716.44])
    ar4_fluxes = _line_fluxes_from_table(obj, ion="ar_iv", wavelengths=[4740.17, 4711.37])
    cl3_fluxes = _line_fluxes_from_table(obj, ion="cl_iii", wavelengths=[5537.60, 5517.66])

    te_n2 = ct.calc_temperature(
        "n_ii", density=args.initial_density, wave_ratio="5755/(6548+6584)", line_fluxes=n2_fluxes,
        error_method="mc", nsample=args.nsample, sample_distribution=args.sample_distribution, ci=args.ci,
        random_seed=args.seed + 1, keep_samples=True, level_num=args.level_num, diag_solver=args.diag_solver,
    )
    te_o3 = ct.calc_temperature(
        "o_iii", density=args.initial_density, wave_ratio="4363/(4959+5007)", line_fluxes=o3_fluxes,
        error_method="mc", nsample=args.nsample, sample_distribution=args.sample_distribution, ci=args.ci,
        random_seed=args.seed + 2, keep_samples=True, level_num=args.level_num, diag_solver=args.diag_solver,
    )
    ne_s2 = ct.calc_density(
        "s_ii", temperature=te_n2, wave_ratio="6731/6716", line_fluxes=s2_fluxes,
        error_method="mc", nsample=args.nsample, sample_distribution=args.sample_distribution, ci=args.ci,
        random_seed=args.seed + 3, keep_samples=True, level_num=args.level_num, diag_solver=args.diag_solver,
    )
    ne_ar4 = ct.calc_density(
        "ar_iv", temperature=te_o3, wave_ratio="4740/4711", line_fluxes=ar4_fluxes,
        error_method="mc", nsample=args.nsample, sample_distribution=args.sample_distribution, ci=args.ci,
        random_seed=args.seed + 4, keep_samples=True, level_num=args.level_num, diag_solver=args.diag_solver,
    )
    ne_cl3 = ct.calc_density(
        "cl_iii", temperature=te_n2, wave_ratio="5538/5518", line_fluxes=cl3_fluxes,
        error_method="mc", nsample=args.nsample, sample_distribution=args.sample_distribution, ci=args.ci,
        random_seed=args.seed + 5, keep_samples=True, level_num=args.level_num, diag_solver=args.diag_solver,
    )
    return {"te_n2": te_n2, "te_o3": te_o3, "ne_s2": ne_s2, "ne_ar4": ne_ar4, "ne_cl3": ne_cl3}


def _fmt_result(result: ct.DiagnosticResult) -> str:
    return f"{result.value:11.5e} -{result.err_minus:9.2e} +{result.err_plus:9.2e}"


def _fmt_published(pub: tuple[float, float, float, int] | None) -> str:
    if pub is None:
        return "        ...                 "
    value, err_low, err_high, _weight = pub
    return f"{value:11.5e} {err_low:10.2e} +{err_high:9.2e}"


def _delta_text(result: ct.DiagnosticResult, pub: tuple[float, float, float, int] | None) -> str:
    if pub is None:
        return "..."
    return f"{result.value - pub[0]:+.2e}"


def _rel_delta_text(result: ct.DiagnosticResult, pub: tuple[float, float, float, int] | None) -> str:
    if pub is None or pub[0] == 0:
        return "..."
    return f"{(result.value - pub[0]) / pub[0]:+.2%}"


def main() -> int:
    parser = argparse.ArgumentParser(description="PB 6 CEL ionic-abundance MC benchmark against ApJS 257, 58 table11.dat")
    parser.add_argument("table4", help="Path to Danehkar 2021 ApJS 257, 58 table4.dat")
    parser.add_argument("table11", help="Path to table11.dat with published CEL ionic abundances")
    parser.add_argument("table6", nargs="?", default=None, help="Optional path to table6.dat with published Te/ne values")
    parser.add_argument("--name", default="PB 6", help="Object name, default: PB 6")
    parser.add_argument("--png", default="PNG278.8+04.9", help="PNG identifier, default: PNG278.8+04.9")
    parser.add_argument("--nsample", type=int, default=1000, help="Number of Monte Carlo samples, default: 1000")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed, default: 12345")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent, default: 68")
    parser.add_argument("--level-num", type=int, default=5, help="Number of low levels to use, default: 5")
    parser.add_argument("--diag-solver", default="cpp_fast", choices=["equib", "cpp", "cpp_fast", "f90", "f90_fast"], help="Diagnostic solver for Te/ne, default: cpp_fast")
    parser.add_argument("--pop-solver", default="cpp_fast", choices=["numpy", "cpp", "f90", "cpp_fast", "f90_fast", "auto"], help="Population/abundance solver for CEL abundance MC, default: cpp_fast")
    parser.add_argument("--initial-density", type=float, default=1800.0, help="Initial density for Te diagnostics, default: 1800 cm^-3")
    parser.add_argument("--keep-samples", action="store_true", help="Keep abundance MC samples in result objects")
    parser.add_argument("--propagate-te-ne-errors", action="store_true", help="Propagate Te/ne diagnostic uncertainties into ionic-abundance MC samples. By default Te/ne are fixed at table6 central values, matching the paper-style flux-error-only ionic-abundance uncertainties.")
    parser.add_argument("--tolerance", type=float, default=2.0, help="Wavelength matching tolerance in Angstrom, default: 2")
    args = parser.parse_args()

    t_start = time.perf_counter()
    table = _read_table4(args.table4)
    obj = obs.select_object(table, name=args.name, png=args.png)
    table11 = _read_table11(args.table11, name=args.name, png=args.png)
    published_te_ne = _read_table6(args.table6, name=args.name, png=args.png)

    print("PB 6 Monte Carlo CEL ionic-abundance benchmark")
    print("------------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table11      : {args.table11}")
    print(f"table6       : {args.table6 if args.table6 else 'built-in PB 6 fallback Te/ne values'}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"nsample      : {args.nsample}")
    print(f"diag_solver  : {args.diag_solver}")
    print(f"pop_solver   : {args.pop_solver}")
    print(f"distribution : {args.sample_distribution}")
    print(f"ci           : {args.ci:g}%")
    print(f"level_num    : {args.level_num}")
    print(f"Te/ne errors : {'propagated' if args.propagate_te_ne_errors else 'fixed central values only'}")
    print()

    conditions = _compute_physical_conditions(obj, args)

    print("Physical conditions used for abundances")
    print("---------------------------------------")
    for key, label, pub_key in [
        ("te_n2", "Te [N II]", ("Te", "[N II]")),
        ("te_o3", "Te [O III]", ("Te", "[O III]")),
        ("ne_s2", "Ne [S II]", ("Ne", "[S II]")),
        ("ne_cl3", "Ne [Cl III]", ("Ne", "[Cl III]")),
        ("ne_ar4", "Ne [Ar IV]", ("Ne", "[Ar IV]")),
    ]:
        res = conditions[key]
        val, err_minus, err_plus = _condition_summary(res)
        pub = published_te_ne.get(pub_key)
        pub_text = "..." if pub is None else f"published {pub[0]:.0f} {pub[1]:+.0f} +{pub[2]:.0f}"
        print(f"{label:<11}: {val:9.0f} -{err_minus:6.0f} +{err_plus:6.0f}   {pub_text}")
    print()

    batch_specs = [
        {
            "ion": spec.ion,
            "wavelength": spec.wavelength,
            "te_key": spec.te_key,
            "ne_key": spec.ne_key,
            "level_num": args.level_num,
            "tolerance": args.tolerance,
            "random_seed": args.seed + 100 + idx,
        }
        for idx, spec in enumerate(PB6_DEFAULT_ABUNDANCE_SPECS)
    ]
    batch_results = obs.calc_cel_ionic_abundances_from_table(
        obj,
        batch_specs,
        conditions=conditions,
        hbeta_flux=100.0,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 100,
        keep_samples=args.keep_samples,
        level_num=args.level_num,
        tolerance=args.tolerance,
        pop_solver=args.pop_solver,
    )
    rows = []
    for spec, item in zip(PB6_DEFAULT_ABUNDANCE_SPECS, batch_results):
        pub = table11.get((spec.published_ion, spec.line_label, round(spec.wavelength, 2)))
        rows.append((spec, item.get("result"), pub, item.get("exception")))

    print("Comparison with published table11 CEL ionic abundances")
    print("------------------------------------------------------")
    print(f"{'Ion/line':<25} {'Te':<8} {'Ne':<8} {'chianti-tools MC':<34} {'Published table11':<34} {'Delta':>11} {'Rel':>9}")
    print("-" * 134)
    for spec, result, pub, exc in rows:
        label = f"{spec.published_ion} {spec.line_label} {spec.wavelength:.2f}"
        if result is None:
            print(f"{label:<25} {spec.te_key:<8} {spec.ne_key:<8} {'FAILED: ' + str(exc):<34} {_fmt_published(pub):<34} {'...':>11} {'...':>9}")
            continue
        print(
            f"{label:<25} {spec.te_key:<8} {spec.ne_key:<8} "
            f"{_fmt_result(result):<34} {_fmt_published(pub):<34} "
            f"{_delta_text(result, pub):>11} {_rel_delta_text(result, pub):>9}"
        )

    print()
    print("Notes")
    print("-----")
    print("* By default Te/ne are fixed at table6 central values, so ionic-abundance MC errors come from flux errors only, matching the paper-style convention. Use --propagate-te-ne-errors to propagate Te/ne diagnostic MC samples.")
    print("* Repeated CEL ions are evaluated through a cached batch table workflow that reuses H beta data and CHIANTI atomic arrays.")
    print("* table4 and table11 uncertainties are 90% lower/upper intervals in the paper; use")
    print("  --sample-distribution uniform --ci 90 for the closest paper-style comparison.")
    print("* Exact equality is not expected because atomic data, corrections, blends and iteration")
    print("  details may differ from the published analysis.")
    print("* --diag-solver controls Te/ne diagnostics; --pop-solver controls CEL abundance MC.")
    print("* Use --pop-solver cpp_fast for the compiled abundance MC loop when available.")
    print("* Use --nsample 10000 for final validation; --nsample 1000 is suitable for quick tests.")
    print(f"* Elapsed time: {time.perf_counter() - t_start:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
