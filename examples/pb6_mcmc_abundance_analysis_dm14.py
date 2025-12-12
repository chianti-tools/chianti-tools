#!/usr/bin/env python3
"""Combined PB 6 CEL+RL abundance Monte Carlo analysis with DMS14 ICFs.

This example combines the two separate PB 6 ionic-abundance benchmarks:

* ``pb6_mcmc_cel_ionic_abundances.py`` for CEL ionic abundances.
* ``pb6_mcmc_orl_ionic_abundances.py`` for recombination-line (RL) ionic abundances.

It then propagates the retained MC samples into ADFs, Delgado-Inglada,
Morisset & Stasińska (2014; DMS14) model-grid ICF total abundances, and
selected abundance ratios using :mod:`chianti_tools.icf`.
The CEL and RL benchmark examples remain separate; this script is the combined
post-processing workflow.

Data
----
This example uses the CDS/VizieR machine-readable tables associated with
Danehkar (2021, ApJS, 257, 58).  The required files are not distributed with
chianti-tools.  Download them from either:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Usage
-----
python examples/pb6_mcmc_abundance_analysis_dm14.py table4.dat table6.dat table11.dat table12.dat table13.dat table7.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path
from typing import Any

import numpy as np

import chianti_tools as ct
from chianti_tools import icf, obs, rc

# Import the benchmark specifications/helpers from the sibling examples.  This
# is acceptable here because this is an example script, while reusable MC logic
# lives in chianti_tools.rc_mc and chianti_tools.icf.
import pb6_mcmc_cel_ionic_abundances as cel_ex
import pb6_mcmc_orl_ionic_abundances as rl_ex
from chianti_tools.rc_mc import (
    _check_cached_abundance_matches_direct,
    _line_source,
    _prepare_rl_line_cache,
    _sample_symmetric,
)


CEL_REPRESENTATIVES = {
    "O+": ("o_ii", 3726.03),
    "O++": ("o_iii", 5006.84),
    "N+": ("n_ii", 6583.50),
    "Ne++": ("ne_iii", 3868.75),
    "S+": ("s_ii", 6730.82),
    "S++": ("s_iii", 6312.10),
    "Ar++": ("ar_iii", 7135.80),
    "Ar3+": ("ar_iv", 4740.17),
    "Cl++": ("cl_iii", 5537.60),
    "Fe++": ("fe_iii", 4881.11),
}

RL_REPRESENTATIVES = {
    "He+": ("He+", 5875.66),
    "He++": ("He++", 4685.68),
    "C++": ("C++", 6461.95),
    "C3+": ("C3+", 4640.64),  # fallback below corrects to C III if present
    "N++": ("N2+", 5676.02),
    "N3+": ("N3+", 4640.64),
    "O++": ("O++", 4491.23),
}


def _read_table13(path: str | Path | None, *, name: str = "PB 6", png: str | None = None) -> dict[tuple[str, str, str], tuple[float, float, float]]:
    """Read ApJS 257, 58 table13.dat mean ionic/ICF/ADF/total abundance rows."""

    rows: dict[tuple[str, str, str], tuple[float, float, float]] = {}
    if path is None:
        return rows
    name_norm = name.strip().lower() if name else None
    png_norm = png.strip().lower() if png else None
    with Path(path).open("r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = [p.strip() for p in line.rstrip("\n").split("|")]
            if len(parts) != 8:
                continue
            row_png, row_name, ion, qtype, icf_ref, abund, err_low, err_high = parts
            if name_norm and row_name.strip().lower() != name_norm:
                continue
            if png_norm and row_png.strip().lower() != png_norm:
                continue
            try:
                rows[(ion, qtype, icf_ref)] = (float(abund), float(err_low), float(err_high))
            except ValueError:
                continue
    return rows


def _fmt_published(pub: tuple[float, float, float] | None) -> str:
    if pub is None:
        return "..."
    value, err_low, err_high = pub
    return f"{value:.5e} {err_low:.2e} +{err_high:.2e}"


def _delta_text(result: Any, pub: tuple[float, float, float] | None) -> str:
    if pub is None:
        return "..."
    return f"{result.value - pub[0]:+.2e}"


def _rel_delta_text(result: Any, pub: tuple[float, float, float] | None) -> str:
    if pub is None or pub[0] == 0.0:
        return "..."
    return f"{100.0 * (result.value - pub[0]) / pub[0]:+.2f}%"


def _table13_get(table13: dict[tuple[str, str, str], tuple[float, float, float]], ion: str, qtype: str, ref: str = ""):
    return table13.get((ion, qtype, ref))


def _fmt_result(result: Any) -> str:
    ns = 0 if getattr(result, "samples", None) is None else len(result.samples)
    return f"{result.value:11.5e} -{result.err_minus:9.2e} +{result.err_plus:9.2e} {ns:7d}"


def _mc_result_from_samples(
    label: str,
    samples: np.ndarray,
    *,
    ci: float,
    keep_samples: bool,
    formula: str,
    note: str = "",
) -> icf.ICFMCResult:
    """Build an ICFMCResult from already-computed NumPy samples."""

    value, err_minus, err_plus = icf._mc_percentiles(np.asarray(samples, dtype=float), ci=ci)
    return icf.ICFMCResult(
        label,
        value,
        err_minus,
        err_plus,
        samples=np.asarray(samples, dtype=float).copy() if keep_samples else None,
        scheme="sample",
        formula=formula,
        note=note,
    )


def _samples_or_broadcast(result: Any, nsample: int) -> np.ndarray:
    """Return retained samples or broadcast the central value."""

    samples = getattr(result, "samples", None)
    if samples is None or len(samples) == 0:
        return np.full(nsample, float(result.value), dtype=float)
    arr = np.asarray(samples, dtype=float)
    if arr.size != nsample:
        raise ValueError(f"Expected {nsample} samples, got {arr.size} for {getattr(result, 'element', 'input')}.")
    return arr


def _make_ratio_result(
    label: str,
    numerator: Any,
    denominator: Any,
    *,
    ci: float,
    keep_samples: bool,
    nsample: int,
    formula: str,
    note: str = "",
) -> icf.ICFMCResult:
    """Sample-wise ratio for PB 6 ADF-style derived quantities."""

    num = _samples_or_broadcast(numerator, nsample)
    den = _samples_or_broadcast(denominator, nsample)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = num / den
    ratio = np.where(den > 0.0, ratio, np.nan)
    return _mc_result_from_samples(label, ratio, ci=ci, keep_samples=keep_samples, formula=formula, note=note)


def _make_cel_abundances(obj, conditions: dict[str, Any], args) -> dict[str, Any]:
    specs = []
    labels = []
    for label, (ion, wave) in CEL_REPRESENTATIVES.items():
        # Find the benchmark spec so the same Te/ne zone is used as the CEL table benchmark.
        spec_obj = next((s for s in cel_ex.PB6_DEFAULT_ABUNDANCE_SPECS if s.ion == ion and abs(s.wavelength - wave) < 0.02), None)
        if spec_obj is None:
            continue
        labels.append(label)
        specs.append({
            "ion": spec_obj.ion,
            "wavelength": spec_obj.wavelength,
            "te_key": spec_obj.te_key,
            "ne_key": spec_obj.ne_key,
            "level_num": args.level_num,
            "tolerance": args.line_tolerance,
        })

    batch = obs.calc_cel_ionic_abundances_from_table(
        obj,
        specs,
        conditions=conditions,
        hbeta_flux=100.0,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed + 1000,
        keep_samples=True,
        level_num=args.level_num,
        tolerance=args.line_tolerance,
        pop_solver=args.pop_solver,
    )
    out = {}
    for label, item in zip(labels, batch):
        if item.get("result") is not None:
            out[label] = item["result"]
    return out


def _make_rl_abundances(obj, conditions: dict[str, tuple[float, float, float, float, float, float]], args) -> dict[str, Any]:
    rng = np.random.default_rng(args.seed + 2000)
    h_i_aeff_data = rc.read_h_i_aeff()
    hbeta_samples = _sample_symmetric(100.0, args.hbeta_err, args.nsample, rng, args.sample_distribution)

    out = {}
    for spec in rl_ex.PB6_ORL_SPECS:
        # Representative line selection for the combined example.
        if spec.published_ion == "He^+" and abs(spec.wavelength - 5875.66) > 0.02:
            continue
        if spec.published_ion == "N^2+" and abs(spec.wavelength - 5676.02) > 0.02:
            continue
        key_map = {"He^+": "He+", "He^2+": "He++", "C^2+": "C++", "N^2+": "N++", "N^3+": "N3+", "O^2+": "O++"}
        label = key_map.get(spec.published_ion)
        if label is None:
            continue
        try:
            line = rl_ex._line_from_table4(obj, spec, tolerance=args.line_tolerance)
            line_val, line_em, line_ep = rl_ex._table4_line_errors(obj, spec, tolerance=args.line_tolerance)
            cache = _prepare_rl_line_cache(line, h_i_aeff_data=h_i_aeff_data, o_ii_source=args.o_ii_source, n_ii_source=args.n_ii_source)
            if not args.no_cache_check:
                _check_cached_abundance_matches_direct(
                    line,
                    temperature=conditions[spec.condition_key][0],
                    density=conditions[spec.condition_key][3],
                    hbeta_flux=100.0,
                    cache=cache,
                )
            te, tem, tep, ne, nem, nep = conditions[spec.condition_key]
            if getattr(args, "propagate_te_ne_errors", False):
                te_samples = rl_ex._sample_asymmetric(te, tem, tep, args.nsample, rng, args.sample_distribution)
                ne_samples = rl_ex._sample_asymmetric(ne, nem, nep, args.nsample, rng, args.sample_distribution)
            else:
                te_samples = np.full(args.nsample, float(te), dtype=float)
                ne_samples = np.full(args.nsample, float(ne), dtype=float)
            line_samples = rl_ex._sample_asymmetric(line_val, line_em, line_ep, args.nsample, rng, args.sample_distribution)
            result = rl_ex._mc_orl_abundance_for_line(
                line,
                cache,
                temperature_samples=te_samples,
                density_samples=ne_samples,
                hbeta_samples=hbeta_samples,
                line_flux_samples=line_samples,
                ci=args.ci,
                keep_samples=True,
            )
            out[label] = result
        except Exception as exc:
            print(f"warning: skipped RL representative {spec.published_ion} {spec.line_label} {spec.wavelength:.2f}: {exc}")
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Combined PB 6 CEL+RL ADF/DMS14-ICF/total abundance MC analysis")
    parser.add_argument("table4", help="Path to table4.dat line intensities")
    parser.add_argument("table6", help="Path to table6.dat CEL Te/ne values")
    parser.add_argument("table11", help="Path to table11.dat CEL ionic abundances")
    parser.add_argument("table12", help="Path to table12.dat RL ionic abundances")
    parser.add_argument("table13", nargs="?", default=None, help="Optional table13.dat mean ionic, ADF, ICF and total abundance file")
    parser.add_argument("table7", nargs="?", default=None, help="Optional table7.dat He I recombination temperature file")
    parser.add_argument("table8", nargs="?", default=None, help="Optional table8.dat heavy-element RL Te/ne file")
    parser.add_argument("--name", default="PB 6")
    parser.add_argument("--png", default="PNG278.8+04.9")
    parser.add_argument("--nsample", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=12345)
    parser.add_argument("--sample-distribution", choices=["normal", "uniform"], default="uniform")
    parser.add_argument("--ci", type=float, default=90.0)
    parser.add_argument("--level-num", type=int, default=5)
    parser.add_argument("--diag-solver", default="cpp_fast", choices=["equib", "cpp", "cpp_fast", "f90", "f90_fast"])
    parser.add_argument("--pop-solver", default="cpp_fast", choices=["numpy", "cpp", "f90", "cpp_fast", "f90_fast", "auto"])
    parser.add_argument("--initial-density", type=float, default=1800.0)
    parser.add_argument("--line-tolerance", type=float, default=2.0)
    parser.add_argument("--o-ii-source", default="SSB17")
    parser.add_argument("--n-ii-source", default="FSL13")
    parser.add_argument("--condition-mode", choices=["table10", "table7-table8"], default="table10")
    parser.add_argument("--he-temperature", type=float, default=None, help="Override He-line Te central value in K")
    parser.add_argument("--he-temperature-err", type=float, default=None, help="Symmetric He-line Te error")
    parser.add_argument("--he-density", type=float, default=None, help="Override He-line density central value in cm^-3")
    parser.add_argument("--he-density-err", type=float, default=None, help="Symmetric He-line density error")
    parser.add_argument("--heavy-temperature", type=float, default=None, help="Override heavy-RL Te central value in K")
    parser.add_argument("--heavy-temperature-err", type=float, default=None, help="Symmetric heavy-RL Te error")
    parser.add_argument("--heavy-density", type=float, default=None, help="Override heavy-RL density central value in cm^-3")
    parser.add_argument("--heavy-density-err", type=float, default=None, help="Symmetric heavy-RL density error")
    parser.add_argument("--hbeta-err", type=float, default=0.0)
    parser.add_argument("--keep-samples", action="store_true", help="Keep derived ADF/ICF sample arrays in output result objects")
    parser.add_argument("--no-cache-check", action="store_true")
    parser.add_argument("--propagate-te-ne-errors", action="store_true", help="Propagate Te/ne uncertainties into ionic-abundance MC samples. By default Te/ne are fixed at table6/table7/table8 central values so ionic-abundance MC errors come from flux errors only, matching the paper-style convention.")
    args = parser.parse_args(argv)

    start = time.perf_counter()
    table4 = cel_ex._read_table4(args.table4)
    obj = obs.select_object(table4, name=args.name, png=args.png)
    table13 = _read_table13(args.table13, name=args.name, png=args.png)

    print("PB 6 combined CEL+RL abundance MC analysis with DMS14 ICFs")
    print("-----------------------------------------------------------")
    print(f"table4       : {args.table4}")
    print(f"table6       : {args.table6}")
    print(f"table11      : {args.table11}")
    print(f"table12      : {args.table12}")
    if args.table13:
        print(f"table13      : {args.table13}")
    if args.table7:
        print(f"table7       : {args.table7}")
    if args.table8:
        print(f"table8       : {args.table8}")
    print(f"object       : {args.name} ({args.png})")
    print(f"selected rows: {len(obj)}")
    print(f"nsample      : {args.nsample}")
    print(f"distribution : {args.sample_distribution}")
    print(f"ci           : {args.ci:g}%")
    print(f"CEL diag     : {args.diag_solver}")
    print(f"CEL pop      : {args.pop_solver}")
    print(f"RL condition : {args.condition_mode}")
    print(f"RL sources   : O II={args.o_ii_source}, N II={args.n_ii_source}")
    print(f"Te/ne errors  : {'propagated' if args.propagate_te_ne_errors else 'fixed central values only'}")
    print("icf_scheme   : DMS14")
    print("ADF/DMS14 ICF backend: NumPy sample-array propagation; no C++/Fortran solver")
    print()

    cel_conditions = cel_ex._compute_physical_conditions(obj, args)
    cel_results = _make_cel_abundances(obj, cel_conditions, args)

    rl_conditions = rl_ex._apply_condition_overrides(
        rl_ex._read_orl_conditions(args.table7, args.table8, name=args.name, png=args.png, mode=args.condition_mode),
        args,
    )
    rl_results = _make_rl_abundances(obj, rl_conditions, args)

    # Paper-specific inferred CEL N2+: Danehkar (2021) estimates CEL N2+
    # from N+ by assuming N2+/N+ = O2+/O+ based on ionization potentials.
    inferred_n2_cel = None
    if all(key in cel_results for key in ("N+", "O++", "O+")):
        nplus = _samples_or_broadcast(cel_results["N+"], args.nsample)
        o2cel = _samples_or_broadcast(cel_results["O++"], args.nsample)
        oplus = _samples_or_broadcast(cel_results["O+"], args.nsample)
        with np.errstate(divide="ignore", invalid="ignore"):
            n2cel_samples = nplus * o2cel / oplus
        n2cel_samples = np.where(oplus > 0.0, n2cel_samples, np.nan)
        inferred_n2_cel = _mc_result_from_samples(
            "N++_CEL_inferred",
            n2cel_samples,
            ci=args.ci,
            keep_samples=True,
            formula="N++(CEL) = N+(CEL) * O++(CEL) / O+(CEL)",
            note="Danehkar (2021) assumption: N2+/N+ = O2+/O+.",
        )


    print("Representative ionic abundance inputs")
    print("--------------------------------------")
    print(f"{'Ion':8s} {'Source':8s} {'value -err +err samples':>45s}")
    print("-" * 65)
    for key in ["He+", "He++", "O+", "N+", "Ne++", "C++", "C3+", "N++", "N3+"]:
        if key in {"He+", "He++", "C++", "C3+", "N++", "N3+"}:
            res = rl_results.get(key)
            src = "RL"
        else:
            res = cel_results.get(key)
            src = "CEL"
        if res is not None:
            print(f"{key:8s} {src:8s} {_fmt_result(res):>45s}")
    if inferred_n2_cel is not None:
        print(f"{'N++':8s} {'CEL*':8s} {_fmt_result(inferred_n2_cel):>45s}")
    if cel_results.get("O++") is not None:
        print(f"{'O++':8s} {'CEL':8s} {_fmt_result(cel_results['O++']):>45s}")
    if rl_results.get("O++") is not None:
        print(f"{'O++':8s} {'RL':8s} {_fmt_result(rl_results['O++']):>45s}")
    print()

    derived_rows: list[tuple[str, str, str, Any, str]] = []

    print("ADF results")
    print("-----------")
    adf_results: dict[str, Any] = {}
    if rl_results.get("O++") is not None and cel_results.get("O++") is not None:
        adf_o2 = icf.calc_adf_mc(rl_results["O++"], cel_results["O++"], ci=args.ci, keep_samples=args.keep_samples)
        adf_results["adf(O^2+)"] = adf_o2
        print(f"{'ADF(O++)':12s} {_fmt_result(adf_o2)}")
        derived_rows.append(("adf(O^2+)", "ORL/CEL", "", adf_o2, "O++(RL) / O++(CEL)"))
    else:
        print("ADF(O++) skipped: O++ RL or CEL representative missing")
    if rl_results.get("N++") is not None and inferred_n2_cel is not None:
        adf_n2 = _make_ratio_result(
            "adf(N^2+)",
            rl_results["N++"],
            inferred_n2_cel,
            ci=args.ci,
            keep_samples=args.keep_samples,
            nsample=args.nsample,
            formula="N++(RL) / [N+(CEL) * O++(CEL) / O+(CEL)]",
            note="CEL N++ inferred from N++/N+ = O++/O+.",
        )
        adf_results["adf(N^2+)"] = adf_n2
        print(f"{'ADF(N++)':12s} {_fmt_result(adf_n2)}")
        derived_rows.append(("adf(N^2+)", "ORL/CEL", "", adf_n2, adf_n2.formula))
    else:
        print("ADF(N++) skipped: N++ RL or inferred N++ CEL representative missing")
    print()

    ions_for_totals = {}
    # DMS14 ICFs use CEL heavy-element ionic abundances for O/N/Ne and RL He.
    for key in ["He+", "He++"]:
        if key in rl_results:
            ions_for_totals[key] = rl_results[key]
    for key in ["O+", "O++", "N+", "Ne++", "S+", "S++", "Ar++", "Ar3+", "Cl++"]:
        if key in cel_results:
            ions_for_totals[key] = cel_results[key]
    # Carbon is usually from RLs in this optical benchmark.
    for key in ["C++", "C3+"]:
        if key in rl_results:
            ions_for_totals[key] = rl_results[key]

    try:
        omega_res = icf.calc_element_abundance_mc(
            "omega",
            ions_for_totals,
            scheme="DMS14",
            ci=args.ci,
            keep_samples=args.keep_samples,
            nsample=args.nsample,
        )
        print(f"DMS14 omega  : {_fmt_result(omega_res)}")
    except Exception:
        pass
    try:
        upsilon_res = icf.calc_element_abundance_mc(
            "upsilon",
            ions_for_totals,
            scheme="DMS14",
            ci=args.ci,
            keep_samples=args.keep_samples,
            nsample=args.nsample,
        )
        print(f"DMS14 upsilon: {_fmt_result(upsilon_res)}")
    except Exception:
        pass

    # Keep DMS14 total-abundance samples internally so elemental ADFs can be
    # computed sample-by-sample even when the user does not request output
    # samples. DMS14 uses omega=O++/(O+ + O++) and, where needed,
    # upsilon=He++/(He+ + He++).
    totals = icf.calc_total_abundances_mc(
        ions_for_totals,
        elements=("He", "O", "N", "Ne", "S", "Ar", "Cl", "C", "N/O", "Ne/O", "C/O"),
        scheme="DMS14",
        ci=args.ci,
        keep_samples=True,
        skip_missing=True,
    )
    # Elemental ADFs using DMS14 CEL totals.  For oxygen, use the same
    # scaling style as the paper comparison, but with O(CEL) from DMS14:
    # O(RL) = O++(RL) * O(CEL,DMS14)/O++(CEL).  For nitrogen, use the
    # observed RL stages N++ + N3+ divided by the DMS14 CEL N total.
    if totals.get("O") is not None and rl_results.get("O++") is not None and cel_results.get("O++") is not None:
        o_cel_total_samples = _samples_or_broadcast(totals["O"], args.nsample)
        o2_rl_samples = _samples_or_broadcast(rl_results["O++"], args.nsample)
        o2_cel_samples = _samples_or_broadcast(cel_results["O++"], args.nsample)
        with np.errstate(divide="ignore", invalid="ignore"):
            o_rl_total_samples = o2_rl_samples * o_cel_total_samples / o2_cel_samples
        o_rl_total_samples = np.where(o2_cel_samples > 0.0, o_rl_total_samples, np.nan)
        o_rl_total = _mc_result_from_samples(
            "O_RL_total_DMS14",
            o_rl_total_samples,
            ci=args.ci,
            keep_samples=True,
            formula="O(RL) = O++(RL) * O(CEL,DMS14) / O++(CEL)",
        )
        adf_o_dms14 = _make_ratio_result(
            "adf(O)",
            o_rl_total,
            totals["O"],
            ci=args.ci,
            keep_samples=args.keep_samples,
            nsample=args.nsample,
            formula="O(RL total, DMS14-scaled) / O(CEL total, DMS14)",
        )
        adf_results["adf(O)"] = adf_o_dms14
        derived_rows.append(("adf(O)", "ORL/CEL", "DMS14", adf_o_dms14, adf_o_dms14.formula))

    if totals.get("N") is not None and rl_results.get("N++") is not None:
        n2_rl_samples = _samples_or_broadcast(rl_results["N++"], args.nsample)
        if rl_results.get("N3+") is not None:
            n3_rl_samples = _samples_or_broadcast(rl_results["N3+"], args.nsample)
        else:
            n3_rl_samples = np.zeros(args.nsample, dtype=float)
        n_rl_total = _mc_result_from_samples(
            "N_RL_total",
            n2_rl_samples + n3_rl_samples,
            ci=args.ci,
            keep_samples=True,
            formula="N(RL) = N++(RL) + N3+(RL)",
        )
        adf_n_dms14 = _make_ratio_result(
            "adf(N)",
            n_rl_total,
            totals["N"],
            ci=args.ci,
            keep_samples=args.keep_samples,
            nsample=args.nsample,
            formula="[N++(RL) + N3+(RL)] / N(CEL total, DMS14)",
        )
        adf_results["adf(N)"] = adf_n_dms14
        derived_rows.append(("adf(N)", "ORL/CEL", "DMS14", adf_n_dms14, adf_n_dms14.formula))

    if len(adf_results) > 2:
        print("Additional elemental ADF results")
        print("-------------------------------")
        for key in ("adf(O)", "adf(N)"):
            if key in adf_results:
                print(f"{key:12s} {_fmt_result(adf_results[key])}")
        print()

    if not args.keep_samples:
        for res in totals.values():
            res.samples = None
            res.icf_samples = None
            res.observed_samples = None

    print("DMS14 ICF / total elemental abundances")
    print("--------------------------------")
    print(f"{'Quantity':12s} {'value -err +err samples':>45s}  formula")
    print("-" * 95)
    for key, res in totals.items():
        print(f"{key:12s} {_fmt_result(res):>45s}  {res.formula}")

    # Map the derived DMS14 outputs onto the closest table13 rows.  Rows without
    # a DMS14 table13 reference are left unmapped unless they are directly
    # comparable.
    table13_map = {
        "He": ("He/H", "ORL", ""),
        "O": ("O/H", "CEL", "DMS14"),
        "N": ("N/H", "CEL", "DMS14"),
        "Ne": ("Ne/H", "CEL", "DMS14"),
        "S": ("S/H", "CEL", "DMS14"),
        "Ar": ("Ar/H", "CEL", "DMS14"),
        "Cl": ("Cl/H", "CEL", "DMS14"),
        "C": ("C/H", "ORL", "WL07"),
    }
    for key, res in totals.items():
        if key in table13_map:
            ion, qtype, ref = table13_map[key]
            derived_rows.append((ion, qtype, ref, res, res.formula))

    if table13:
        print()
        print("Comparison with published table13 ADF/ICF/total abundances")
        print("--------------------------------------------------------------------------")
        print(f"{'Quantity':<12} {'Type':<8} {'Ref':<6} {'chianti-tools MC':<34} {'Published table13':<34} {'Delta':>11} {'Rel':>9}")
        print("-" * 122)
        seen = set()
        for ion, qtype, ref, res, _formula in derived_rows:
            key = (ion, qtype, ref)
            if key in seen:
                continue
            seen.add(key)
            pub = _table13_get(table13, ion, qtype, ref)
            print(
                f"{ion:<12} {qtype:<8} {ref:<6} {_fmt_result(res):<34} {_fmt_published(pub):<34} "
                f"{_delta_text(res, pub):>11} {_rel_delta_text(res, pub):>9}"
            )
        # Also show the table13 ADF rows that are not yet computed, so users can
        # see which formula-specific ADF comparisons remain future work.
        missing_adfs = []
        for key, pub in sorted(table13.items()):
            ion, qtype, ref = key
            if qtype == "ORL/CEL" and key not in seen:
                missing_adfs.append((ion, qtype, ref, pub))
        if missing_adfs:
            print()
            print("Published table13 ADF rows not computed by this DMS14 example yet")
            print("--------------------------------------------------------------------------")
            print(f"{'Quantity':<12} {'Type':<8} {'Ref':<6} {'Published table13':<34}  note")
            print("-" * 96)
            for ion, qtype, ref, pub in missing_adfs:
                print(f"{ion:<12} {qtype:<8} {ref:<6} {_fmt_published(pub):<34}  DMS14 ADF comparison not implemented")

    print()
    print("Notes")
    print("-----")
    print("* This example combines the separate PB 6 CEL and RL ionic-abundance workflows.")
    print("* CEL and RL benchmark scripts remain separate; this script demonstrates sample-array post-processing.")
    print("* By default Te/ne are fixed at table6/table7/table8 central values, so ionic-abundance MC errors come from flux errors only; use --propagate-te-ne-errors to include Te/ne uncertainty propagation.")
    print("* Derived ADF/ICF quantities use NumPy sample-array propagation and no C++/Fortran solver.")
    print("* DMS14 heavy-element totals use CEL O/N/Ne/etc. representatives and RL He/C representatives by default.")
    print("* Use --keep-samples if derived ADF/ICF samples are needed for plots or downstream analysis.")
    print("* table13.dat is optional; when supplied, derived ADF/ICF/total abundances are compared with published Table 13 rows.")
    print("* This DMS14 variant compares DMS14 total abundances with DMS14 table13 rows when those rows are available.")
    print("* CEL N++ is inferred from N+ using N++/N+ = O++/O+ for the adf(N^2+) comparison.")
    print(f"* Elapsed time: {time.perf_counter() - start:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
