#!/usr/bin/env python3
"""PB 6 MCMC abundance table with classical and DMS14 ICF schemes.

This example is a table-producing companion to
``pb6_mcmc_abundance_analysis.py`` and
``pb6_mcmc_abundance_analysis_dm14.py``.  It recomputes representative PB 6
CEL and RL ionic-abundance Monte Carlo samples, propagates them through both
classical/KB94-WL07-style ICFs and Delgado-Inglada, Morisset & Stasińska
(2014; DMS14) model-grid ICFs, and prints rows in a pipe-separated format
similar to the published ``table13.dat`` file.

The output columns are::

    PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh

where ``Type`` is ``ORL``, ``CEL``, or ``ORL/CEL`` and ``ICF`` is the scheme or
literature label used for the derived row.  Ionic-abundance rows have an empty
``ICF`` column.  This example intentionally prints both classical rows
(``KB94``, ``WL07``, ``L00``) and ``DMS14`` rows so the two ICF schemes can be
compared in one table-like output. By default, Te and ne are fixed at the
table6/table7/table8 central values and only flux errors are propagated into
ionic-abundance MC samples; pass ``--propagate-te-ne-errors`` to also sample
Te/ne errors.

Data
----
The required input tables are the machine-readable files associated with
Danehkar (2021, ApJS, 257, 58), downloaded from CDS/VizieR.

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

Usage
-----
python examples/pb6_mcmc_abundance_classic_dms14.py table4.dat table6.dat table11.dat table12.dat table13.dat table7.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90
"""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

from chianti_tools import icf, obs, rc

# Allow this example to import sibling example modules when run from either
# the project root or another working directory.
_EXAMPLES_DIR = Path(__file__).resolve().parent
if str(_EXAMPLES_DIR) not in sys.path:
    sys.path.insert(0, str(_EXAMPLES_DIR))

import pb6_mcmc_cel_ionic_abundances as cel_ex
import pb6_mcmc_orl_ionic_abundances as rl_ex
import pb6_mcmc_abundance_analysis as base
from chianti_tools.rc_mc import (
    _check_cached_abundance_matches_direct,
    _prepare_rl_line_cache,
    _sample_symmetric,
)


CEL_REPRESENTATIVES = base.CEL_REPRESENTATIVES
RL_REPRESENTATIVES = base.RL_REPRESENTATIVES


def _finite_samples(result: Any, nsample: int) -> np.ndarray:
    return base._samples_or_broadcast(result, nsample)


def _mc_from_samples(label: str, samples: np.ndarray, args, *, formula: str = "") -> icf.ICFMCResult:
    return base._mc_result_from_samples(
        label,
        np.asarray(samples, dtype=float),
        ci=args.ci,
        keep_samples=True,
        formula=formula,
    )


def _ratio(numer: np.ndarray, denom: np.ndarray) -> np.ndarray:
    with np.errstate(divide="ignore", invalid="ignore"):
        out = numer / denom
    return np.where(denom > 0.0, out, np.nan)


def _product(observed: np.ndarray, icf_samples: np.ndarray) -> np.ndarray:
    return np.asarray(observed, dtype=float) * np.asarray(icf_samples, dtype=float)


def _icf_result_from_total(label: str, total: icf.ICFMCResult, args) -> icf.ICFMCResult:
    if total.icf_samples is not None:
        samples = np.asarray(total.icf_samples, dtype=float)
    elif total.icf is not None:
        samples = np.full(args.nsample, float(total.icf), dtype=float)
    else:
        samples = np.full(args.nsample, np.nan, dtype=float)
    return _mc_from_samples(label, samples, args, formula=f"ICF from {total.formula}")


def _fmt_row(args, ion: str, qtype: str, ref: str, result: Any) -> str:
    return (
        f"{args.png:<12}|{args.name:<13}|{ion:<12}|{qtype:<7}|{ref:<8}|"
        f"{float(result.value):.5e} |-{abs(float(result.err_minus)):.5e}|{abs(float(result.err_plus)):.5e}"
    )


def _append(rows: list[str], args, ion: str, qtype: str, ref: str, result: Any | None) -> None:
    if result is not None and np.isfinite(float(result.value)):
        rows.append(_fmt_row(args, ion, qtype, ref, result))


def _make_rl_abundances(obj, conditions: dict[str, tuple[float, float, float, float, float, float]], args) -> dict[str, Any]:
    """Representative RL abundances, kept local so this example is standalone."""
    rng = np.random.default_rng(args.seed + 2000)
    h_i_aeff_data = rc.read_h_i_aeff()
    hbeta_samples = _sample_symmetric(100.0, args.hbeta_err, args.nsample, rng, args.sample_distribution)

    out: dict[str, Any] = {}
    for spec in rl_ex.PB6_ORL_SPECS:
        # Representative lines used in the combined abundance examples.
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
            out[label] = rl_ex._mc_orl_abundance_for_line(
                line,
                cache,
                temperature_samples=te_samples,
                density_samples=ne_samples,
                hbeta_samples=hbeta_samples,
                line_flux_samples=line_samples,
                ci=args.ci,
                keep_samples=True,
            )
        except Exception as exc:
            print(f"warning: skipped RL representative {spec.published_ion} {spec.line_label} {spec.wavelength:.2f}: {exc}")
    return out


def _make_fe_abundance_from_table11(args) -> Any | None:
    """Return an MC Fe++ abundance from table11 when [Fe III] lines are tabulated.

    The table13 Fe++ row is based on Fe2+ CEL ionic abundances.  For broad
    all-object table13 reproduction, this fallback samples all available
    table11 Fe2+ rows for the selected object and computes a weight-averaged
    Fe++ abundance.  It is used only when the direct table4/CHIANTI line
    recalculation did not already produce a representative ``Fe++`` result.
    """

    try:
        rows = cel_ex._read_table11(args.table11, name=args.name, png=args.png)
    except Exception:
        return None
    fe_rows = [item for key, item in rows.items() if key[0].strip() == "Fe^2+"]
    if not fe_rows:
        return None
    rng = np.random.default_rng(args.seed + 3500)
    samples = []
    weights = []
    for value, err_low, err_high, weight in fe_rows:
        samples.append(rl_ex._sample_asymmetric(float(value), abs(float(err_low)), abs(float(err_high)), args.nsample, rng, args.sample_distribution))
        weights.append(max(float(weight), 1.0))
    arr = np.vstack(samples)
    w = np.asarray(weights, dtype=float)
    with np.errstate(invalid="ignore"):
        avg = np.average(arr, axis=0, weights=w)
    return _mc_from_samples("Fe++", avg, args, formula="Weighted mean of table11 Fe2+ CEL ionic abundances")


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Print PB 6 table13-style MCMC rows for classic and DMS14 ICF schemes")
    parser.add_argument("table4", help="Path to table4.dat line intensities")
    parser.add_argument("table6", help="Path to table6.dat CEL Te/ne values")
    parser.add_argument("table11", help="Path to table11.dat CEL ionic abundances")
    parser.add_argument("table12", help="Path to table12.dat RL ionic abundances")
    parser.add_argument("table13", nargs="?", default=None, help="Optional published table13.dat for comparison context")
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
    parser.add_argument("--he-temperature", type=float, default=None)
    parser.add_argument("--he-temperature-err", type=float, default=None)
    parser.add_argument("--he-density", type=float, default=None)
    parser.add_argument("--he-density-err", type=float, default=None)
    parser.add_argument("--heavy-temperature", type=float, default=None)
    parser.add_argument("--heavy-temperature-err", type=float, default=None)
    parser.add_argument("--heavy-density", type=float, default=None)
    parser.add_argument("--heavy-density-err", type=float, default=None)
    parser.add_argument("--hbeta-err", type=float, default=0.0)
    parser.add_argument("--no-cache-check", action="store_true")
    parser.add_argument("--propagate-te-ne-errors", action="store_true", help="Propagate Te/ne uncertainties into ionic-abundance MC samples. By default Te/ne are fixed at table6/table7/table8 central values so ionic-abundance MC errors come from flux errors only, matching the paper-style convention.")
    parser.add_argument("--header", action="store_true", help="Print a column-header row before the pipe-separated table")
    parser.add_argument("--notes", action="store_true", help="Print short explanatory notes after the table")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    start = time.perf_counter()

    table4 = cel_ex._read_table4(args.table4)
    obj = obs.select_object(table4, name=args.name, png=args.png)

    cel_conditions = cel_ex._compute_physical_conditions(obj, args)
    cel_results = base._make_cel_abundances(obj, cel_conditions, args)
    if "Fe++" not in cel_results:
        fe_from_table11 = _make_fe_abundance_from_table11(args)
        if fe_from_table11 is not None:
            cel_results["Fe++"] = fe_from_table11

    rl_conditions = rl_ex._apply_condition_overrides(
        rl_ex._read_orl_conditions(args.table7, args.table8, name=args.name, png=args.png, mode=args.condition_mode),
        args,
    )
    rl_results = _make_rl_abundances(obj, rl_conditions, args)

    inferred_n2_cel = None
    if all(key in cel_results for key in ("N+", "O++", "O+")):
        nplus = _finite_samples(cel_results["N+"], args.nsample)
        o2cel = _finite_samples(cel_results["O++"], args.nsample)
        oplus = _finite_samples(cel_results["O+"], args.nsample)
        inferred_n2_cel = _mc_from_samples(
            "N++_CEL_inferred",
            np.where(oplus > 0.0, nplus * o2cel / oplus, np.nan),
            args,
            formula="N++(CEL) = N+(CEL) * O++(CEL) / O+(CEL)",
        )

    ions_for_totals: dict[str, Any] = {}
    for key in ["He+", "He++"]:
        if key in rl_results:
            ions_for_totals[key] = rl_results[key]
    for key in ["O+", "O++", "N+", "Ne++", "S+", "S++", "Ar++", "Ar3+", "Cl++", "Fe++"]:
        if key in cel_results:
            ions_for_totals[key] = cel_results[key]
    for key in ["C++", "C3+", "N++", "N3+"]:
        if key in rl_results:
            ions_for_totals[key] = rl_results[key]

    classic_totals = icf.calc_total_abundances_mc(
        ions_for_totals,
        elements=("He", "O", "N", "Ne", "S", "Ar", "Cl", "Fe"),
        scheme="classic",
        ci=args.ci,
        keep_samples=True,
        skip_missing=True,
    )
    dms14_totals = icf.calc_total_abundances_mc(
        ions_for_totals,
        elements=("He", "O", "N", "Ne", "S", "Ar", "Cl", "C"),
        scheme="DMS14",
        ci=args.ci,
        keep_samples=True,
        skip_missing=True,
    )

    rows: list[str] = []

    # RL ionic rows and ORL totals.
    _append(rows, args, "He^+/H", "ORL", "", rl_results.get("He+"))
    _append(rows, args, "He^2+/H", "ORL", "", rl_results.get("He++"))
    _append(rows, args, "He/H", "ORL", "", classic_totals.get("He") or dms14_totals.get("He"))
    _append(rows, args, "C^2+/H", "ORL", "", rl_results.get("C++"))

    # Classical/WL07 ORL C, N, O rows in the same spirit as table13.dat.
    if classic_totals.get("O") is not None and cel_results.get("O++") is not None:
        o_total_cel = _finite_samples(classic_totals["O"], args.nsample)
        o2_cel = _finite_samples(cel_results["O++"], args.nsample)
        o_over_o2 = _ratio(o_total_cel, o2_cel)
        if rl_results.get("C++") is not None:
            c2 = _finite_samples(rl_results["C++"], args.nsample)
            c_icf = _mc_from_samples("icf(C)", o_over_o2, args, formula="O(CEL)/O++(CEL)")
            c_total = _mc_from_samples("C/H", _product(c2, o_over_o2), args, formula="C++(ORL) * O(CEL)/O++(CEL)")
            _append(rows, args, "icf(C)", "ORL", "WL07", c_icf)
            _append(rows, args, "C/H", "ORL", "WL07", c_total)
        if rl_results.get("O++") is not None:
            o2rl = _finite_samples(rl_results["O++"], args.nsample)
            o_icf = _mc_from_samples("icf(O)", o_over_o2, args, formula="O(CEL)/O++(CEL)")
            o_orl_total = _mc_from_samples("O/H", _product(o2rl, o_over_o2), args, formula="O++(ORL) * O(CEL)/O++(CEL)")
        else:
            o_orl_total = None
    else:
        o_orl_total = None

    # DMS14 C row uses C++ with the DMS14 C/O model-grid correction.
    if dms14_totals.get("C") is not None:
        _append(rows, args, "icf(C)", "ORL", "DMS14", _icf_result_from_total("icf(C)", dms14_totals["C"], args))
        _append(rows, args, "C/H", "ORL", "DMS14", dms14_totals["C"])

    _append(rows, args, "N^2+/H", "ORL", "", rl_results.get("N++"))
    _append(rows, args, "N^3+/H", "ORL", "", rl_results.get("N3+"))
    if rl_results.get("N++") is not None and inferred_n2_cel is not None and cel_results.get("N+") is not None:
        n2rl = _finite_samples(rl_results["N++"], args.nsample)
        n3rl = _finite_samples(rl_results["N3+"], args.nsample) if rl_results.get("N3+") is not None else np.zeros(args.nsample)
        nplus = _finite_samples(cel_results["N+"], args.nsample)
        n2cel = _finite_samples(inferred_n2_cel, args.nsample)
        n_icf = 1.0 + _ratio(nplus, n2cel)
        n_orl_total = _mc_from_samples("N/H", _product(n2rl + n3rl, n_icf), args, formula="(N++ + N3+)(ORL) * [1 + N+(CEL)/N++(CEL)]")
        _append(rows, args, "icf(N)", "ORL", "WL07", _mc_from_samples("icf(N)", n_icf, args, formula="1 + N+(CEL)/N++(CEL)"))
        _append(rows, args, "N/H", "ORL", "WL07", n_orl_total)
    else:
        n_orl_total = None
    _append(rows, args, "O^2+/H", "ORL", "", rl_results.get("O++"))
    if o_orl_total is not None:
        _append(rows, args, "icf(O)", "ORL", "WL07", o_icf)
        _append(rows, args, "O/H", "ORL", "WL07", o_orl_total)

    # CEL ionic rows and total rows for both classical and DMS14 schemes.
    cel_row_labels = [
        ("N^+/H", "N+"),
        ("O^+/H", "O+"),
        ("O^2+/H", "O++"),
        ("Ne^2+/H", "Ne++"),
        ("S^+/H", "S+"),
        ("S^2+/H", "S++"),
        ("Cl^2+/H", "Cl++"),
        ("Ar^2+/H", "Ar++"),
        ("Ar^3+/H", "Ar3+"),
        ("Fe^2+/H", "Fe++"),
    ]
    for label, key in cel_row_labels:
        _append(rows, args, label, "CEL", "", cel_results.get(key))

    classic_refs = {"O": "KB94", "N": "KB94", "Ne": "KB94", "S": "KB94", "Cl": "L00", "Ar": "KB94", "Fe": "ITL94"}
    for elem in ["N", "O", "Ne", "S", "Cl", "Ar", "Fe"]:
        total = classic_totals.get(elem)
        if total is None:
            continue
        ref = classic_refs[elem]
        _append(rows, args, f"icf({elem})", "CEL", ref, _icf_result_from_total(f"icf({elem})", total, args))
        _append(rows, args, f"{elem}/H", "CEL", ref, total)
        dtotal = dms14_totals.get(elem)
        if dtotal is not None:
            _append(rows, args, f"icf({elem})", "CEL", "DMS14", _icf_result_from_total(f"icf({elem})", dtotal, args))
            _append(rows, args, f"{elem}/H", "CEL", "DMS14", dtotal)

    # ADF rows.
    if rl_results.get("N++") is not None and inferred_n2_cel is not None:
        adf_n2 = base._make_ratio_result(
            "adf(N^2+)",
            rl_results["N++"],
            inferred_n2_cel,
            ci=args.ci,
            keep_samples=True,
            nsample=args.nsample,
            formula="N++(RL) / N++(CEL inferred)",
        )
        _append(rows, args, "adf(N^2+)", "ORL/CEL", "", adf_n2)
    if rl_results.get("O++") is not None and cel_results.get("O++") is not None:
        adf_o2 = icf.calc_adf_mc(rl_results["O++"], cel_results["O++"], ci=args.ci, keep_samples=True)
        _append(rows, args, "adf(O^2+)", "ORL/CEL", "", adf_o2)

    if n_orl_total is not None and classic_totals.get("N") is not None:
        _append(rows, args, "adf(N)", "ORL/CEL", "KB94", base._make_ratio_result("adf(N)", n_orl_total, classic_totals["N"], ci=args.ci, keep_samples=True, nsample=args.nsample, formula="N(ORL, WL07) / N(CEL, KB94)"))
    if n_orl_total is not None and dms14_totals.get("N") is not None:
        _append(rows, args, "adf(N)", "ORL/CEL", "DMS14", base._make_ratio_result("adf(N)", n_orl_total, dms14_totals["N"], ci=args.ci, keep_samples=True, nsample=args.nsample, formula="N(ORL, WL07) / N(CEL, DMS14)"))
    if o_orl_total is not None and classic_totals.get("O") is not None:
        _append(rows, args, "adf(O)", "ORL/CEL", "KB94", base._make_ratio_result("adf(O)", o_orl_total, classic_totals["O"], ci=args.ci, keep_samples=True, nsample=args.nsample, formula="O(ORL, WL07) / O(CEL, KB94)"))
    if o_orl_total is not None and dms14_totals.get("O") is not None:
        _append(rows, args, "adf(O)", "ORL/CEL", "DMS14", base._make_ratio_result("adf(O)", o_orl_total, dms14_totals["O"], ci=args.ci, keep_samples=True, nsample=args.nsample, formula="O(ORL, WL07) / O(CEL, DMS14)"))

    if args.header:
        print("PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh")
    for row in rows:
        print(row)

    if args.notes:
        print()
        print("Notes")
        print("-----")
        print("* Rows are produced from representative PB 6 CEL/RL lines and MCMC sample-array propagation.")
        print("* By default Te/ne are fixed at table6/table7/table8 central values; use --propagate-te-ne-errors to sample Te/ne uncertainties.")
        print("* Classical rows use KB94/WL07/L00-style ICF labels; DMS14 rows use scheme='DMS14'.")
        print("* CEL N++ is inferred from N+/H using N++/N+ = O++/O+ for adf(N^2+) and ORL N/H comparisons.")
        print(f"* Elapsed time: {time.perf_counter() - start:.3f} s")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
