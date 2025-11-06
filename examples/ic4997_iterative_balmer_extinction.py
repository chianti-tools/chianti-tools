#!/usr/bin/env python3
"""IC 4997 iterative Balmer extinction + physical-condition workflow.

This example demonstrates the IC 4997-style iteration discussed by Danehkar &
Parthasarathy (2022, MNRAS, 514, 1217):

1. estimate c(Hbeta) from multiple Balmer lines,
2. deredden the observed line table,
3. recompute Te([N II]) and Ne([Cl III]) from diagnostic line ratios,
4. recompute c(Hbeta), and
5. repeat until c(Hbeta), Te, and Ne converge.

The final c(Hbeta) uncertainty can include Balmer-line flux-error propagation;
physical-condition uncertainties are not Monte-Carlo sampled, matching the
assumption used in the IC 4997 extinction analysis.  The CDS tablea1 flux-error
percentages are used through ``--balmer-err-col flux_obs_err_percent`` by
default; without a valid error column the Monte-Carlo confidence limits collapse
to zero.  A fixed ORL temperature and ionic abundance can optionally be supplied
to correct the selected auroral temperature line for recombination
contamination.

Example commands::

    python examples/ic4997_iterative_balmer_extinction.py tablea1.dat \
        --nsample 10000 --ci 90

    python examples/ic4997_iterative_balmer_extinction.py tablea1.dat \
        --nsample 10000 --ci 90 \
        --temp-recombination-correction liu2000 \
        --recombination-temperature 7400 \
        --recombination-abundance 9.938e-5

Danehkar & Parthasarathy (2022) reported their low-ionization-zone
cross solution using Ne([O II]). Reproducing their Ne([O II]) intersection
requires CHIANTI 7.1.4-style [O II] atomic data. Later CHIANTI versions can
give different [O II] diagnostic curves and may not reproduce the published
Ne([O II]) intersection. Therefore this example now defaults to the more
portable [Cl III] density diagnostic; the [O II] validation can still be run
explicitly with --dens-ion o_ii --dens-wave-ratio 3729/3726 and CHIANTI 7.1.4.

CDS/VizieR data:

    https://doi.org/10.26093/cds/vizier.75141217
    https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/514/1217
"""
from __future__ import annotations

import argparse
import math
import re
import time
from pathlib import Path
from typing import Any

from chianti_tools import ext

_ROMAN = {
    "I": 1,
    "II": 2,
    "III": 3,
    "IV": 4,
    "V": 5,
    "VI": 6,
    "VII": 7,
    "VIII": 8,
    "IX": 9,
    "X": 10,
}


def _split_row(line: str) -> list[str]:
    return [x.strip() for x in line.rstrip("\n").split("|")]


def _parse_float(text: str) -> float | None:
    text = str(text).strip().replace("*", "")
    if not text or text in {"---", "--"}:
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _ion_to_chianti(ion_label: str) -> str | None:
    """Translate simple CDS ion labels into chianti-tools ion names."""
    text = str(ion_label).strip().replace("[", "").replace("]", "")
    text = re.sub(r"\s+", " ", text).strip()
    if not text:
        return None
    if re.fullmatch(r"H\s*\d+", text, flags=re.IGNORECASE):
        return "h_i"
    m = re.match(r"^([A-Za-z]{1,2})\s*([IVXLCDM]+|\d+)?", text)
    if not m:
        return None
    elem = m.group(1).lower()
    stage_token = m.group(2)
    if not stage_token:
        stage_roman = "i"
    elif stage_token.isdigit():
        stage = int(stage_token)
        stage_roman = next((k.lower() for k, v in _ROMAN.items() if v == stage), str(stage))
    else:
        stage_roman = stage_token.lower()
    return f"{elem}_{stage_roman}"


def read_tablea1_line_table(path: str | Path, *, name: str = "IC 4997") -> list[dict[str, Any]]:
    """Read the IC 4997 CDS tablea1.dat into normalized row dictionaries.

    The iterator returns the small subset of columns needed by
    ``ext.iterate_balmer_extinction_conditions`` and
    ``obs.calc_line_ratio_from_table``: laboratory wavelength, ion label,
    CHIANTI-style ion name, observed flux, and flux-error percentage.
    """

    rows: list[dict[str, Any]] = []
    for line_no, raw in enumerate(Path(path).read_text(errors="replace").splitlines(), start=1):
        parts = _split_row(raw)
        if len(parts) < 12:
            continue
        obj = parts[1].strip()
        if name and obj != name:
            continue
        wave = _parse_float(parts[3])
        flux = _parse_float(parts[6])
        err_percent = _parse_float(parts[7])
        ion_label = parts[4].strip()
        if wave is None or flux is None or not ion_label:
            continue
        note = "*" if "*" in parts[6] else ""
        row = {
            "row_index": len(rows),
            "source_line_number": line_no,
            "object_name": obj,
            "wavelength_lab": wave,
            "wavelength": wave,
            "ion_label": ion_label,
            "ion": _ion_to_chianti(ion_label),
            "flux_obs": flux,
            "observed": flux,
            "flux_obs_note": note,
            "flux_obs_err_percent": err_percent,
            "err": err_percent,
            "err_is_percent": True,
            "multiplet": parts[11].strip(),
            "is_blend": bool(note),
        }
        rows.append(row)
    return rows


def _fmt(value: float, fmt: str = ".6g") -> str:
    try:
        if not math.isfinite(float(value)):
            return "nan"
    except Exception:
        return "nan"
    return format(float(value), fmt)


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("tablea1", help="CDS tablea1.dat observed/dereddened line list")
    p.add_argument("--name", default="IC 4997", help="object name to select")
    p.add_argument("--value-col", default="flux_obs", help="observed flux column to deredden")
    p.add_argument("--balmer-err-col", default="flux_obs_err_percent", help="Balmer flux percentage-error column used for final c(Hbeta) Monte-Carlo propagation; use none/off to disable")
    p.add_argument("--balmer-set", choices=("short", "full", "strong", "ic4997", "selected"), default="ic4997")
    p.add_argument("--include-halpha", action="store_true", help="include Halpha/B3; disabled by default because Halpha was saturated in IC 4997")
    p.add_argument("--temp-ion", default="n_ii", help="temperature diagnostic ion")
    p.add_argument("--temp-wave-ratio", default="5755/(6548+6584)", help="temperature diagnostic wavelength ratio")
    p.add_argument("--temp-recombination-correction", default=None, choices=("liu2000", "auto", "auroral"), help="subtract auroral recombination contribution from the temperature diagnostic")
    p.add_argument("--recombination-temperature", type=float, default=None, help="fixed ORL temperature in K for the auroral recombination correction")
    p.add_argument("--recombination-abundance", type=float, default=None, help="fixed ORL ionic abundance/H+ for the auroral recombination correction")
    p.add_argument("--recombination-hbeta-flux", type=float, default=100.0, help="Hbeta flux scale used by the line table; IC 4997 tablea1 uses F(Hbeta)=100")
    p.add_argument("--temp-diagnostic-value-col", default="dereddened", choices=("dereddened", "observed"), help="use dereddened or observed fluxes for the temperature diagnostic")
    p.add_argument("--dens-ion", default="cl_iii", help="density diagnostic ion")
    p.add_argument("--dens-wave-ratio", default="5538/5518", help="density diagnostic wavelength ratio; default uses [Cl III] for CHIANTI-version portability")
    p.add_argument("--dens-diagnostic-value-col", default="observed", choices=("dereddened", "observed"), help="use observed fluxes by default because [Cl III] 5538/5518 is a close-line density diagnostic")
    p.add_argument("--temp-level-num", type=int, default=5)
    p.add_argument("--dens-level-num", type=int, default=5)
    p.add_argument("--initial-temperature", type=float, default=10000.0)
    p.add_argument("--initial-density", type=float, default=1000.0)
    p.add_argument("--max-iter", type=int, default=20)
    p.add_argument("--c-tol", type=float, default=1.0e-4)
    p.add_argument("--temperature-rtol", type=float, default=1.0e-3)
    p.add_argument("--density-rtol", type=float, default=1.0e-3)
    p.add_argument("--damping", type=float, default=1.0, help="iteration damping factor in (0, 1]")
    p.add_argument("--use-cross-temden", action=argparse.BooleanOptionalAction, default=True,
                   help="solve the Te/ne diagnostic pair with ct.calc_cross_temden (default: true)")
    p.add_argument("--cross-max-iter", type=int, default=20,
                   help="maximum inner iterations for ct.calc_cross_temden")
    p.add_argument("--cross-tol", type=float, default=1.0e-3,
                   help="relative convergence tolerance for ct.calc_cross_temden")
    p.add_argument("--line-match-tolerance", type=float, default=2.0, help="wavelength matching tolerance [Angstrom]")
    p.add_argument("--law", default="GAL", help="reddening law; GAL is Seaton/Howarth")
    p.add_argument("--nsample", type=int, default=10000, help="final Balmer MC sample count")
    p.add_argument("--sample-distribution", choices=("normal", "uniform"), default="normal")
    p.add_argument("--ci", type=float, default=90.0)
    p.add_argument("--seed", type=int, default=12345)
    p.add_argument("--keep-samples", action="store_true")
    p.add_argument("--diag-solver", default=None)
    p.add_argument("--pop-solver", default=None)
    p.add_argument("--root", default=None, help="optional CHIANTI root override")
    args = p.parse_args(argv)

    t0 = time.perf_counter()
    table = read_tablea1_line_table(args.tablea1, name=args.name)
    if not table:
        raise SystemExit(f"No usable rows found for object {args.name!r} in {args.tablea1}")

    balmer_err_col = args.balmer_err_col
    if balmer_err_col is not None and str(balmer_err_col).strip().lower() in {"", "none", "off", "no"}:
        balmer_err_col = None

    result = ext.iterate_balmer_extinction_conditions(
        table,
        value_col=args.value_col,
        balmer_set=args.balmer_set,
        temp_ion=args.temp_ion,
        temp_wave_ratio=args.temp_wave_ratio,
        temp_diagnostic_value_col=args.temp_diagnostic_value_col,
        dens_ion=args.dens_ion,
        dens_wave_ratio=args.dens_wave_ratio,
        dens_diagnostic_value_col=args.dens_diagnostic_value_col,
        temp_level_num=args.temp_level_num,
        dens_level_num=args.dens_level_num,
        initial_temperature=args.initial_temperature,
        initial_density=args.initial_density,
        max_iter=args.max_iter,
        c_tol=args.c_tol,
        temperature_rtol=args.temperature_rtol,
        density_rtol=args.density_rtol,
        use_cross_temden=args.use_cross_temden,
        cross_max_iter=args.cross_max_iter,
        cross_tol=args.cross_tol,
        damping=args.damping,
        tolerance=args.line_match_tolerance,
        include_halpha=args.include_halpha,
        balmer_err_low_col=balmer_err_col,
        balmer_err_high_col=balmer_err_col,
        law=args.law,
        temp_recombination_correction=args.temp_recombination_correction,
        recombination_temperature=args.recombination_temperature,
        recombination_abundance=args.recombination_abundance,
        temp_recombination_hbeta_flux=args.recombination_hbeta_flux,
        error_method="mc",
        nsample=args.nsample,
        sample_distribution=args.sample_distribution,
        ci=args.ci,
        random_seed=args.seed,
        keep_samples=args.keep_samples,
        diag_solver=args.diag_solver,
        pop_solver=args.pop_solver,
        root=args.root,
    )

    ext_result = result.extinction_result
    print("IC 4997 iterative multi-Balmer extinction workflow")
    print("---------------------------------------------------")
    print(f"tablea1      : {args.tablea1}")
    print(f"object       : {args.name}")
    print(f"Balmer set   : {args.balmer_set}")
    print(f"temperature  : {args.temp_ion} {args.temp_wave_ratio} ({args.temp_diagnostic_value_col} fluxes)")
    if args.temp_recombination_correction:
        print(f"Te recomb corr: {args.temp_recombination_correction} at Te(ORL)={args.recombination_temperature:g} K, abundance={args.recombination_abundance:g}")
    print(f"density      : {args.dens_ion} {args.dens_wave_ratio} ({args.dens_diagnostic_value_col} fluxes)")
    print(f"Te-ne solver : {'cross_temden' if args.use_cross_temden else 'sequential'}")
    print(f"law          : {args.law}")
    print(f"Balmer errors: {balmer_err_col if balmer_err_col is not None else 'disabled'}")
    print(f"converged    : {result.converged}")
    print(f"iterations   : {result.iterations}")
    print()
    print("Final solution")
    print("--------------")
    if ext_result is not None:
        err_minus = 0.0 if ext_result.err_minus is None else float(ext_result.err_minus)
        err_plus = 0.0 if ext_result.err_plus is None else float(ext_result.err_plus)
        print(f"c(Hbeta)     : {result.value:.5f} -{err_minus:.5f} +{err_plus:.5f}")
        if err_minus == 0.0 and err_plus == 0.0:
            print("c(Hbeta) err : zero; check that --balmer-err-col matches a nonzero percentage-error column")
    else:
        print(f"c(Hbeta)     : {result.value:.5f}")
    print(f"Te           : {result.temperature:.2f} K")
    print(f"ne           : {result.density:.2f} cm^-3")
    print(f"note         : {result.note}")
    print()
    print("Iteration history")
    print("-----------------")
    print(f"{'iter':>4} {'c(Hb)':>10} {'Te[K]':>12} {'ne[cm-3]':>12} {'Te ratio':>12} {'ne ratio':>12} {'dc':>10} {'dT/T':>10} {'dn/n':>10}")
    for row in result.history:
        print(
            f"{row['iteration']:4d} "
            f"{row['c_hbeta']:10.5f} "
            f"{row['temperature']:12.2f} "
            f"{row['density']:12.2f} "
            f"{row['temperature_ratio']:12.5g} "
            f"{row['density_ratio']:12.5g} "
            f"{_fmt(row['delta_c'], '.3g'):>10} "
            f"{_fmt(row['delta_temperature_rel'], '.3g'):>10} "
            f"{_fmt(row['delta_density_rel'], '.3g'):>10}"
        )
    if ext_result is not None and ext_result.lines:
        print()
        print("Final Balmer-line contributions")
        print("-------------------------------")
        print(f"{'line':<8} {'wave[A]':>10} {'c(Hb)':>10} {'weight':>12}")
        for line in ext_result.lines:
            print(f"{str(line.get('label', '')):<8} {float(line['wavelength']):10.2f} {float(line['c_hbeta']):10.5f} {float(line['weight']):12.5g}")
    print()
    print(f"Elapsed time : {time.perf_counter() - t0:.3f} s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
