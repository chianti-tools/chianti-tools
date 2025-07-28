#!/usr/bin/env python3
"""Benchmark chianti-tools line ratios against a small Cloudy output table.

This example reads the bundled Cloudy 17.02 O III + H I validation CSV under
``docs/validation/cloudy_o3_hydrogen``.  It compares robust line ratios, not
absolute Cloudy luminosities.  Cloudy uses its own physical model and atomic
data; the bundled run reports CHIANTI v7.1.4 for some ionic emission data.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Iterable

import numpy as np

import chianti_tools as ct
from chianti_tools import rc

DEFAULT_CLOUDY_CSV = (
    Path(__file__).resolve().parents[1]
    / "docs"
    / "validation"
    / "cloudy_o3_hydrogen"
    / "cloudy_o3_hydrogen_lines.csv"
)


def read_cloudy_csv(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as fh:
        rows = list(csv.DictReader(fh))
    return {row["label"]: row for row in rows}


def cloudy_emissivity(rows: dict[str, dict[str, str]], label: str) -> float:
    key = "emissivity_erg_cm-3_s-1"
    return float(rows[label][key])


def ratio(num: float, den: float) -> float:
    return float(num / den) if den != 0 else float("nan")


def rel_diff(model: float, reference: float) -> float:
    return float((model - reference) / reference) if reference != 0 else float("nan")


def main(argv: Iterable[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cloudy-csv", type=Path, default=DEFAULT_CLOUDY_CSV, help="Cloudy selected-line CSV file")
    parser.add_argument("--temperature", type=float, default=10000.0, help="Electron temperature in K")
    parser.add_argument("--density", type=float, default=1000.0, help="Electron density in cm^-3")
    parser.add_argument("--level-num", type=int, default=5, help="O III levels to use for chianti-tools")
    args = parser.parse_args(argv)

    rows = read_cloudy_csv(args.cloudy_csv)
    T = float(args.temperature)
    ne = float(args.density)

    # Cloudy selected-line volume emissivities from save lines emissivity.
    c_halpha = cloudy_emissivity(rows, "Halpha")
    c_hbeta = cloudy_emissivity(rows, "Hbeta")
    c_o4363 = cloudy_emissivity(rows, "OIII_4363")
    c_o4959 = cloudy_emissivity(rows, "OIII_4959")
    c_o5007 = cloudy_emissivity(rows, "OIII_5007")

    cloudy_ratios = {
        "Halpha/Hbeta": ratio(c_halpha, c_hbeta),
        "OIII_5007/OIII_4959": ratio(c_o5007, c_o4959),
        "OIII_4363/OIII_5007": ratio(c_o4363, c_o5007),
    }

    # chianti-tools local emissivity coefficients.  H I is per H+ per electron;
    # O III is per O++ ion per electron.  We compare same-ion ratios directly.
    h_alpha = rc.calc_emiss_h_i_rl(T, ne, wavelength=6562.81)
    h_beta = rc.calc_emiss_h_i_rl(T, ne, wavelength=4861.33)
    o4363 = ct.calc_emissivity("o_iii", temperature=T, density=ne, atomic_levels="4,5/", level_num=args.level_num)
    o4959 = ct.calc_emissivity("o_iii", temperature=T, density=ne, atomic_levels="2,4/", level_num=args.level_num)
    o5007 = ct.calc_emissivity("o_iii", temperature=T, density=ne, atomic_levels="3,4/", level_num=args.level_num)

    ct_ratios = {
        "Halpha/Hbeta": ratio(h_alpha, h_beta),
        "OIII_5007/OIII_4959": ratio(o5007, o4959),
        "OIII_4363/OIII_5007": ratio(o4363, o5007),
    }

    print("--- Cloudy benchmark setup ---")
    print(f"Cloudy CSV  : {args.cloudy_csv}")
    print(f"CHIANTI root: {ct.get_root()}")
    print(f"T, ne       : {T:.6g} K, {ne:.6g} cm^-3")
    print("Cloudy run  : Cloudy 17.02; some ionic emission data from CHIANTI v7.1.4")
    print("Scope       : line-ratio and unit-convention check, not an absolute luminosity comparison")
    print()

    print("--- Cloudy selected-line volume emissivities ---")
    for label in ["Halpha", "Hbeta", "OIII_4363", "OIII_4959", "OIII_5007"]:
        row = rows[label]
        print(f"{label:10s} {float(row['wavelength_A']):9.2f} A  {cloudy_emissivity(rows, label):.6e} erg cm^-3 s^-1")
    print()

    print("--- Robust line-ratio comparison ---")
    print("ratio                    chianti-tools        Cloudy        rel.diff")
    print("-" * 68)
    for key in ["Halpha/Hbeta", "OIII_5007/OIII_4959", "OIII_4363/OIII_5007"]:
        ct_val = ct_ratios[key]
        cloudy_val = cloudy_ratios[key]
        print(f"{key:24s} {ct_val:14.6e} {cloudy_val:14.6e} {rel_diff(ct_val, cloudy_val):+11.4e}")
    print()

    print("--- Context ratios not used as strict validation ---")
    print(f"Cloudy OIII_5007/Hbeta = {ratio(c_o5007, c_hbeta):.6e}")
    print(f"Cloudy OIII_4959/Hbeta = {ratio(c_o4959, c_hbeta):.6e}")
    print(f"Cloudy OIII_4363/Hbeta = {ratio(c_o4363, c_hbeta):.6e}")
    print("These depend on Cloudy's O++ ion fraction, abundance, and model normalization.")
    print()

    print("Interpretation:")
    print("  The H I and intra-O III ratios are useful checks of line-ratio scale and")
    print("  emissivity bookkeeping.  Exact equality is not expected because Cloudy 17.02")
    print("  reports CHIANTI v7.1.4 for some ionic emission data, while chianti-tools")
    print("  uses the selected CHIANTI folder directly.  The bundled Cloudy model also")
    print("  imposes a constant temperature, so Cloudy H I ratios are model outputs rather")
    print("  than pure SH95 case-B coefficients.")


if __name__ == "__main__":
    main()
