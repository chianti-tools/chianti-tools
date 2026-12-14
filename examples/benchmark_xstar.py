#!/usr/bin/env python3
"""Benchmark CHIANTI wavelengths against small XSTAR line-list CSV files.

This example uses only the CSV files bundled under
``docs/validation/xstar_test_lines``:

* ``xstar_o8_lya_lines.csv``
* ``xstar_o7_triplet_lines.csv``

The comparison is intentionally a wavelength/transition-identification check.
XSTAR ``emit_inward`` and ``emit_outward`` values are full model outputs, while
``chianti-tools`` emissivities are local atomic coefficients; absolute values
are not compared here.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Iterable

import numpy as np

import chianti_tools as ct

DEFAULT_DATA_DIR = Path(__file__).resolve().parents[1] / "docs" / "validation" / "xstar_test_lines"


def read_xstar_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh))


def _fmt_chianti_match(row: np.void | dict[str, float] | None) -> str:
    if row is None:
        return "no CHIANTI line within tolerance"
    lower = int(row["level1"])
    upper = int(row["level2"])
    wave = float(row["wavelength"])
    return f"{lower}->{upper}@{wave:.4f} A"


def _nearest_chianti_line(info: dict[str, np.ndarray], wavelength: float, tolerance: float) -> tuple[dict[str, float] | None, float]:
    waves = np.asarray(info["wavelength"], dtype=float)
    if waves.size == 0:
        return None, np.nan
    idx = int(np.nanargmin(np.abs(waves - wavelength)))
    delta = float(waves[idx] - wavelength)
    if abs(delta) > tolerance:
        return None, delta
    return {
        "level1": float(np.asarray(info["level1"])[idx]),
        "level2": float(np.asarray(info["level2"])[idx]),
        "wavelength": float(waves[idx]),
        "a_value": float(np.asarray(info.get("a_value", np.full_like(waves, np.nan)))[idx]),
    }, delta


def compare_xstar_lines(
    *,
    ion_label: str,
    chianti_ion: str,
    csv_path: Path,
    level_num: int | None,
    tolerance: float,
) -> None:
    rows = read_xstar_csv(csv_path)
    info = ct.get_wavelengths(chianti_ion, level_num=level_num, unit="A", return_info=True)

    print(f"--- {ion_label} wavelength comparison ---")
    print(f"XSTAR CSV   : {csv_path}")
    print(f"CHIANTI ion : {chianti_ion}")
    if level_num is not None:
        print(f"level_num   : {level_num}")
    print(f"tolerance   : {tolerance:.4f} A")
    print()
    print("XSTAR wavelength and transition                         nearest CHIANTI line        delta(A)   emit_outward")
    print("-" * 110)
    for r in rows:
        wave = float(r["wavelength"])
        match, delta = _nearest_chianti_line(info, wave, tolerance)
        xtran = f"{r['lower_level']} -> {r['upper_level']}"
        xdesc = f"{wave:9.4f} A  {xtran[:42]:42s}"
        cdesc = _fmt_chianti_match(match)
        emit = float(r.get("emit_outward", "nan"))
        if match is None:
            print(f"{xdesc}  {cdesc:28s}  {delta:9.4f}  {emit:12.5g}")
        else:
            print(f"{xdesc}  {cdesc:28s}  {delta:9.4f}  {emit:12.5g}")
    print()


def main(argv: Iterable[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=DEFAULT_DATA_DIR, help="Directory containing the XSTAR CSV files")
    parser.add_argument("--tolerance", type=float, default=0.02, help="Wavelength matching tolerance in Angstrom")
    parser.add_argument("--o8-level-num", type=int, default=80, help="Maximum CHIANTI levels to read for O VIII")
    parser.add_argument("--o7-level-num", type=int, default=80, help="Maximum CHIANTI levels to read for O VII")
    args = parser.parse_args(argv)

    print("--- XSTAR wavelength benchmark setup ---")
    print(f"CHIANTI root : {ct.get_root()}")
    print(f"Data dir     : {args.data_dir}")
    print("Scope        : wavelength/transition-identification only")
    print("Note         : XSTAR emit_outward is a full model output and is printed only as context.")
    print()

    compare_xstar_lines(
        ion_label="O VIII Ly-alpha",
        chianti_ion="o_viii",
        csv_path=args.data_dir / "xstar_o8_lya_lines.csv",
        level_num=args.o8_level_num,
        tolerance=args.tolerance,
    )
    compare_xstar_lines(
        ion_label="O VII triplet",
        chianti_ion="o_vii",
        csv_path=args.data_dir / "xstar_o7_triplet_lines.csv",
        level_num=args.o7_level_num,
        tolerance=args.tolerance,
    )

    print("Interpretation:")
    print("  These CSVs come from XSTAR xout_lines1.fits tables.  The benchmark checks")
    print("  whether CHIANTI wavelengths identify the same O VIII Ly-alpha and O VII")
    print("  triplet features.  It does not compare absolute XSTAR emit_outward values")
    print("  with chianti-tools emissivity coefficients because those require matching")
    print("  XSTAR's ion fractions, geometry, column density, density, and radiative transfer.")


if __name__ == "__main__":
    main()
