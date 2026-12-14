#!/usr/bin/env python3
"""Read a real observational emission-line table and compute line ratios.

This example is designed for CDS/VizieR ``table4.dat`` from Danehkar (2021,
ApJS, 257, 58), but it illustrates the generic observation-table workflow:
read the table, select one object, inspect normalized line metadata, and compute
ratios from dereddened intensities.

Usage
-----
python examples/observational_line_table.py /path/to/table4.dat --name "PB 6"
"""

from __future__ import annotations

import argparse

import chianti_tools as ct


def main() -> None:
    parser = argparse.ArgumentParser(description="Read a CDS emission-line table and compute sample ratios.")
    parser.add_argument("table", help="Path to CDS/VizieR table4.dat")
    parser.add_argument("--name", default="PB 6", help="Object name to select, e.g. 'PB 6'")
    parser.add_argument("--png", default=None, help="Optional PNG identifier to select")
    args = parser.parse_args()

    table = ct.read_line_table(args.table, format="cds")
    obj = ct.select_object(table, name=args.name, png=args.png)

    print(f"Read {len(table)} rows from {args.table}")
    print(f"Selected {len(obj)} rows for {args.name!r}")
    print("Available objects in this table include:")
    print(", ".join(table.object_names[:8]) + (" ..." if len(table.object_names) > 8 else ""))

    print("\nFirst five normalized rows:")
    for row in obj[:5]:
        print(
            row["line_label"],
            row["ion"],
            row["line_kind"],
            row["wavelength_lab"],
            row["intensity_dered"],
            "blend" if row["is_blend"] else "",
        )

    print("\nSample ratios from dereddened intensities:")
    try:
        ratio_o3 = ct.calc_line_ratio_from_table(
            obj,
            ion="o_iii",
            wave_ratio="4363/(5007+4959)",
            value_col="intensity_dered",
        )
        print(f"[O III] 4363/(5007+4959) = {ratio_o3:.6g}")
    except Exception as exc:
        print("[O III] ratio unavailable:", exc)

    try:
        ratio_s2 = ct.calc_line_ratio_from_table(
            obj,
            ion="s_ii",
            wave_ratio="6731/6716",
            value_col="intensity_dered",
        )
        print(f"[S II] 6731/6716 = {ratio_s2:.6g}")
    except Exception as exc:
        print("[S II] ratio unavailable:", exc)


if __name__ == "__main__":
    main()
