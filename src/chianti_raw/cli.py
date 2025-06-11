#!/usr/bin/env python3
from __future__ import annotations

import argparse
import numpy as np

from .core import available_ions, read_aij, read_elj, read_omij


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Inspect raw CHIANTI atomic data.")
    ap.add_argument("chianti_root", help="Path to CHIANTI data root")
    ap.add_argument("--atom", help="Element symbol, e.g. o")
    ap.add_argument("--ion", help="Ion stage, e.g. iii or 3")
    ap.add_argument("--level-num", type=int, default=None)
    ap.add_argument("--collision-format", choices=["auto", "scups", "splups"], default="auto")
    ap.add_argument(
        "--temperature",
        default="100,158.5,251.2,398.1,631.0",
        help="Comma-separated temperature grid in K for collision-strength evaluation.",
    )
    ap.add_argument("--atomneb-compatible", action="store_true",
                    help="Prepend AtomNeb-style pseudo-row to Omij output.")
    ap.add_argument("--list-ions", action="store_true")
    args = ap.parse_args(argv)

    if args.list_ions:
        for atom, stage in available_ions(args.chianti_root):
            print(f"{atom}_{stage}")
        return 0

    if not args.atom or not args.ion:
        ap.error("--atom and --ion are required unless --list-ions is used")

    T = np.array([float(x) for x in args.temperature.split(",") if x.strip()], dtype=float)

    elj = read_elj(args.chianti_root, args.atom, args.ion, level_num=args.level_num)
    aij = read_aij(args.chianti_root, args.atom, args.ion, level_num=args.level_num)
    omij = read_omij(
        args.chianti_root,
        args.atom,
        args.ion,
        level_num=args.level_num,
        temperature=T,
        collision_format=args.collision_format,
        atomneb_compatible=args.atomneb_compatible,
    )

    print(f"Levels: {len(elj['level'])} from {elj['file']}")
    print(f"A-values: {len(aij['a_value'])} from {aij['file']}")
    print(f"Collision transitions: {len(omij['level1'])} from {omij['file']} [{omij['collision_format']}]")
    print("First J values:", elj["j_v"][:10])
    print("First Ej values [cm^-1]:", elj["ej"][:10])
    if len(omij["strength"]):
        print("First strength row:", omij["strength"][0])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
