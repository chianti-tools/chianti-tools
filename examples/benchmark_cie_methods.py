#!/usr/bin/env python3
"""Compare CHIANTI tabulated CIE fractions with fit-based CIE fractions.

Examples
--------
python examples/benchmark_cie_methods.py "O III"
python examples/benchmark_cie_methods.py "Fe XVII" --logT-min 5 --logT-max 8
python examples/benchmark_cie_methods.py --root /path/to/chianti "O III"
"""

from __future__ import annotations

import argparse
import numpy as np

from chianti_tools import cie


def main() -> int:
    parser = argparse.ArgumentParser(description="Benchmark method='fit' CIE fractions against method='chianti'.")
    parser.add_argument(
        "--root",
        default=None,
        help=(
            "Optional CHIANTI root containing ioneq/chianti.ioneq for "
            "method='chianti'. If omitted, chianti-tools uses its configured "
            "default CHIANTI root."
        ),
    )
    parser.add_argument("--atomic-path", default=None, help="Optional project atomic/ folder")
    parser.add_argument("ion", help="Ion label, e.g. O III or Fe XVII")
    parser.add_argument("--logT-min", type=float, default=4.0)
    parser.add_argument("--logT-max", type=float, default=9.0)
    parser.add_argument("--nT", type=int, default=21)
    args = parser.parse_args()

    logt = np.linspace(args.logT_min, args.logT_max, args.nT)
    f_chianti = cie.calc_ion_fraction(args.ion, logt, root=args.root, log_temperature=True, method="chianti")
    f_fit = cie.calc_ion_fraction(args.ion, logt, atomic_path=args.atomic_path, log_temperature=True, method="fit")

    diff = f_fit - f_chianti
    rms = float(np.sqrt(np.mean(diff * diff)))
    max_abs = float(np.max(np.abs(diff)))

    print("CIE method benchmark")
    print("--------------------")
    print(f"ion          : {args.ion}")
    print(f"logT range   : {args.logT_min:g} -- {args.logT_max:g}")
    print(f"nT           : {args.nT}")
    print(f"root         : {args.root if args.root is not None else '(configured default CHIANTI root)'}")
    print(f"atomic-path  : {args.atomic_path if args.atomic_path is not None else '(default bundled atomic/)'}")
    print(f"RMS fit-chianti : {rms:.6e}")
    print(f"max |diff|      : {max_abs:.6e}")
    print()
    print(f"{'logT':>8} {'chianti':>13} {'fit':>13} {'fit-chianti':>13}")
    for lt, fc, ff in zip(logt, f_chianti, f_fit):
        print(f"{lt:8.3f} {fc:13.6e} {ff:13.6e} {ff-fc:13.6e}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
