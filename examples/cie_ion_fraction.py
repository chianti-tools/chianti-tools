#!/usr/bin/env python3
"""Read CHIANTI CIE ion fractions from ioneq/chianti.ioneq.

Examples
--------
python examples/cie_ion_fraction.py "O III" 1e5
python examples/cie_ion_fraction.py "o_iii" 5.5 --log-temperature
python examples/cie_ion_fraction.py --root /path/to/chianti "Fe XVII" 1e6
python examples/cie_ion_fraction.py --method fit "O III" 1e5
"""

from __future__ import annotations

import argparse

import chianti_tools as ct
from chianti_tools import cie


def main() -> int:
    parser = argparse.ArgumentParser(description="Interpolate CHIANTI CIE ion fractions from ioneq/chianti.ioneq")
    parser.add_argument("ion", help="Ion label, e.g. 'O III', 'o_iii', or 'Fe XVII'")
    parser.add_argument("temperature", type=float, help="Electron temperature in K, or log10(Te/K) with --log-temperature")
    parser.add_argument("--root", default=None, help="CHIANTI root containing ioneq/chianti.ioneq")
    parser.add_argument("--path", default=None, help="Direct path to chianti.ioneq for method=chianti")
    parser.add_argument("--atomic-path", default=None, help="Path to project atomic/ folder for method=fit")
    parser.add_argument("--method", default="chianti", choices=["chianti", "fit", "analytic"], help="CIE method, default: chianti")
    parser.add_argument("--log-temperature", action="store_true", help="Interpret temperature argument as log10(Te/K)")
    parser.add_argument("--no-clip", action="store_true", help="Return NaN outside the tabulated temperature range")
    args = parser.parse_args()

    info = cie.calc_ion_fraction(
        args.ion,
        args.temperature,
        root=args.root,
        path=args.path,
        atomic_path=args.atomic_path,
        method=args.method,
        log_temperature=args.log_temperature,
        clip=not args.no_clip,
        return_info=True,
    )

    print("CHIANTI CIE ion fraction")
    print("------------------------")
    print(f"ion          : {info['ion']}")
    print(f"Z            : {info['z']}")
    print(f"stage        : {info['stage']}")
    print(f"logT         : {info['log_temperature']:.5g}")
    print(f"method       : {info.get('method', args.method)}")
    print(f"fraction     : {info['fraction']:.6e}")
    print(f"source       : {info['path']}")
    if "log_temperature_range" in info:
        print(f"logT range   : {info['log_temperature_range'][0]:.2f} -- {info['log_temperature_range'][1]:.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
