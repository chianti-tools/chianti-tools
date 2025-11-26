#!/usr/bin/env python3
"""Plot oxygen CIE ion fractions for method="chianti" and method="fit".

Examples
--------
python examples/o_cie_ion_fractions_plot.py
python examples/o_cie_ion_fractions_plot.py --root /path/to/chianti
python examples/o_cie_ion_fractions_plot.py \
    --out-png oxygen_cie_ion_fractions.png \
    --out-eps oxygen_cie_ion_fractions.eps
"""

from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import numpy as np

from chianti_tools import cie


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Plot oxygen CIE ion fractions for CHIANTI and fit-based methods."
    )
    parser.add_argument(
        "--root",
        default=None,
        help=(
            "Optional CHIANTI root containing ioneq/chianti.ioneq for "
            "method='chianti'. If omitted, chianti-tools uses its configured "
            "default CHIANTI root."
        ),
    )
    parser.add_argument(
        "--atomic-path",
        default=None,
        help="Optional path to the project atomic/ folder for method='fit'.",
    )
    parser.add_argument(
        "--out-png",
        default="oxygen_cie_ion_fractions.png",
        help="Output PNG filename.",
    )
    parser.add_argument(
        "--out-eps",
        default="oxygen_cie_ion_fractions.eps",
        help="Output EPS filename.",
    )
    parser.add_argument(
        "--logT-min",
        type=float,
        default=4.0,
        help="Minimum log10(Te/K). Default: 4.0",
    )
    parser.add_argument(
        "--logT-max",
        type=float,
        default=9.0,
        help="Maximum log10(Te/K). Default: 9.0",
    )
    parser.add_argument(
        "--nT",
        type=int,
        default=201,
        help="Number of temperature grid points. Default: 201",
    )
    args = parser.parse_args()

    logt = np.linspace(args.logT_min, args.logT_max, args.nT)
    temperature = 10.0 ** logt
    ion_labels = ["O I", "O II", "O III", "O IV", "O V", "O VI", "O VII", "O VIII", "O IX"]

    fig, axes = plt.subplots(2, 1, figsize=(8.0, 10.0), sharex=True)

    for stage, label in enumerate(ion_labels, start=1):
        frac = cie.calc_ion_fraction(
            label,
            logt,
            root=args.root,
            log_temperature=True,
            method="chianti",
        )
        axes[0].plot(temperature, frac, label=label)

    axes[0].set_xscale("log")
    axes[0].set_ylabel("Ion fraction")
    axes[0].set_title('Oxygen CIE ion fractions: method="chianti"')
    axes[0].set_ylim(-0.02, 1.02)
    axes[0].grid(True)
    axes[0].legend(loc="best", ncol=3, fontsize=8)

    for stage, label in enumerate(ion_labels, start=1):
        frac = cie.calc_ion_fraction(
            label,
            logt,
            atomic_path=args.atomic_path,
            log_temperature=True,
            method="fit",
        )
        axes[1].plot(temperature, frac, label=label)

    axes[1].set_xscale("log")
    axes[1].set_xlabel("Electron temperature [K]")
    axes[1].set_ylabel("Ion fraction")
    axes[1].set_title('Oxygen CIE ion fractions: method="fit"')
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].grid(True)
    axes[1].legend(loc="best", ncol=3, fontsize=8)

    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    fig.savefig(args.out_eps)

    print("Oxygen CIE ion-fraction plot")
    print("----------------------------")
    print(f"root        : {args.root if args.root is not None else '(configured default CHIANTI root)'}")
    print(f"atomic-path : {args.atomic_path if args.atomic_path is not None else '(default bundled atomic/)'}")
    print(f"logT range  : {args.logT_min:g} -- {args.logT_max:g}")
    print(f"nT          : {args.nT}")
    print(f"wrote       : {args.out_png}")
    print(f"wrote       : {args.out_eps}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
