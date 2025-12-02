#!/usr/bin/env python3
"""Plot one-zone oxygen PIE ion fractions versus ionization parameter.

Examples
--------
python examples/o_pie_ion_fractions_plot.py
python examples/o_pie_ion_fractions_plot.py --atomic-data-root /path/to/atomic
python examples/o_pie_ion_fractions_plot.py \
    --out-png oxygen_pie_ion_fractions.png \
    --out-eps oxygen_pie_ion_fractions.eps
"""

from __future__ import annotations

import argparse

import matplotlib.pyplot as plt
import numpy as np

from chianti_tools import pie


ION_LABELS = ["O I", "O II", "O III", "O IV", "O V", "O VI", "O VII", "O VIII", "O IX"]


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Plot oxygen PIE ion fractions versus log ionization parameter."
    )
    parser.add_argument(
        "--atomic-data-root",
        default=None,
        help=(
            "Optional root containing the PIE atomic/ data folders. If omitted, "
            "chianti-tools uses its bundled/source-tree atomic/ directory."
        ),
    )
    parser.add_argument(
        "--out-png",
        default="oxygen_pie_ion_fractions.png",
        help="Output PNG filename.",
    )
    parser.add_argument(
        "--out-eps",
        default="oxygen_pie_ion_fractions.eps",
        help="Output EPS filename.",
    )
    parser.add_argument(
        "--logu-min",
        type=float,
        default=-5.0,
        help="Minimum log10 ionization parameter. Default: -5.0",
    )
    parser.add_argument(
        "--logu-max",
        type=float,
        default=5.0,
        help="Maximum log10 ionization parameter. Default: 5.0",
    )
    parser.add_argument(
        "--logu-step",
        type=float,
        default=0.1,
        help="Step in log10 ionization parameter. Default: 0.1",
    )
    parser.add_argument(
        "--te",
        type=float,
        default=10000.0,
        help="Electron temperature in K. Default: 10000",
    )
    parser.add_argument(
        "--ne",
        type=float,
        default=1000.0,
        help="Electron density in cm^-3. Default: 1000",
    )
    parser.add_argument(
        "--teff",
        type=float,
        default=100000.0,
        help="Blackbody effective temperature in K. Default: 100000",
    )
    parser.add_argument(
        "--solver",
        default="cpp",
        choices=["cpp", "python"],
        help="PIE solver backend. Default: cpp, with package fallback behavior.",
    )
    args = parser.parse_args()

    if args.logu_step <= 0.0:
        raise ValueError("--logu-step must be positive")
    if args.logu_max < args.logu_min:
        raise ValueError("--logu-max must be >= --logu-min")

    # Include the upper endpoint for the default -5...5, step 0.1 grid.
    logu_values = np.arange(args.logu_min, args.logu_max + 0.5 * args.logu_step, args.logu_step)
    series = {label: [] for label in ION_LABELS}

    for logu in logu_values:
        fractions = pie.calc_ion_fractions(
            "O",
            te=args.te,
            ne=args.ne,
            teff=args.teff,
            logu=float(logu),
            atomic_data_root=args.atomic_data_root,
            solver=args.solver,
        )
        for label in ION_LABELS:
            series[label].append(float(fractions.get(label, 0.0)))

    fig, ax = plt.subplots(figsize=(8.0, 5.0))
    for label in ION_LABELS:
        ax.plot(logu_values, series[label], label=label)

    ax.set_xlabel(r"log $U$")
    ax.set_ylabel("Ion fraction")
    ax.set_title('Oxygen PIE ion fractions: te=10000 K, ne=1000 cm$^{-3}$, teff=100000 K')
    ax.set_xlim(args.logu_min, args.logu_max)
    ax.set_ylim(-0.02, 1.02)
    ax.grid(True)
    ax.legend(loc="best", ncol=3, fontsize=8, framealpha=1.0)

    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    fig.savefig(args.out_eps)

    print("Oxygen PIE ion-fraction plot")
    print("----------------------------")
    print(f"atomic-data-root : {args.atomic_data_root if args.atomic_data_root is not None else '(default bundled/source-tree atomic/)'}")
    print(f"te               : {args.te:g} K")
    print(f"ne               : {args.ne:g} cm^-3")
    print(f"teff             : {args.teff:g} K")
    print(f"logU range       : {args.logu_min:g} -- {args.logu_max:g}")
    print(f"logU step        : {args.logu_step:g}")
    print(f"nlogU            : {len(logu_values)}")
    print(f"solver           : {args.solver}")
    print(f"wrote            : {args.out_png}")
    print(f"wrote            : {args.out_eps}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
