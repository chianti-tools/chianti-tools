#!/usr/bin/env python3
"""Plot one-zone oxygen PIE ion fractions versus log U and T_eff.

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


def _inclusive_grid(minimum: float, maximum: float, step: float) -> np.ndarray:
    """Return an inclusive evenly spaced grid using an arange-style step."""
    if step <= 0.0:
        raise ValueError("grid step must be positive")
    if maximum < minimum:
        raise ValueError("grid maximum must be >= grid minimum")
    return np.arange(minimum, maximum + 0.5 * step, step)


def _oxygen_fraction_series(
    grid_values: np.ndarray,
    *,
    varying: str,
    te: float,
    ne: float,
    teff: float,
    logu: float,
    atomic_data_root: str | None,
    solver: str,
) -> dict[str, list[float]]:
    """Evaluate O I--O IX PIE ion fractions over one varying parameter."""
    series = {label: [] for label in ION_LABELS}

    for value in grid_values:
        kwargs = {
            "te": te,
            "ne": ne,
            "teff": teff,
            "logu": logu,
            "atomic_data_root": atomic_data_root,
            "solver": solver,
        }
        kwargs[varying] = float(value)
        fractions = pie.calc_ion_fractions("O", **kwargs)
        for label in ION_LABELS:
            series[label].append(float(fractions.get(label, 0.0)))

    return series


def _plot_series(ax, x_values: np.ndarray, series: dict[str, list[float]]) -> None:
    """Plot all oxygen ion-fraction series on one axis."""
    for label in ION_LABELS:
        ax.plot(x_values, series[label], label=label)
    ax.set_ylabel("Ion fraction")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(True)
    ax.legend(loc="best", ncol=3, fontsize=8, framealpha=1.0)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Plot oxygen PIE ion fractions versus log U and blackbody effective temperature."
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
        default=-6.0,
        help="Minimum log10 ionization parameter for the top panel. Default: -6.0",
    )
    parser.add_argument(
        "--logu-max",
        type=float,
        default=4.0,
        help="Maximum log10 ionization parameter for the top panel. Default: 4.0",
    )
    parser.add_argument(
        "--logu-step",
        type=float,
        default=0.1,
        help="Step in log10 ionization parameter for the top panel. Default: 0.1",
    )
    parser.add_argument(
        "--teff-min",
        type=float,
        default=50000.0,
        help="Minimum blackbody effective temperature for the bottom panel in K. Default: 50000",
    )
    parser.add_argument(
        "--teff-max",
        type=float,
        default=250000.0,
        help="Maximum blackbody effective temperature for the bottom panel in K. Default: 250000",
    )
    parser.add_argument(
        "--teff-step",
        type=float,
        default=20000.0,
        help="Step in blackbody effective temperature for the bottom panel in K. Default: 20000",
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
        help="Fixed blackbody effective temperature for the top logU panel in K. Default: 100000",
    )
    parser.add_argument(
        "--logu",
        type=float,
        default=-3.0,
        help="Fixed log10 ionization parameter for the bottom Teff panel. Default: -3",
    )
    parser.add_argument(
        "--solver",
        default="cpp",
        choices=["cpp", "python"],
        help="PIE solver backend. Default: cpp, with package fallback behavior.",
    )
    args = parser.parse_args()

    logu_values = _inclusive_grid(args.logu_min, args.logu_max, args.logu_step)
    teff_values = _inclusive_grid(args.teff_min, args.teff_max, args.teff_step)

    logu_series = _oxygen_fraction_series(
        logu_values,
        varying="logu",
        te=args.te,
        ne=args.ne,
        teff=args.teff,
        logu=args.logu,
        atomic_data_root=args.atomic_data_root,
        solver=args.solver,
    )
    teff_series = _oxygen_fraction_series(
        teff_values,
        varying="teff",
        te=args.te,
        ne=args.ne,
        teff=args.teff,
        logu=args.logu,
        atomic_data_root=args.atomic_data_root,
        solver=args.solver,
    )

    fig, axes = plt.subplots(2, 1, figsize=(8.0, 8.0), sharey=True)

    _plot_series(axes[0], logu_values, logu_series)
    axes[0].set_xlabel(r"log $U$")
    axes[0].set_xlim(args.logu_min, args.logu_max)
    axes[0].set_title(
        rf"Oxygen PIE ion fractions versus log $U$: "
        rf"$T_e$={args.te:g} K, $n_e$={args.ne:g} cm$^{{-3}}$, "
        rf"$T_{{\rm eff}}$={args.teff:g} K"
    )

    _plot_series(axes[1], teff_values, teff_series)
    axes[1].set_xlabel(r"$T_{\rm eff}$ [K]")
    axes[1].set_xlim(args.teff_min, args.teff_max)
    axes[1].set_title(
        rf"Oxygen PIE ion fractions versus $T_{{\rm eff}}$: "
        rf"$T_e$={args.te:g} K, $n_e$={args.ne:g} cm$^{{-3}}$, "
        rf"log $U$={args.logu:g}"
    )

    fig.tight_layout()
    fig.savefig(args.out_png, dpi=150)
    fig.savefig(args.out_eps)

    print("Oxygen PIE ion-fraction plot")
    print("----------------------------")
    print(f"atomic-data-root : {args.atomic_data_root if args.atomic_data_root is not None else '(default bundled/source-tree atomic/)'}")
    print(f"te               : {args.te:g} K")
    print(f"ne               : {args.ne:g} cm^-3")
    print(f"top teff         : {args.teff:g} K")
    print(f"top logU range   : {args.logu_min:g} -- {args.logu_max:g}")
    print(f"top logU step    : {args.logu_step:g}")
    print(f"nlogU            : {len(logu_values)}")
    print(f"bottom logU      : {args.logu:g}")
    print(f"bottom Teff range: {args.teff_min:g} -- {args.teff_max:g} K")
    print(f"bottom Teff step : {args.teff_step:g} K")
    print(f"nTeff            : {len(teff_values)}")
    print(f"solver           : {args.solver}")
    print(f"wrote            : {args.out_png}")
    print(f"wrote            : {args.out_eps}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
