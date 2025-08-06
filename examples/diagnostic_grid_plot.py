"""Plot simple CEL diagnostic-ratio grids.

This optional example uses Matplotlib to make contour plots for two common
nebular diagnostics:

* [O III] 4363 / (5007 + 4959), mostly temperature-sensitive
* [S II] 6731 / 6716, mostly density-sensitive

The example relies on the saved/default chianti-tools data paths.  Uncomment
and edit the following lines only if you want to override those paths:

    # ct.set_root("../chianti")

Run from the package root with::

    python examples/diagnostic_grid_plot.py

It writes ``diagnostic_grid_plot.png`` in the current working directory.
"""

from __future__ import annotations

import numpy as np

import chianti_tools as ct

# Optional local data-root override.  Leave commented to use saved/default paths.
# ct.set_root("../chianti")


def main() -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - optional example dependency
        raise SystemExit(
            "This example requires matplotlib. Install it with, for example, "
            "`pip install matplotlib`."
        ) from exc

    temperatures = np.linspace(6000.0, 20000.0, 80)
    densities = np.logspace(1.0, 6.0, 90)

    o3_ratio = ct.calc_ratio_grid(
        "o_iii",
        temperature=temperatures,
        density=densities,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
    )
    s2_ratio = ct.calc_ratio_grid(
        "s_ii",
        temperature=temperatures,
        density=densities,
        wave_ratio="6731/6716",
        level_num=5,
    )

    temp_grid, dens_grid = np.meshgrid(temperatures, densities, indexing="ij")

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.5), constrained_layout=True)

    cs0 = axes[0].contour(temp_grid, dens_grid, o3_ratio, levels=10)
    axes[0].clabel(cs0, inline=True, fontsize=8)
    axes[0].set_yscale("log")
    axes[0].set_xlabel("Electron temperature Te [K]")
    axes[0].set_ylabel("Electron density ne [cm$^{-3}$]")
    axes[0].set_title("[O III] 4363 / (5007 + 4959)")

    cs1 = axes[1].contour(temp_grid, dens_grid, s2_ratio, levels=10)
    axes[1].clabel(cs1, inline=True, fontsize=8)
    axes[1].set_yscale("log")
    axes[1].set_xlabel("Electron temperature Te [K]")
    axes[1].set_ylabel("Electron density ne [cm$^{-3}$]")
    axes[1].set_title("[S II] 6731 / 6716")

    output = "diagnostic_grid_plot.png"
    fig.savefig(output, dpi=200)
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
