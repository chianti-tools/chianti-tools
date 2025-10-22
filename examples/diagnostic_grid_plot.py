"""Plot simple CEL diagnostic-ratio grids.

This optional example uses Matplotlib to make PyNeb-style contour plots for two
common nebular diagnostics:

* log10([O III] 4363 / (5007 + 4959)), mostly temperature-sensitive
* log10([S II] 6731 / 6716), mostly density-sensitive

The x-axis is log10(ne) and the y-axis is Te, matching the usual PyNeb
``EmisGrid.plotContours`` diagnostic-diagram style.  The example relies on the
saved/default chianti-tools data paths.  Uncomment and edit the following line
only if you want to override the CHIANTI path:

    # ct.set_root("../chianti")

Run from the package root with::

    python examples/diagnostic_grid_plot.py

It writes ``diagnostic_grid_plot.png``, ``diagnostic_grid_plot.eps``,
``diagnostic_grid_overlay.png``, and ``diagnostic_grid_overlay.eps`` in the current working directory.
"""

from __future__ import annotations

import numpy as np

import chianti_tools as ct

# Optional local data-root override. Leave commented to use saved/default paths.
# ct.set_root("../chianti")


def _safe_log10(values: np.ndarray) -> np.ma.MaskedArray:
    """Return log10(values), masking non-finite and non-positive entries."""
    arr = np.asarray(values, dtype=float)
    masked = np.ma.masked_where((arr <= 0.0) | ~np.isfinite(arr), arr)
    return np.ma.log10(masked)


def main() -> None:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:  # pragma: no cover - optional example dependency
        raise SystemExit(
            "This example requires matplotlib. Install it with, for example, "
            "`pip install matplotlib` or `pip install chianti-tools[plot]`."
        ) from exc

    temperatures = np.linspace(6000.0, 20000.0, 90)
    densities = np.logspace(1.0, 6.0, 100)
    log_densities = np.log10(densities)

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

    logden_grid, temp_grid = np.meshgrid(log_densities, temperatures, indexing="xy")
    log_o3_ratio = _safe_log10(o3_ratio)
    log_s2_ratio = _safe_log10(s2_ratio)

    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.5), constrained_layout=True)

    # These log10 levels are chosen to show the typical nebular range clearly.
    o3_levels = np.array([-3.0, -2.9, -2.8, -2.7, -2.6, -2.5,
                          -2.4, -2.3, -2.2, -2.1, -2.0, -1.8,
                          -1.6, -1.4, -1.2, -1.1])
    cs0 = axes[0].contour(logden_grid, temp_grid, log_o3_ratio, levels=o3_levels)
    axes[0].clabel(cs0, inline=True, fontsize=8)
    axes[0].set_xlabel(r"log($n_e$) [cm$^{-3}$]")
    axes[0].set_ylabel(r"$T_e$ [K]")
    axes[0].set_title(r"[OIII]: log(F(4363)/(F(5007) + F(4959)))")

    s2_levels = np.linspace(-0.2, 0.35, 12)
    cs1 = axes[1].contour(logden_grid, temp_grid, log_s2_ratio, levels=s2_levels)
    axes[1].clabel(cs1, inline=True, fontsize=8)
    axes[1].set_xlabel(r"log($n_e$) [cm$^{-3}$]")
    axes[1].set_ylabel(r"$T_e$ [K]")
    axes[1].set_title(r"[SII]: log(F(6731) / F(6716))")

    output = "diagnostic_grid_plot.png"
    output_eps = "diagnostic_grid_plot.eps"
    fig.savefig(output, dpi=200)
    fig.savefig(output_eps, format="eps")
    plt.close(fig)
    print(f"Wrote {output}")
    print(f"Wrote {output_eps}")

    # A second, classic diagnostic-diagram view overlays one contour from each
    # diagnostic.  This is useful when the measured ratios are known: the
    # intersection gives the usual cross temperature-density solution.
    measured_o3 = 0.01
    measured_s2 = 1.506
    log_measured_o3 = np.log10(measured_o3)
    log_measured_s2 = np.log10(measured_s2)

    cross_te, cross_ne = ct.calc_cross_temden(
        temp_ion="o_iii",
        temp_ratio=measured_o3,
        temp_wave_ratio="4363/(5007+4959)",
        dens_ion="s_ii",
        dens_ratio=measured_s2,
        dens_wave_ratio="6731/6716",
        temperature_init=10000.0,
        density_init=1000.0,
        temp_level_num=5,
        dens_level_num=5,
    )

    fig2, ax = plt.subplots(figsize=(7.5, 5.0), constrained_layout=True)
    cs_o3 = ax.contour(
        logden_grid,
        temp_grid,
        log_o3_ratio,
        levels=[log_measured_o3],
        colors=["tab:green"],
        linestyles=["-"],
    )
    cs_s2 = ax.contour(
        logden_grid,
        temp_grid,
        log_s2_ratio,
        levels=[log_measured_s2],
        colors=["tab:blue"],
        linestyles=["--"],
    )
    ax.clabel(cs_o3, inline=True, fontsize=9, fmt={log_measured_o3: "[O III] 0.01"})
    ax.clabel(cs_s2, inline=True, fontsize=9, fmt={log_measured_s2: "[S II] 1.506"})
    ax.plot(np.log10(cross_ne), cross_te, "ko", ms=4)
    ax.annotate(
        f"$T_e={cross_te:.0f}$ K\n$n_e={cross_ne:.0f}$ cm$^{{-3}}$",
        xy=(np.log10(cross_ne), cross_te),
        xytext=(0.05, 0.05),
        textcoords="axes fraction",
        fontsize=9,
        bbox={"boxstyle": "round", "fc": "white", "alpha": 1.0},
    )
    ax.set_xlim(log_densities.min(), log_densities.max())
    ax.set_ylim(temperatures.min(), temperatures.max())
    ax.set_xlabel(r"log($n_e$) [cm$^{-3}$]")
    ax.set_ylabel(r"$T_e$ [K]")
    ax.set_title(r"Cross diagnostic: [O III] 4363/(5007+4959) and [S II] 6731/6716")

    overlay_output = "diagnostic_grid_overlay.png"
    overlay_output_eps = "diagnostic_grid_overlay.eps"
    fig2.savefig(overlay_output, dpi=200)
    fig2.savefig(overlay_output_eps, format="eps")
    plt.close(fig2)
    print(f"Wrote {overlay_output}")
    print(f"Wrote {overlay_output_eps}")


if __name__ == "__main__":
    main()
