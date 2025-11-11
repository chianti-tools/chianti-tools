#!/usr/bin/env python3
"""Heavy-element ORL plasma diagnostics with weighted least squares.

This example demonstrates the new first-pass ORL plasma-diagnostic API.  It uses
small illustrative dereddened line intensities on an I(Hbeta)=100 scale.  For
real analyses, replace these values with dereddened C II, N II, or O II ORL
intensities and their 1-sigma uncertainties.

Examples::

    python examples/orl_plasma_diagnostics.py
"""
from __future__ import annotations

import time

import numpy as np

import chianti_tools as ct
from chianti_tools import rc


def _print_result(title: str, result) -> None:
    print(title)
    print("-" * len(title))
    print(f"ion          : {result.ion}")
    print(f"Te           : {result.temperature:.2f} K")
    print(f"ne           : {result.density:.2f} cm^-3")
    print(f"abundance    : {result.abundance:.5e}")
    print(f"chi2         : {result.chi2:.5g}")
    print(f"reduced chi2 : {result.reduced_chi2:.5g}")
    print("lines:")
    for row in result.line_set:
        print(
            f"  {row['wavelength']:8.2f} A  "
            f"obs={row['observed']:10.4g}  model={row['model']:10.4g}  "
            f"resid={row['residual']: .3g}"
        )
    print()


def main() -> int:
    print("Heavy-element ORL plasma diagnostics")
    print("====================================")
    print("Illustrative dereddened ORL intensities are on an I(Hbeta)=100 scale.")
    print()
    try:
        rc.read_h_i_aeff()
    except Exception as exc:
        print("This example requires AtomNeb/rc2atomneb recombination data.")
        print("Set the rc_data path with chianti_tools.rc.set_rc_root(...),")
        print("or run chianti_tools.download_rc() before using the example.")
        print(f"Reason: {exc}")
        return 1

    # C II is currently treated as a temperature diagnostic at a fixed density
    # because the default C II coefficients in chianti-tools are
    # temperature-dependent in this layer.
    t_block = time.perf_counter()
    cii = rc.calc_orl_temperature_diagnostic(
        "c_ii",
        {
            6151.43: (0.028, 0.004),
            6461.95: (0.019, 0.004),
        },
        density=5000.0,
        temperature_grid=np.linspace(500.0, 15000.0, 50),
        min_error_fraction=0.05,
    )
    _print_result("C II temperature-only ORL diagnostic", cii)
    print(f"C II elapsed : {time.perf_counter() - t_block:.3f} s\n")

    # O II and N II can be run over Te-Ne grids.  The example line sets below
    # are illustrative; use object-specific dereddened ORL intensities for
    # science runs.  The default grids are intentionally modest for an example;
    # increase them for final publication-quality fitting.
    t_block = time.perf_counter()
    oii = rc.calc_orl_plasma_diagnostic(
        "o_ii",
        {
            4089.29: (0.060, 0.008),
            4649.13: (0.220, 0.020),
            4661.63: (0.070, 0.010),
        },
        temperature_grid=np.linspace(500.0, 20000.0, 45),
        density_grid=np.logspace(2.0, 5.0, 35),
        min_error_fraction=0.05,
    )
    _print_result("O II Te-Ne ORL diagnostic", oii)
    print(f"O II elapsed : {time.perf_counter() - t_block:.3f} s\n")

    t_block = time.perf_counter()
    nii = rc.calc_orl_plasma_diagnostic(
        "n_ii",
        {
            5679.56: (0.050, 0.006),
            5666.63: (0.025, 0.005),
            5710.77: (0.014, 0.004),
        },
        temperature_grid=np.linspace(500.0, 20000.0, 45),
        density_grid=np.logspace(2.0, 5.0, 35),
        min_error_fraction=0.05,
    )
    _print_result("N II Te-Ne ORL diagnostic", nii)
    print(f"N II elapsed : {time.perf_counter() - t_block:.3f} s\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
