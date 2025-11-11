#!/usr/bin/env python3
"""Heavy-element ORL plasma diagnostics with weighted least squares.

This example demonstrates the new first-pass ORL plasma-diagnostic API.  The
C II example uses the IC 1297 D21 line intensities from Danehkar (2021), where
C II 6151.43 and 6461.95 give Te(C II) close to the published value of about
7500 K.  The O II and N II examples are illustrative and are skipped gracefully
if the selected lines are not available in the installed rc_data.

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


def _run_optional(title: str, func):
    """Run an optional diagnostic block without stopping the whole example."""

    t_block = time.perf_counter()
    try:
        result = func()
    except Exception as exc:
        print(title)
        print("-" * len(title))
        print("skipped      : no finite solution for the selected lines/grid")
        print(f"reason       : {exc}")
        print(f"elapsed      : {time.perf_counter() - t_block:.3f} s")
        print()
        return None
    _print_result(title, result)
    print(f"elapsed      : {time.perf_counter() - t_block:.3f} s\n")
    return result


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
    # IC 1297 D21 dereddened intensities from Danehkar (2021), table 4:
    # C II 6151.43: I(lambda)=0.036, percent error ~= 24.8
    # C II 6461.95: I(lambda)=0.081, percent error ~= 24.1
    # Published table 7 value: Te(C II) = 7500 K, -2100/+5800 K.
    _run_optional(
        "C II temperature-only ORL diagnostic",
        lambda: rc.calc_orl_temperature_diagnostic(
            "c_ii",
            {
                6151.43: (0.036, 0.036 * 0.248),
                6461.95: (0.081, 0.081 * 0.241),
            },
            density=5000.0,
            temperature_grid=np.linspace(500.0, 20000.0, 120),
            min_error_fraction=0.05,
        ),
    )

    # O II and N II can be run over Te-Ne grids.  The example line sets below
    # are illustrative; use object-specific dereddened ORL intensities for
    # science runs.  The default grids are intentionally modest for an example;
    # increase them for final publication-quality fitting.
    _run_optional(
        "O II Te-Ne ORL diagnostic",
        lambda: rc.calc_orl_plasma_diagnostic(
            "o_ii",
            {
                4089.29: (0.060, 0.008),
                4649.13: (0.220, 0.020),
                4661.63: (0.070, 0.010),
            },
            temperature_grid=np.linspace(500.0, 20000.0, 45),
            density_grid=np.logspace(2.0, 5.0, 35),
            min_error_fraction=0.05,
        ),
    )

    _run_optional(
        "N II Te-Ne ORL diagnostic",
        lambda: rc.calc_orl_plasma_diagnostic(
            "n_ii",
            {
                5679.56: (0.050, 0.006),
                5666.63: (0.025, 0.005),
                5710.77: (0.014, 0.004),
            },
            temperature_grid=np.linspace(500.0, 20000.0, 45),
            density_grid=np.logspace(2.0, 5.0, 35),
            min_error_fraction=0.05,
        ),
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
