#!/usr/bin/env python3
"""Line-flux-level Monte Carlo diagnostic example.

This example demonstrates the MC API where calc_temperature() and
calc_density() accept individual line fluxes with uncertainties, draw the line
fluxes, form each diagnostic ratio internally, and return a DiagnosticResult.
For production MC runs the default diagnostic solver is ``cpp_fast``; use
``diag_solver="equib"`` explicitly for the pure-Python reference path.  The
general MC defaults are ``sample_distribution="normal"`` and ``ci=68``.
"""

from __future__ import annotations

import chianti_tools as ct


def main() -> None:
    nsample = 1000

    try:
        te_dist = ct.calc_temperature(
            "o_iii",
            density=1800.0,
            wave_ratio="4363/(4959+5007)",
            line_fluxes={
                "4363": (15.2, 0.8),
                "4959": (430.0, 10.0),
                "5007": (1280.0, 25.0),
            },
            error_method="mc",
            nsample=nsample,
            sample_distribution="normal",
            ci=68,
            random_seed=123,
            diag_solver="cpp_fast",
            level_num=5,
        )
    except Exception as exc:
        print("O III data are not available or the diagnostic failed:", exc)
        print("Install CHIANTI data with ct.download_chianti('latest') or set ct.set_root(...).")
        return

    try:
        ne_dist = ct.calc_density(
            "s_ii",
            temperature=te_dist,
            wave_ratio="6731/6716",
            line_fluxes={
                "6731": (85.0, 5.0),
                "6716": (64.0, 4.0),
            },
            error_method="mc",
            nsample=nsample,
            sample_distribution="normal",
            ci=68,
            random_seed=456,
            level_num=5,
        )
    except Exception as exc:
        print("S II data are not available or the diagnostic failed:", exc)
        print("Install CHIANTI data with ct.download_chianti('latest') or set ct.set_root(...).")
        return

    print("O III Te:", te_dist)
    print("  nominal ratio:", te_dist.ratio)
    print("  samples kept :", te_dist.samples is not None)
    print("S II Ne:", ne_dist)
    print("  nominal ratio:", ne_dist.ratio)
    print("  Te propagated:", te_dist.samples is not None)


if __name__ == "__main__":
    main()
