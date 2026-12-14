#!/usr/bin/env python3
"""Benchmark Monte Carlo cross Te--ne diagnostics.

This example compares the pure-Python reference path with the optional compiled
C++ and Fortran90 backends for coupled temperature-density diagnostics.
"""

from __future__ import annotations

import argparse
import time

import chianti_tools as ct


def run(label: str, solver: str, nsample: int, level_num: int, repeat: int, sample_distribution: str, ci: float) -> None:
    temp_fluxes = {
        "4363": (15.2, 0.8),
        "4959": (430.0, 10.0),
        "5007": (1280.0, 25.0),
    }
    dens_fluxes = {
        "6731": (85.0, 5.0),
        "6716": (64.0, 4.0),
    }
    for i in range(repeat):
        t0 = time.perf_counter()
        try:
            Te, ne = ct.calc_cross_temden(
                temp_ion="o_iii",
                temp_wave_ratio="4363/(4959+5007)",
                temp_line_fluxes=temp_fluxes,
                dens_ion="s_ii",
                dens_wave_ratio="6731/6716",
                dens_line_fluxes=dens_fluxes,
                temperature_init=12000.0,
                density_init=2000.0,
                temp_level_num=level_num,
                dens_level_num=level_num,
                error_method="mc",
                nsample=nsample,
                sample_distribution=sample_distribution,
                ci=ci,
                random_seed=12345,
                keep_samples=False,
                diag_solver=solver,
                max_iter=8,
            )
            dt = time.perf_counter() - t0
            print(
                f"{label:<18} run={i + 1:<2d} "
                f"Te={Te.value:10.4g} -{Te.err_minus:8.4g} +{Te.err_plus:8.4g} "
                f"Ne={ne.value:10.4g} -{ne.err_minus:8.4g} +{ne.err_plus:8.4g} "
                f"time={dt:9.4f} s"
            )
        except Exception as exc:
            dt = time.perf_counter() - t0
            print(f"{label:<18} unavailable after {dt:.4f} s: {exc}")
            break


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nsample", type=int, default=300)
    parser.add_argument("--repeat", type=int, default=1)
    parser.add_argument("--level-num", type=int, default=5)
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"])
    parser.add_argument("--ci", type=float, default=68.0)
    args = parser.parse_args()

    print("Benchmarking cross Te--ne Monte Carlo diagnostic backends")
    print("-------------------------------------------------------")
    print(f"nsample   : {args.nsample}")
    print(f"repeat    : {args.repeat}")
    print(f"level_num : {args.level_num}")
    print(f"distribution: {args.sample_distribution}")
    print(f"ci        : {args.ci:g}%")
    print()
    run("Python equib", "equib", args.nsample, args.level_num, args.repeat, args.sample_distribution, args.ci)
    run("C++ cpp_fast", "cpp_fast", args.nsample, args.level_num, args.repeat, args.sample_distribution, args.ci)
    run("Fortran f90_fast", "f90_fast", args.nsample, args.level_num, args.repeat, args.sample_distribution, args.ci)
    print()
    print("For production MC cross diagnostics, diag_solver='cpp_fast' is recommended.")
    print("Use diag_solver='equib' as the pure-Python reference/debug path.")


if __name__ == "__main__":
    main()
