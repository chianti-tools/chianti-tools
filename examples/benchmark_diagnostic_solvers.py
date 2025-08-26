#!/usr/bin/env python3
"""Benchmark diagnostic/root-solver choices for common CEL diagnostics.

The benchmark compares the historical logarithmic grid solver with the faster
pyEQUIB-style coarse-to-fine solver.  It also tries ``diag_solver='cpp'`` for the older C++ density loop and
``diag_solver='cpp_fast'`` for the newer C++ full diagnostic loops when the
optional C++ shared library has been built.  It also tries ``diag_solver='f90_fast'`` when the optional Fortran90 library is available.
"""

from __future__ import annotations

import argparse
import time

import chianti_tools as ct


def timed(label, func):
    t0 = time.perf_counter()
    try:
        value = func()
    except Exception as exc:
        dt = time.perf_counter() - t0
        print(f"{label:<28} failed after {dt:9.4f} s: {exc}")
        return None, dt
    dt = time.perf_counter() - t0
    print(f"{label:<28} value={value:12.5g}   time={dt:9.4f} s")
    return value, dt


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--repeat", type=int, default=3, help="Number of repetitions for each solver")
    parser.add_argument("--level-num", type=int, default=5, help="Number of levels to use")
    args = parser.parse_args()

    repeat = max(1, int(args.repeat))
    level_num = int(args.level_num)

    print("Benchmarking diagnostic solvers")
    print("--------------------------------")
    print(f"repeat    : {repeat}")
    print(f"level_num : {level_num}")
    print()

    for i in range(repeat):
        print(f"Run {i + 1}")
        timed(
            "O III Te grid",
            lambda: ct.calc_temperature(
                "o_iii",
                line_flux_ratio=0.01,
                density=1000.0,
                wave_ratio="4363/(5007+4959)",
                level_num=level_num,
                diag_solver="grid",
                pop_solver="numpy",
            ),
        )
        timed(
            "O III Te equib",
            lambda: ct.calc_temperature(
                "o_iii",
                line_flux_ratio=0.01,
                density=1000.0,
                wave_ratio="4363/(5007+4959)",
                level_num=level_num,
                diag_solver="equib",
                pop_solver="numpy",
            ),
        )
        timed(
            "O III Te cpp_fast",
            lambda: ct.calc_temperature(
                "o_iii",
                line_flux_ratio=0.01,
                density=1000.0,
                wave_ratio="4363/(5007+4959)",
                level_num=level_num,
                diag_solver="cpp_fast",
                pop_solver="auto",
            ),
        )
        timed(
            "O III Te f90_fast",
            lambda: ct.calc_temperature(
                "o_iii",
                line_flux_ratio=0.01,
                density=1000.0,
                wave_ratio="4363/(5007+4959)",
                level_num=level_num,
                diag_solver="f90_fast",
                pop_solver="auto",
            ),
        )
        timed(
            "S II Ne grid",
            lambda: ct.calc_density(
                "s_ii",
                line_flux_ratio=1.3,
                temperature=10000.0,
                wave_ratio="6731/6716",
                level_num=level_num,
                diag_solver="grid",
                pop_solver="numpy",
            ),
        )
        timed(
            "S II Ne equib",
            lambda: ct.calc_density(
                "s_ii",
                line_flux_ratio=1.3,
                temperature=10000.0,
                wave_ratio="6731/6716",
                level_num=level_num,
                diag_solver="equib",
                pop_solver="numpy",
            ),
        )
        timed(
            "S II Ne cpp",
            lambda: ct.calc_density(
                "s_ii",
                line_flux_ratio=1.3,
                temperature=10000.0,
                wave_ratio="6731/6716",
                level_num=level_num,
                diag_solver="cpp",
                pop_solver="auto",
            ),
        )
        timed(
            "S II Ne cpp_fast",
            lambda: ct.calc_density(
                "s_ii",
                line_flux_ratio=1.3,
                temperature=10000.0,
                wave_ratio="6731/6716",
                level_num=level_num,
                diag_solver="cpp_fast",
                pop_solver="auto",
            ),
        )
        timed(
            "S II Ne f90_fast",
            lambda: ct.calc_density(
                "s_ii",
                line_flux_ratio=1.3,
                temperature=10000.0,
                wave_ratio="6731/6716",
                level_num=level_num,
                diag_solver="f90_fast",
                pop_solver="auto",
            ),
        )
        print()

    print("Use diag_solver='equib' for faster exploratory diagnostics.")
    print("Use diag_solver='grid' for the older robust logarithmic-grid search.")
    print("Use diag_solver='cpp_fast' for the optional C++ full diagnostic loops when libctpop.so is available.")
    print("Use diag_solver='f90_fast' for the optional Fortran90 diagnostic loops when libctpop_f90.so is available.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
