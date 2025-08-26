#!/usr/bin/env python3
"""Benchmark NumPy and optional C++/Fortran population backends.

Build optional backends first with:

    cd src/chianti_tools/cpp && make
    cd src/chianti_tools/f90 && make

Then run this example from the source tree:

    PYTHONPATH=src python examples/benchmark_population_solvers.py
"""

from __future__ import annotations

import argparse
import time

import numpy as np

import chianti_tools as ct
from chianti_tools import cpp_backend, f90_backend


def time_call(label, func, repeat: int = 5):
    t0 = time.perf_counter()
    last = None
    for _ in range(repeat):
        last = func()
    dt = time.perf_counter() - t0
    print(f"{label:<18} time={dt / repeat:9.5f} s  first_pop={float(last[0]):.8f}")
    return last, dt / repeat


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ion", default="o_iii")
    parser.add_argument("--temperature", type=float, default=10000.0)
    parser.add_argument("--density", type=float, default=1000.0)
    parser.add_argument("--level-num", type=int, default=5)
    parser.add_argument("--repeat", type=int, default=10)
    args = parser.parse_args()

    print("Benchmarking population solvers")
    print("-------------------------------")
    print(f"ion        : {args.ion}")
    print(f"temperature: {args.temperature:g} K")
    print(f"density    : {args.density:g} cm^-3")
    print(f"level_num  : {args.level_num}")
    print(f"repeat     : {args.repeat}")
    print(f"cpp found  : {cpp_backend.find_library_path()}")
    print(f"f90 found  : {f90_backend.find_library_path()}")
    print()

    try:
        np_pop, np_time = time_call(
            "numpy",
            lambda: ct.calc_populations(
                args.ion,
                temperature=args.temperature,
                density=args.density,
                level_num=args.level_num,
                pop_solver="numpy",
            ),
            repeat=args.repeat,
        )
    except Exception as exc:
        print(f"Could not run NumPy backend: {exc}")
        print("This example needs CHIANTI data for the selected ion. Configure a data root or run ct.download_chianti(...).")
        return 0

    cpp_pop = None
    cpp_time = None
    if cpp_backend.find_library_path() is None:
        print("\nC++ backend library not found.")
        print("Build it with: cd src/chianti_tools/cpp && make")
    else:
        try:
            cpp_pop, cpp_time = time_call(
                "cpp",
                lambda: ct.calc_populations(
                    args.ion,
                    temperature=args.temperature,
                    density=args.density,
                    level_num=args.level_num,
                    pop_solver="cpp",
                ),
                repeat=args.repeat,
            )
        except Exception as exc:
            print(f"Could not run C++ backend: {exc}")

    f90_pop = None
    f90_time = None
    if f90_backend.find_library_path() is None:
        print("\nFortran backend library not found.")
        print("Build it with: cd src/chianti_tools/f90 && make")
    else:
        try:
            f90_pop, f90_time = time_call(
                "f90",
                lambda: ct.calc_populations(
                    args.ion,
                    temperature=args.temperature,
                    density=args.density,
                    level_num=args.level_num,
                    pop_solver="f90",
                ),
                repeat=args.repeat,
            )
        except Exception as exc:
            print(f"Could not run Fortran backend: {exc}")

    print()
    if cpp_pop is not None and cpp_time is not None:
        max_diff = float(np.max(np.abs(np.asarray(np_pop) - np.asarray(cpp_pop))))
        speedup = np_time / cpp_time if cpp_time > 0 else float("inf")
        print(f"max |numpy-cpp| = {max_diff:.3e}")
        print(f"cpp speedup     = {speedup:.2f}x")
    if f90_pop is not None and f90_time is not None:
        max_diff = float(np.max(np.abs(np.asarray(np_pop) - np.asarray(f90_pop))))
        speedup = np_time / f90_time if f90_time > 0 else float("inf")
        print(f"max |numpy-f90| = {max_diff:.3e}")
        print(f"f90 speedup     = {speedup:.2f}x")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
