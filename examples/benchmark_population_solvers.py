#!/usr/bin/env python3
"""Benchmark NumPy and optional C++ population backends.

Build the optional C++ backend first with:

    cd src/chianti_tools/cpp
    ./build_lib.sh

Then run this example from the source tree:

    PYTHONPATH=src python examples/benchmark_population_solvers.py
"""

from __future__ import annotations

import argparse
import time

import numpy as np

import chianti_tools as ct
from chianti_tools import cpp_backend


def time_call(label, func, repeat: int = 5):
    values = []
    t0 = time.perf_counter()
    last = None
    for _ in range(repeat):
        last = func()
        values.append(last)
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

    if cpp_backend.find_library_path() is None:
        print("\nC++ backend library not found.")
        print("Build it with: cd src/chianti_tools/cpp && ./build_lib.sh")
        print("pop_solver='auto' will fall back to NumPy until the library exists.")
        return 0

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
        return 1

    max_diff = float(np.max(np.abs(np.asarray(np_pop) - np.asarray(cpp_pop))))
    speedup = np_time / cpp_time if cpp_time > 0 else float("inf")
    print()
    print(f"max |numpy-cpp| = {max_diff:.3e}")
    print(f"speedup         = {speedup:.2f}x")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
