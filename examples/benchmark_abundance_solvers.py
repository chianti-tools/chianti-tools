#!/usr/bin/env python3
"""Benchmark NumPy, C++, and Fortran scalar CEL abundance backends.

Build optional backends first with:

    cd src/chianti_tools/cpp && make
    cd src/chianti_tools/f90 && make

Then run this example from the source tree:

    PYTHONPATH=src python examples/benchmark_abundance_solvers.py

This benchmark exercises the first-stage compiled scalar abundance path added
before dedicated compiled abundance-Monte-Carlo loops.  It compares
``ct.calc_abundance(..., pop_solver="numpy")`` with optional ``cpp`` and ``f90``
backends for one collisionally excited line.
"""

from __future__ import annotations

import argparse
import time
from typing import Any

import numpy as np

import chianti_tools as ct
from chianti_tools import cpp_backend, f90_backend


def time_call(func, repeat: int = 5) -> tuple[Any, float]:
    t0 = time.perf_counter()
    last = None
    for _ in range(repeat):
        last = func()
    dt = time.perf_counter() - t0
    return last, dt / repeat


def _value(result: Any) -> float:
    return float(result["value"] if isinstance(result, dict) else result)


def _j_line(result: Any) -> float:
    if not isinstance(result, dict):
        return float("nan")
    return float(result.get("j_line", np.nan))


def _j_hbeta(result: Any) -> float:
    if not isinstance(result, dict):
        return float("nan")
    return float(result.get("j_hbeta", np.nan))


def print_solver_table(rows: list[tuple[str, Any, float]]) -> None:
    print("Solver results")
    print("--------------")
    print(f"{'solver':<10} {'time/call (s)':>14} {'abundance':>20} {'j_line':>20} {'j_Hbeta':>20}")
    print("-" * 90)
    for label, result, elapsed in rows:
        print(
            f"{label:<10} "
            f"{elapsed:14.5f} "
            f"{_value(result):20.10e} "
            f"{_j_line(result):20.10e} "
            f"{_j_hbeta(result):20.10e}"
        )
    print()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ion", default="o_iii", help="CHIANTI ion name, e.g. o_iii")
    parser.add_argument("--wave", type=float, default=5007.0, help="CEL wavelength to match in Angstrom")
    parser.add_argument("--temperature", type=float, default=10000.0, help="Electron temperature in K")
    parser.add_argument("--density", type=float, default=1000.0, help="Electron density in cm^-3")
    parser.add_argument("--line-flux", type=float, default=1200.0, help="Line intensity/flux")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="Hbeta intensity/flux")
    parser.add_argument("--level-num", type=int, default=5, help="Number of atomic levels to use")
    parser.add_argument("--repeat", type=int, default=10, help="Number of repeated scalar calls")
    parser.add_argument("--rtol", type=float, default=1.0e-10, help="Relative tolerance for backend comparisons")
    parser.add_argument("--atol", type=float, default=1.0e-20, help="Absolute tolerance for backend comparisons")
    args = parser.parse_args()

    print("Benchmarking scalar CEL abundance solvers")
    print("-----------------------------------------")
    print(f"ion        : {args.ion}")
    print(f"wave       : {args.wave:g} A")
    print(f"temperature: {args.temperature:g} K")
    print(f"density    : {args.density:g} cm^-3")
    print(f"line_flux  : {args.line_flux:g}")
    print(f"hbeta_flux : {args.hbeta_flux:g}")
    print(f"level_num  : {args.level_num}")
    print(f"repeat     : {args.repeat}")
    print(f"cpp found  : {cpp_backend.find_library_path()}")
    print(f"f90 found  : {f90_backend.find_library_path()}")
    print()

    def run(solver: str):
        return ct.calc_abundance(
            args.ion,
            temperature=args.temperature,
            density=args.density,
            wave=args.wave,
            line_flux=args.line_flux,
            hbeta_flux=args.hbeta_flux,
            level_num=args.level_num,
            pop_solver=solver,
            return_info=True,
        )

    rows: list[tuple[str, Any, float]] = []
    try:
        np_result, np_time = time_call(lambda: run("numpy"), repeat=args.repeat)
        rows.append(("numpy", np_result, np_time))
    except Exception as exc:
        print(f"Could not run NumPy abundance backend: {exc}")
        print("This example needs CHIANTI data for the selected ion. Configure a data root or run ct.download_chianti(...).")
        return 0

    cpp_result = None
    cpp_time = None
    if cpp_backend.find_library_path() is None:
        print("\nC++ backend library not found.")
        print("Build it with: cd src/chianti_tools/cpp && make")
    else:
        try:
            cpp_result, cpp_time = time_call(lambda: run("cpp"), repeat=args.repeat)
            rows.append(("cpp", cpp_result, cpp_time))
        except Exception as exc:
            print(f"Could not run C++ abundance backend: {exc}")

    f90_result = None
    f90_time = None
    if f90_backend.find_library_path() is None:
        print("\nFortran backend library not found.")
        print("Build it with: cd src/chianti_tools/f90 && make")
    else:
        try:
            f90_result, f90_time = time_call(lambda: run("f90"), repeat=args.repeat)
            rows.append(("f90", f90_result, f90_time))
        except Exception as exc:
            print(f"Could not run Fortran abundance backend: {exc}")

    print()
    print_solver_table(rows)
    print("Reference details")
    print("-----------------")
    print(f"matched levels : {np_result.get('atomic_levels') if isinstance(np_result, dict) else 'n/a'}")
    print(f"numpy abundance: {_value(np_result):.10e}")
    print(f"numpy j_line   : {_j_line(np_result):.10e}")
    print(f"numpy j_Hbeta  : {_j_hbeta(np_result):.10e}")
    print()

    failed = False
    if cpp_result is not None and cpp_time is not None:
        diff = abs(_value(np_result) - _value(cpp_result))
        rel = diff / abs(_value(np_result)) if _value(np_result) != 0 else diff
        jdiff = abs(_j_line(np_result) - _j_line(cpp_result))
        speedup = np_time / cpp_time if cpp_time > 0 else float("inf")
        ok = np.isclose(_value(np_result), _value(cpp_result), rtol=args.rtol, atol=args.atol)
        failed = failed or not bool(ok)
        print(f"|numpy-cpp| abundance = {diff:.3e}  rel={rel:.3e}  ok={ok}")
        print(f"|numpy-cpp| j_line    = {jdiff:.3e}")
        print(f"cpp speedup           = {speedup:.2f}x")
    if f90_result is not None and f90_time is not None:
        diff = abs(_value(np_result) - _value(f90_result))
        rel = diff / abs(_value(np_result)) if _value(np_result) != 0 else diff
        jdiff = abs(_j_line(np_result) - _j_line(f90_result))
        speedup = np_time / f90_time if f90_time > 0 else float("inf")
        ok = np.isclose(_value(np_result), _value(f90_result), rtol=args.rtol, atol=args.atol)
        failed = failed or not bool(ok)
        print(f"|numpy-f90| abundance = {diff:.3e}  rel={rel:.3e}  ok={ok}")
        print(f"|numpy-f90| j_line    = {jdiff:.3e}")
        print(f"f90 speedup           = {speedup:.2f}x")

    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
