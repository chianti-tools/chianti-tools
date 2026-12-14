#!/usr/bin/env python3
"""Benchmark Monte Carlo CEL abundance backends.

Build optional compiled backends first with:

    cd src/chianti_tools/cpp && make
    cd src/chianti_tools/f90 && make

Then run this example from the source tree:

    PYTHONPATH=src python examples/benchmark_abundance_monte_carlo_solvers.py

This benchmark compares ``ct.calc_abundance(..., error_method="mc")`` with
several ``pop_solver`` choices.  ``cpp`` and ``f90`` call scalar compiled
abundance backends inside the Python MC loop.  ``cpp_fast`` and ``f90_fast``
call the dedicated compiled MC-loop symbols ``ct_solve_abundance_mc`` and
``ct_f90_solve_abundance_mc``.
"""

from __future__ import annotations

import argparse
import time
from dataclasses import dataclass
from typing import Any

import numpy as np

import chianti_tools as ct
from chianti_tools import cpp_backend, f90_backend


@dataclass
class Backend:
    label: str
    solver: str
    available: bool = True
    reason: str = ""


def _backend_status(requested: list[str]) -> list[Backend]:
    out: list[Backend] = []
    cpp_status = cpp_backend.backend_status()
    f90_status = f90_backend.backend_status()
    cpp_ok = bool(cpp_status.get("usable"))
    f90_ok = bool(f90_status.get("usable"))
    cpp_reason = str(cpp_status.get("error") or "libctcel.so not usable")
    f90_reason = str(f90_status.get("error") or "libctcel_f90.so not usable")
    for solver in requested:
        s = solver.lower()
        if s == "numpy":
            out.append(Backend("NumPy", "numpy", True, ""))
        elif s == "cpp":
            out.append(Backend("C++ scalar", "cpp", cpp_ok, cpp_reason if not cpp_ok else ""))
        elif s == "f90":
            out.append(Backend("Fortran scalar", "f90", f90_ok, f90_reason if not f90_ok else ""))
        elif s == "cpp_fast":
            out.append(Backend("C++ cpp_fast", "cpp_fast", cpp_ok, cpp_reason if not cpp_ok else ""))
        elif s == "f90_fast":
            out.append(Backend("Fortran f90_fast", "f90_fast", f90_ok, f90_reason if not f90_ok else ""))
        elif s == "auto":
            out.append(Backend("auto", "auto", True, ""))
        else:
            out.append(Backend(solver, solver, False, "unknown pop_solver"))
    return out


def _time_call(func) -> tuple[Any, float]:
    t0 = time.perf_counter()
    result = func()
    return result, time.perf_counter() - t0


def _sample_count(result: Any) -> int:
    samples = getattr(result, "samples", None)
    if samples is None:
        return 0
    try:
        return int(len(samples))
    except Exception:
        return 0


def _print_result(label: str, solver: str, result: Any, elapsed: float) -> None:
    print(
        f"{label:<18} {solver:<10} "
        f"value={result.value:13.6e} "
        f"-err={result.err_minus:10.3e} +err={result.err_plus:10.3e} "
        f"samples={_sample_count(result):7d} "
        f"time={elapsed:9.4f} s"
    )


def _compare(label: str, ref: Any, other: Any, rtol: float, atol: float) -> bool:
    dv = abs(float(ref.value) - float(other.value))
    rel = dv / abs(float(ref.value)) if float(ref.value) != 0 else dv
    ok_value = bool(np.isclose(float(ref.value), float(other.value), rtol=rtol, atol=atol))
    print(f"|numpy-{label}| value = {dv:.3e}  rel={rel:.3e}  ok={ok_value}")

    ref_samp = getattr(ref, "samples", None)
    oth_samp = getattr(other, "samples", None)
    if ref_samp is not None and oth_samp is not None:
        ref_arr = np.asarray(ref_samp, dtype=float)
        oth_arr = np.asarray(oth_samp, dtype=float)
        if ref_arr.shape == oth_arr.shape and ref_arr.size > 0:
            max_abs = float(np.nanmax(np.abs(ref_arr - oth_arr)))
            scale = max(float(np.nanmax(np.abs(ref_arr))), 1.0e-300)
            max_rel = max_abs / scale
            ok_samples = bool(max_abs <= max(atol, rtol * scale))
            print(f"|numpy-{label}| samples max_abs={max_abs:.3e}  max_rel={max_rel:.3e}  ok={ok_samples}")
            return ok_value and ok_samples
    return ok_value


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ion", default="o_iii", help="CHIANTI ion name, e.g. o_iii")
    parser.add_argument("--wave", type=float, default=5007.0, help="CEL wavelength to match in Angstrom")
    parser.add_argument("--temperature", type=float, default=10000.0, help="Nominal electron temperature in K")
    parser.add_argument("--temperature-err", type=float, default=200.0, help="1-sigma or half-width uncertainty on temperature")
    parser.add_argument("--density", type=float, default=1000.0, help="Nominal electron density in cm^-3")
    parser.add_argument("--density-err", type=float, default=100.0, help="1-sigma or half-width uncertainty on density")
    parser.add_argument("--line-flux", type=float, default=1200.0, help="Nominal CEL line intensity/flux")
    parser.add_argument("--line-flux-err", type=float, default=30.0, help="1-sigma or half-width uncertainty on CEL line flux")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="Nominal Hbeta intensity/flux")
    parser.add_argument("--hbeta-flux-err", type=float, default=2.0, help="1-sigma or half-width uncertainty on Hbeta flux")
    parser.add_argument("--level-num", type=int, default=5, help="Number of atomic levels to use")
    parser.add_argument("--nsample", type=int, default=1000, help="Monte Carlo sample count")
    parser.add_argument("--repeat", type=int, default=1, help="Number of repeated benchmark runs")
    parser.add_argument("--seed", type=int, default=12345, help="Base random seed")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="MC sampling distribution")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent")
    parser.add_argument(
        "--solvers",
        nargs="+",
        default=["numpy", "cpp", "f90", "cpp_fast", "f90_fast"],
        help="pop_solver values to benchmark; default: numpy cpp f90 cpp_fast f90_fast",
    )
    parser.add_argument(
        "--summary-only",
        action="store_true",
        help="Do not keep abundance samples; tests the production summary-only path where available",
    )
    parser.add_argument("--rtol", type=float, default=1.0e-10, help="Relative tolerance for backend comparisons")
    parser.add_argument("--atol", type=float, default=1.0e-18, help="Absolute tolerance for backend comparisons")
    args = parser.parse_args()

    backends = _backend_status(args.solvers)

    print("Benchmarking Monte Carlo CEL abundance pop_solvers")
    print("---------------------------------------------------")
    print(f"ion                : {args.ion}")
    print(f"wave               : {args.wave:g} A")
    print(f"temperature        : {args.temperature:g} +/- {args.temperature_err:g} K")
    print(f"density            : {args.density:g} +/- {args.density_err:g} cm^-3")
    print(f"line_flux          : {args.line_flux:g} +/- {args.line_flux_err:g}")
    print(f"hbeta_flux         : {args.hbeta_flux:g} +/- {args.hbeta_flux_err:g}")
    print(f"level_num          : {args.level_num}")
    print(f"nsample            : {args.nsample}")
    print(f"repeat             : {args.repeat}")
    print(f"distribution       : {args.sample_distribution}")
    print(f"ci                 : {args.ci:g}%")
    print(f"keep_samples       : {not args.summary_only}")
    cpp_status = cpp_backend.backend_status()
    f90_status = f90_backend.backend_status()
    print(f"cpp backend        : usable={cpp_status.get('usable')} path={cpp_status.get('path')} error={cpp_status.get('error')}")
    print(f"f90 backend        : usable={f90_status.get('usable')} path={f90_status.get('path')} error={f90_status.get('error')}")
    print()
    for b in backends:
        status = "available" if b.available else f"skipped ({b.reason})"
        print(f"{b.label:<18}: {status}")
    print()

    results: dict[str, tuple[Any, float]] = {}
    failed = False

    for run in range(args.repeat):
        if args.repeat > 1:
            print(f"Run {run + 1}")
        for b in backends:
            if not b.available:
                continue
            seed = args.seed + run
            try:
                result, elapsed = _time_call(lambda b=b, seed=seed: ct.calc_abundance(
                    args.ion,
                    temperature=(args.temperature, args.temperature_err),
                    density=(args.density, args.density_err),
                    wave=args.wave,
                    line_flux=(args.line_flux, args.line_flux_err),
                    hbeta_flux=(args.hbeta_flux, args.hbeta_flux_err),
                    error_method="mc",
                    nsample=args.nsample,
                    sample_distribution=args.sample_distribution,
                    ci=args.ci,
                    random_seed=seed,
                    keep_samples=(not args.summary_only),
                    level_num=args.level_num,
                    pop_solver=b.solver,
                ))
                _print_result(b.label, b.solver, result, elapsed)
                if run == 0:
                    results[b.solver] = (result, elapsed)
            except Exception as exc:
                print(f"{b.label:<18} {b.solver:<10} failed: {exc}")
                failed = True
        print()

    ref_pair = results.get("numpy")
    if ref_pair is not None:
        ref, ref_time = ref_pair
        print("Comparison against numpy")
        print("------------------------")
        for solver, (result, elapsed) in results.items():
            if solver == "numpy":
                continue
            ok = _compare(solver, ref, result, args.rtol, args.atol)
            speedup = ref_time / elapsed if elapsed > 0 else float("inf")
            print(f"{solver} speedup = {speedup:.2f}x")
            failed = failed or not ok
    print()
    print("Notes")
    print("-----")
    print("* Abundance calculations use pop_solver, not diag_solver.")
    print("* pop_solver='cpp' and 'f90' are scalar compiled abundance backends.")
    print("* pop_solver='cpp_fast' and 'f90_fast' use dedicated compiled MC-loop backends.")
    print("* pop_solver='cpp' and 'f90' call scalar compiled abundance backends inside the Python MC loop.")
    print("* By default, samples are kept for validation and sample-array comparisons. Use --summary-only to test production no-sample-return timing.")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
