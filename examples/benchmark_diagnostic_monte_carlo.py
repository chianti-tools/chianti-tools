#!/usr/bin/env python3
"""Benchmark Monte Carlo diagnostic backends.

This example compares line-flux-level Monte Carlo uncertainty propagation using

    error_method="mc", diag_solver="equib"
    error_method="mc", diag_solver="cpp_fast"
    error_method="mc", diag_solver="f90_fast"

The same random seed is used for each backend so the sampled line ratios are
comparable.  The compiled backends are skipped when their optional shared
libraries are not available.
"""

from __future__ import annotations

import argparse
import time
from dataclasses import dataclass

import chianti_tools as ct


@dataclass
class Backend:
    label: str
    solver: str
    available: bool = True
    reason: str = ""


def _backend_status() -> list[Backend]:
    backends = [Backend("Python equib", "equib", True, "")]
    try:
        from chianti_tools import cpp_backend
        ok = cpp_backend.is_available()
        reason = "" if ok else "libctpop.so not available"
        backends.append(Backend("C++ cpp_fast", "cpp_fast", ok, reason))
    except Exception as exc:  # pragma: no cover - environment dependent
        backends.append(Backend("C++ cpp_fast", "cpp_fast", False, str(exc)))
    try:
        from chianti_tools import f90_backend
        ok = f90_backend.is_available()
        reason = "" if ok else "libctpop_f90.so not available"
        backends.append(Backend("Fortran f90_fast", "f90_fast", ok, reason))
    except Exception as exc:  # pragma: no cover - environment dependent
        backends.append(Backend("Fortran f90_fast", "f90_fast", False, str(exc)))
    return backends


def _time_call(func):
    t0 = time.perf_counter()
    result = func()
    return result, time.perf_counter() - t0


def _print_result(label: str, result, elapsed: float) -> None:
    print(
        f"{label:<22} value={result.value:11.4g} "
        f"-err={result.err_minus:9.4g} +err={result.err_plus:9.4g} "
        f"time={elapsed:9.4f} s"
    )


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--nsample", type=int, default=1000, help="Monte Carlo sample count")
    parser.add_argument("--repeat", type=int, default=1, help="Number of repeated benchmark runs")
    parser.add_argument("--level-num", type=int, default=5, help="Number of levels to use")
    parser.add_argument("--seed", type=int, default=12345, help="Base random seed")
    parser.add_argument("--sample-distribution", default="normal", choices=["normal", "uniform"], help="Line-flux MC distribution, default: normal")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent, default: 68")
    parser.add_argument(
        "--keep-samples",
        action="store_true",
        help="Keep MC samples in DiagnosticResult objects; default discards samples for timing",
    )
    args = parser.parse_args()

    backends = _backend_status()

    print("Benchmarking Monte Carlo diagnostic backends")
    print("--------------------------------------------")
    print(f"nsample   : {args.nsample}")
    print(f"repeat    : {args.repeat}")
    print(f"level_num : {args.level_num}")
    print(f"distribution: {args.sample_distribution}")
    print(f"ci        : {args.ci:g}%")
    print()
    for b in backends:
        status = "available" if b.available else f"skipped ({b.reason})"
        print(f"{b.label:<22}: {status}")
    print()

    for run in range(args.repeat):
        print(f"Run {run + 1}")
        for b in backends:
            if not b.available:
                continue
            seed = args.seed + run
            try:
                te, te_dt = _time_call(lambda b=b, seed=seed: ct.calc_temperature(
                    "o_iii",
                    density=1800.0,
                    wave_ratio="4363/(4959+5007)",
                    line_fluxes={
                        "4363": (15.2, 0.8),
                        "4959": (430.0, 10.0),
                        "5007": (1280.0, 25.0),
                    },
                    error_method="mc",
                    nsample=args.nsample,
                    sample_distribution=args.sample_distribution,
                    ci=args.ci,
                    random_seed=seed,
                    keep_samples=args.keep_samples,
                    diag_solver=b.solver,
                    level_num=args.level_num,
                ))
                _print_result(f"O III Te {b.solver}", te, te_dt)
            except Exception as exc:
                print(f"O III Te {b.solver:<12} failed: {exc}")

        for b in backends:
            if not b.available:
                continue
            seed = args.seed + 100000 + run
            try:
                ne, ne_dt = _time_call(lambda b=b, seed=seed: ct.calc_density(
                    "s_ii",
                    temperature=12000.0,
                    wave_ratio="6731/6716",
                    line_fluxes={
                        "6731": (85.0, 5.0),
                        "6716": (64.0, 4.0),
                    },
                    error_method="mc",
                    nsample=args.nsample,
                    sample_distribution=args.sample_distribution,
                    ci=args.ci,
                    random_seed=seed,
                    keep_samples=args.keep_samples,
                    diag_solver=b.solver,
                    level_num=args.level_num,
                ))
                _print_result(f"S II Ne {b.solver}", ne, ne_dt)
            except Exception as exc:
                print(f"S II Ne {b.solver:<12} failed: {exc}")
        print()

    print("Use diag_solver='equib' for the pure-Python Monte Carlo reference path.")
    print("Use diag_solver='cpp_fast' or 'f90_fast' for optional compiled MC backends.")
    print("The MC sampler perturbs individual line fluxes before constructing ratios.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
