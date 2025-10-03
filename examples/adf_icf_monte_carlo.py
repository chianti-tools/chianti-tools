#!/usr/bin/env python3
"""Sample-array propagation for ADFs, ICFs, and total abundances.

This example starts from already-derived ionic abundance Monte Carlo samples,
as returned by the CEL and recombination-line abundance examples.  The ADF,
ICF, and total elemental abundance stage is algebraic, so it uses NumPy sample
arrays only; no C++ or Fortran population solver is needed.
"""

from __future__ import annotations

import argparse
import numpy as np

import chianti_tools as ct
from chianti_tools.diagnostics import DiagnosticResult


def _result_from_samples(samples: np.ndarray, ci: float) -> DiagnosticResult:
    lo = 0.5 * (100.0 - ci)
    hi = 100.0 - lo
    qlo, q50, qhi = np.percentile(samples, [lo, 50.0, hi])
    return DiagnosticResult(float(q50), float(q50 - qlo), float(qhi - q50), samples=samples)


def _positive_normal(rng: np.random.Generator, value: float, sigma: float, nsample: int) -> np.ndarray:
    samples = rng.normal(value, sigma, nsample)
    return np.clip(samples, 1.0e-30, None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nsample", type=int, default=10000, help="Number of Monte Carlo samples.")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent.")
    parser.add_argument("--seed", type=int, default=314159, help="Random seed.")
    parser.add_argument("--keep-samples", action="store_true", help="Keep derived ADF/ICF/total abundance samples in results.")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)

    # Synthetic ionic abundance results, mimicking outputs from CEL and RL MC examples.
    cel = {
        "O+": _result_from_samples(_positive_normal(rng, 3.5e-5, 2.0e-6, args.nsample), args.ci),
        "O++": _result_from_samples(_positive_normal(rng, 1.48e-4, 4.0e-6, args.nsample), args.ci),
        "N+": _result_from_samples(_positive_normal(rng, 3.5e-5, 2.0e-6, args.nsample), args.ci),
        "Ne++": _result_from_samples(_positive_normal(rng, 3.6e-5, 1.0e-6, args.nsample), args.ci),
    }
    rl = {
        "He+": _result_from_samples(_positive_normal(rng, 4.6e-2, 1.5e-3, args.nsample), args.ci),
        "He++": _result_from_samples(_positive_normal(rng, 1.02e-1, 2.0e-3, args.nsample), args.ci),
        "O++": _result_from_samples(_positive_normal(rng, 6.2e-4, 1.5e-4, args.nsample), args.ci),
        "N++": _result_from_samples(_positive_normal(rng, 4.0e-3, 3.0e-4, args.nsample), args.ci),
    }

    adf_o2 = ct.calc_adf_mc(rl["O++"], cel["O++"], ci=args.ci, keep_samples=args.keep_samples)

    # Classical total abundances can mix CEL and RL ions.  Here O uses CEL O+ and O++;
    # He uses RL He+ and He++; N follows the classical N/H = N+ * O/O+ recipe.
    ions_for_icf = {
        "He+": rl["He+"],
        "He++": rl["He++"],
        "O+": cel["O+"],
        "O++": cel["O++"],
        "N+": cel["N+"],
        "Ne++": cel["Ne++"],
    }
    totals = ct.calc_total_abundances_mc(
        ions_for_icf,
        elements=("He", "O", "N", "Ne", "N/O", "Ne/O"),
        ci=args.ci,
        keep_samples=args.keep_samples,
    )

    print("ADF/ICF/total abundance Monte Carlo sample propagation")
    print("--------------------------------------------------------")
    print(f"nsample      : {args.nsample}")
    print(f"ci           : {args.ci:g}%")
    print(f"keep_samples : {args.keep_samples}")
    print("backend      : NumPy sample-array propagation; no C++/Fortran solver")
    print()
    print("Quantity       Value          -err          +err    samples")
    print("----------------------------------------------------------------")
    print(f"ADF(O++)  {adf_o2.value:12.5e} {adf_o2.err_minus:12.3e} {adf_o2.err_plus:12.3e} {0 if adf_o2.samples is None else len(adf_o2.samples):8d}")
    for name, res in totals.items():
        print(f"{name:<9} {res.value:12.5e} {res.err_minus:12.3e} {res.err_plus:12.3e} {0 if res.samples is None else len(res.samples):8d}")

    print("\nNotes")
    print("-----")
    print("* Inputs are synthetic DiagnosticResult objects standing in for CEL/RL abundance MC outputs.")
    print("* Derived quantities use the same MC sample index across ions when samples are supplied.")
    print("* Use --keep-samples when the derived sample arrays are needed for later analysis or plots.")


if __name__ == "__main__":
    main()
