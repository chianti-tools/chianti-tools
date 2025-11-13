#!/usr/bin/env python3
"""He I recombination-line electron-temperature diagnostic example.

This example follows the proEQUIB-style He I fitting formulae for common
optical He I line ratios.  It is independent of the CEL C++/Fortran backends.
"""

from __future__ import annotations

import argparse

import chianti_tools as ct
from chianti_tools import rc


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="He I recombination-line temperature diagnostic.")
    p.add_argument("--ratio", default="5876/4471", choices=["5876/4471", "6678/4471", "6678/5876", "7281/4471", "7281/5876", "7281/6678"], help="He I line ratio to use.")
    p.add_argument("--observed-ratio", type=float, default=None, help="Observed line ratio. If omitted, a synthetic ratio at --true-temperature is used.")
    p.add_argument("--ratio-err", type=float, default=0.05, help="Symmetric uncertainty on the observed ratio for MC propagation.")
    p.add_argument("--density", type=float, default=1800.0, help="Electron density in cm^-3.")
    p.add_argument("--density-err", type=float, default=400.0, help="Symmetric density uncertainty in cm^-3 for MC propagation.")
    p.add_argument("--true-temperature", type=float, default=5580.0, help="Synthetic temperature used only when --observed-ratio is omitted.")
    p.add_argument("--coeff-set", default="porter", choices=["porter", "benjamin"], help="Coefficient set for the fitting formula.")
    p.add_argument("--error-method", default="mc", choices=["none", "mc"], help="Use deterministic or Monte Carlo calculation.")
    p.add_argument("--nsample", type=int, default=10000, help="Number of MC samples.")
    p.add_argument("--sample-distribution", choices=["normal", "uniform"], default="normal", help="Sample distribution for uncertainties.")
    p.add_argument("--ci", type=float, default=68.0, help="Confidence interval percentage.")
    p.add_argument("--seed", type=int, default=12345, help="Random seed.")
    p.add_argument("--keep-samples", action="store_true", help="Keep MC sample array in the returned result.")
    return p


def main() -> None:
    args = _build_parser().parse_args()
    observed = args.observed_ratio
    if observed is None:
        observed = rc.he_i_temperature_ratio(
            args.true_temperature,
            args.density,
            ratio=args.ratio,
            coeff_set=args.coeff_set,
        )
        ratio_note = f"synthetic from Te={args.true_temperature:g} K"
    else:
        ratio_note = "user supplied"

    print("He I recombination-line temperature diagnostic")
    print("-----------------------------------------------")
    print(f"ratio              : {args.ratio}")
    print(f"observed ratio     : {observed:.8g} ({ratio_note})")
    print(f"ratio uncertainty  : +/- {args.ratio_err:g}")
    print(f"density            : {args.density:g} +/- {args.density_err:g} cm^-3")
    print(f"coefficients       : {args.coeff_set}")
    print(f"error method       : {args.error_method}")
    print(f"nsample            : {args.nsample}")
    print(f"distribution       : {args.sample_distribution}")
    print(f"ci                 : {args.ci:g}%")
    print("backend            : NumPy/proEQUIB-style fitted He I ratio; no C++/Fortran solver")
    print()

    if args.error_method == "mc":
        result = rc.calc_he_i_temperature(
            (observed, args.ratio_err),
            (args.density, args.density_err),
            ratio=args.ratio,
            coeff_set=args.coeff_set,
            error_method="mc",
            nsample=args.nsample,
            sample_distribution=args.sample_distribution,
            ci=args.ci,
            seed=args.seed,
            keep_samples=args.keep_samples,
        )
        n_samples = 0 if result.samples is None else len(result.samples)
        print("Result")
        print("------")
        print(f"Te(He I)           : {result.value:10.0f} -{result.err_minus:.0f} +{result.err_plus:.0f} K")
        print(f"samples            : {n_samples}")
    else:
        value = rc.calc_he_i_temperature(observed, args.density, ratio=args.ratio, coeff_set=args.coeff_set)
        print("Result")
        print("------")
        print(f"Te(He I)           : {value:10.0f} K")

    print()
    print("Supported ratios")
    print("----------------")
    print("5876/4471, 6678/4471, 6678/5876, 7281/4471, 7281/5876, 7281/6678")
    print()
    print("Notes")
    print("-----")
    print("* This is a He I recombination-temperature diagnostic, not a CEL diagnostic.")
    print("* The default coefficient branch follows the proEQUIB-style IDL helper used for PB 6 workflows.")
    print("* Use --coeff-set benjamin to test the alternate Benjamin coefficient block retained in the IDL routine.")


if __name__ == "__main__":
    main()
