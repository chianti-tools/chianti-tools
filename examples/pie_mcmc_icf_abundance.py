#!/usr/bin/env python3
"""PIE ICF Monte Carlo abundance-propagation example.

This example demonstrates the recommended PIE workflow:

1. Run the global PIE ICF solver once with ``icf.calc_icfs(..., scheme="pie")``.
   This solves the O/He-constrained PIE model and returns ICFs for all elements.
2. Reuse the returned ``icf_result`` in ``icf.calc_total_abundances_mc(...)``.
   The abundance step applies the precomputed PIE ICF samples and does not rerun
   the PIE solver for every element or every Monte Carlo sample.

The example uses synthetic ionic abundances and symmetric 1-sigma errors.  Replace
these numbers with ionic abundances derived from CEL/RL line diagnostics.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping

import numpy as np

from chianti_tools import icf


IONS = {
    "He+": 0.105,
    "He++": 0.004,
    "O+": 1.2e-5,
    "O++": 3.5e-4,
    "N+": 2.4e-6,
    "Ne++": 7.0e-5,
    "S+": 1.5e-7,
    "S++": 4.5e-6,
    "Ar++": 8.0e-7,
    "Ar3+": 2.0e-7,
    "Cl++": 1.0e-8,
    "C++": 2.2e-4,
}

# Example 1-sigma errors.  The O/He errors constrain the PIE ICF Monte Carlo,
# while all listed ionic errors are propagated into total elemental abundances.
ION_ERRORS = {
    "He+": 5.0e-3,
    "He++": 4.0e-4,
    "O+": 1.0e-6,
    "O++": 1.5e-5,
    "N+": 2.0e-7,
    "Ne++": 3.5e-6,
    "S+": 1.5e-8,
    "S++": 2.3e-7,
    "Ar++": 4.0e-8,
    "Ar3+": 2.0e-8,
    "Cl++": 1.0e-9,
    "C++": 1.1e-5,
}


def _positive_normal_samples(
    values: Mapping[str, float],
    errors: Mapping[str, float],
    *,
    nsample: int,
    rng: np.random.Generator,
) -> dict[str, np.ndarray]:
    """Return non-negative Gaussian samples for each ionic abundance."""
    out: dict[str, np.ndarray] = {}
    for key, value in values.items():
        sigma = float(errors.get(key, 0.0))
        if sigma <= 0.0:
            out[key] = np.full(nsample, float(value), dtype=float)
        else:
            out[key] = np.clip(rng.normal(float(value), sigma, size=nsample), 0.0, None)
    return out


def _fmt(value: float | None) -> str:
    if value is None:
        return ""
    return f"{float(value):.6e}"


def _icf_triplet(value) -> tuple[float, float, float]:
    """Return median/value and lower/upper errors from a PIE ICF value."""
    if getattr(value, "median", None) is not None:
        med = float(value.median)
        lo = med - float(value.lower) if getattr(value, "lower", None) is not None else float("nan")
        hi = float(value.upper) - med if getattr(value, "upper", None) is not None else float("nan")
        return med, lo, hi
    val = float(value)
    return val, float("nan"), float("nan")


def print_input_ions(ions: Mapping[str, float], errors: Mapping[str, float]) -> None:
    print("Input ionic abundances")
    print("Ion|Value|Sigma")
    for ion, value in ions.items():
        print(f"{ion}|{_fmt(value)}|{_fmt(errors.get(ion, 0.0))}")


def print_icfs(totals: Mapping[str, object]) -> None:
    """Print the precomputed PIE ICF samples as applied to each element."""
    print("\nPIE ICFs applied to the abundance samples")
    print("Element|ICF|ErrLow|ErrHigh")
    for elem in ["O", "N", "Ne", "S", "Cl", "Ar", "C"]:
        res = totals.get(elem)
        if res is None:
            continue
        icf = getattr(res, "icf", None)
        icf_samples = getattr(res, "icf_samples", None)
        if icf_samples is not None:
            finite = np.asarray(icf_samples, dtype=float)
            finite = finite[np.isfinite(finite)]
            if finite.size:
                lo = 0.5 * (100.0 - 68.0)
                qlo, q50, qhi = np.percentile(finite, [lo, 50.0, 100.0 - lo])
                print(f"{elem}|{_fmt(q50)}|{_fmt(q50 - qlo)}|{_fmt(qhi - q50)}")
                continue
        print(f"{elem}|{_fmt(icf)}||")


def print_totals(totals: Mapping[str, object]) -> None:
    print("\nTotal elemental abundances with PIE ICFs")
    print("Element|Observed|ICF|Abundance|ErrLow|ErrHigh")
    for elem in ["He", "O", "N", "Ne", "S", "Cl", "Ar", "C"]:
        res = totals.get(elem)
        if res is None:
            continue
        print(
            f"{elem}|{_fmt(getattr(res, 'observed', None))}|{_fmt(getattr(res, 'icf', None))}|"
            f"{_fmt(getattr(res, 'value', None))}|{_fmt(getattr(res, 'err_minus', None))}|{_fmt(getattr(res, 'err_plus', None))}"
        )
        warning = getattr(res, "warning", "")
        if warning:
            print(f"# warning[{elem}]: {warning}")


def main() -> int:
    parser = argparse.ArgumentParser(description="PIE ICF Monte Carlo abundance propagation example.")
    parser.add_argument("--nsample", type=int, default=2000, help="Number of MC samples. Default: 2000")
    parser.add_argument("--ci", type=float, default=68.0, help="Central confidence interval in percent. Default: 68")
    parser.add_argument("--seed", type=int, default=12345, help="Random seed for ionic abundance samples. Default: 12345")
    parser.add_argument("--teff", type=float, default=103000.0, help="Blackbody effective temperature in K. Default: 103000")
    parser.add_argument("--te", type=float, default=11300.0, help="Electron temperature in K. Default: 11300")
    parser.add_argument("--ne", type=float, default=1800.0, help="Electron density in cm^-3. Default: 1800")
    parser.add_argument("--solver", choices=["cpp", "python"], default="cpp", help="PIE solver backend. Default: cpp")
    parser.add_argument("--atomic-data-root", default=None, help="Optional PIE atomic/ data root override.")
    args = parser.parse_args()

    rng = np.random.default_rng(args.seed)
    ion_samples = _positive_normal_samples(IONS, ION_ERRORS, nsample=args.nsample, rng=rng)

    # Global PIE ICF Monte Carlo.  The O/He ionic abundance errors constrain the
    # PIE ICF distributions.  This is the only step that runs the PIE solver.
    pie_mc = icf.calc_icfs(
        teff=args.teff,
        te=args.te,
        ne=args.ne,
        o_plus=IONS["O+"],
        o_plusplus=IONS["O++"],
        he_plus=IONS["He+"],
        he_plusplus=IONS["He++"],
        o_plus_err=ION_ERRORS["O+"],
        o_plusplus_err=ION_ERRORS["O++"],
        he_plus_err=ION_ERRORS["He+"],
        he_plusplus_err=ION_ERRORS["He++"],
        scheme="pie",
        error_method="mc",
        nsample=args.nsample,
        ci=args.ci,
        return_samples=True,
        solver=args.solver,
        atomic_data_root=args.atomic_data_root,
        elements=["O", "N", "Ne", "S", "Cl", "Ar", "C"],
    )

    # Apply the precomputed PIE ICF samples to ionic-abundance samples.  This
    # function does not rerun the PIE solver.
    totals_mc = icf.calc_total_abundances_mc(
        ion_samples,
        scheme="pie",
        icf_result=pie_mc,
        ci=args.ci,
        keep_samples=True,
    )

    print_input_ions(IONS, ION_ERRORS)
    print_icfs(totals_mc)
    print_totals(totals_mc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
