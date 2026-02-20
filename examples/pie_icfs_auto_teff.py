#!/usr/bin/env python3
"""PIE ICF example with automatic hybrid-Teff estimation modes.

This example calls ``chianti_tools.pie.calc_icfs`` without an explicit
``teff`` and compares the two automatic Teff modes:

``auto_teff_mode="emission_proxy"``
    Predicts [O III]5007/Hbeta and He II4686/Hbeta from O++/H+, He++/H+,
    Te and Ne, then uses ``pie.calc_teff_hybrid`` in its emission-proxy branch.
    This is the same Teff path used by the all-object hybrid benchmark.

``auto_teff_mode="twozone_ionic"``
    Passes the full O+/O++/He+/He++ set to ``pie.calc_teff_hybrid`` so it can
    use the O++/O+ and He++/He+ two-zone ionic-logU fallback when the emission
    proxy is incomplete.

Both modes then use the full O+/O++/He+/He++ constraints for the final PIE ICF
solution.

Run from the source tree with, for example:

    python examples/pie_icfs_auto_teff.py

If you already have an independent stellar-atmosphere Teff, use that value
explicitly in production work.  Automatic Teff is intended for diagnostic or
fallback workflows where only nebular ionic constraints are available.
"""

from __future__ import annotations

import math

from chianti_tools import pie


def _fmt(value: object, fmt: str = ".6g") -> str:
    try:
        x = float(value)  # type: ignore[arg-type]
    except Exception:
        return "nan"
    if not math.isfinite(x):
        return "nan"
    return format(x, fmt)


def _run_mode(
    *,
    label: str,
    auto_teff_mode: str,
    te: float,
    ne: float,
    o_plus: float,
    o_plusplus: float,
    he_plus: float,
    he_plusplus: float,
):
    res = pie.calc_icfs(
        te=te,
        ne=ne,
        auto_teff_mode=auto_teff_mode,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        solver="cpp",
    )
    auto = res.diagnostics.get("auto_teff", {}) if getattr(res, "diagnostics", None) else {}

    print()
    print(label)
    print("-" * len(label))
    print(f"auto_teff_mode: {auto_teff_mode}")
    print(f"auto Teff [K]: {_fmt(auto.get('teff'))}")
    print(f"Teff source  : {auto.get('teff_source', '')}")
    print(f"Teff field   : {auto.get('teff_candidate_source', '')}")
    print(f"hybrid status: {auto.get('status', '')}")
    print()
    print(f"logU_low     : {_fmt(res.two_zone.logu_low)}")
    print(f"logU_high    : {_fmt(res.two_zone.logu_high)}")
    print(f"weight_high  : {_fmt(res.two_zone.weight_high)}")
    print(f"n_valid      : {res.two_zone.n_valid}")
    print()
    print("ICFs")
    for element in ("O", "N", "Ne", "S", "Cl", "Ar", "C"):
        row = res.icf.get(element)
        if row is None:
            continue
        print(f"  ICF({element:<2}) = {_fmt(row.value)}")


def main() -> None:
    # Representative PB 6-like ionic constraints.  teff is intentionally not
    # supplied: calc_icfs will derive one from calc_teff_hybrid first.
    # PB 6 CEL Te([O III]) used in the ApJS 257, 58 benchmark.
    # The emission_proxy mode gives about 1.87e5 K for these inputs;
    # the twozone_ionic mode gives about 2.30e5 K.
    te = 14220.0
    ne = 1800.0
    o_plus = 4.92764e-5
    o_plusplus = 1.45255e-4
    he_plus = 4.571410e-2
    he_plusplus = 1.028380e-1

    print("PIE ICFs with automatic hybrid-Teff estimate")
    print("--------------------------------------------")
    print(f"Te [K]       : {_fmt(te)}")
    print(f"Ne [cm^-3]   : {_fmt(ne)}")
    print(f"O+/H+        : {_fmt(o_plus)}")
    print(f"O++/H+       : {_fmt(o_plusplus)}")
    print(f"He+/H+       : {_fmt(he_plus)}")
    print(f"He++/H+      : {_fmt(he_plusplus)}")

    _run_mode(
        label="Mode 1: two-zone ionic Teff from O++/O+ and He++/He+",
        auto_teff_mode="twozone_ionic",
        te=te,
        ne=ne,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
    )
    _run_mode(
        label="Mode 2: emission-proxy Teff from O++/H+ and He++/H+",
        auto_teff_mode="emission_proxy",
        te=te,
        ne=ne,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
    )


if __name__ == "__main__":
    main()
