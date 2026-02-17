#!/usr/bin/env python3
"""PIE ICF example with automatic hybrid-Teff estimation.

This example calls ``chianti_tools.pie.calc_icfs`` without an explicit
``teff``.  The function first estimates a blackbody-equivalent effective
temperature with ``pie.calc_teff_hybrid`` from the abundance-to-line-ratio
proxy using O++/H+, He++/H+, Te and Ne.  It then uses that Teff together with
the full O+/O++/He+/He++ constraints for the two-zone PIE ICF calculation.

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


def main() -> None:
    # Representative PB 6-like ionic constraints.  teff is intentionally not
    # supplied: calc_icfs will derive one from calc_teff_hybrid first.
    # PB 6 CEL Te([O III]) used in the ApJS 257, 58 benchmark.
    # With these inputs, the automatic hybrid estimate is about 1.87e5 K.
    te = 14220.0
    ne = 1800.0
    o_plus = 4.92764e-5
    o_plusplus = 1.45255e-4
    he_plus = 4.571410e-2
    he_plusplus = 1.028380e-1

    res = pie.calc_icfs(
        te=te,
        ne=ne,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        solver="cpp",
    )

    auto = res.diagnostics.get("auto_teff", {}) if getattr(res, "diagnostics", None) else {}

    print("PIE ICFs with automatic hybrid-Teff estimate")
    print("--------------------------------------------")
    print(f"Te [K]       : {_fmt(te)}")
    print(f"Ne [cm^-3]   : {_fmt(ne)}")
    print(f"O+/H+        : {_fmt(o_plus)}")
    print(f"O++/H+       : {_fmt(o_plusplus)}")
    print(f"He+/H+       : {_fmt(he_plus)}")
    print(f"He++/H+      : {_fmt(he_plusplus)}")
    print()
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


if __name__ == "__main__":
    main()
