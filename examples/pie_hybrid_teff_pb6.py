#!/usr/bin/env python3
"""Single-object PB 6 hybrid PIE Teff/logU diagnostic.

This example uses PB 6 ionic abundances from Danehkar (2021, ApJS, 257, 58)
and calls :func:`chianti_tools.pie.calc_teff_hybrid`.  The hybrid diagnostic
first predicts [O III] 5007/Hbeta and He II 4686/Hbeta from O++/H+ and
He++/H+ at the adopted Te and Ne, then runs the one-zone flux-proxy Teff
estimator.  If the one-zone estimate fails, the O+/O++ and He+/He++ ionic
balance is used to derive low/high logU constraints and a hybrid Teff.

Run from the source tree with, for example:

    python examples/pie_hybrid_teff_pb6.py
"""

from __future__ import annotations

from chianti_tools import pie


def _fmt(value: float, fmt: str = ".6g") -> str:
    try:
        return format(float(value), fmt)
    except Exception:
        return "nan"


def main() -> None:
    # PB 6 representative values used in the PIE Teff examples.
    te = 14220.0
    ne = 1800.0
    o_plus = 4.92764e-5
    o_plusplus = 1.45255e-4
    he_plus = 4.571410e-2
    he_plusplus = 1.028380e-1

    res = pie.calc_teff_hybrid(
        te=te,
        ne=ne,
        o_plus=o_plus,
        o_plusplus=o_plusplus,
        he_plus=he_plus,
        he_plusplus=he_plusplus,
        solver="auto",
    )

    print("PB 6 hybrid PIE Teff/logU diagnostic")
    print("-------------------------------------")
    print(f"Te [K]       : {_fmt(te)}")
    print(f"Ne [cm^-3]   : {_fmt(ne)}")
    print(f"O+/H+        : {_fmt(o_plus)}")
    print(f"O++/H+       : {_fmt(o_plusplus)}")
    print(f"He+/H+       : {_fmt(he_plus)}")
    print(f"He++/H+      : {_fmt(he_plusplus)}")
    print()
    print(f"pred [O III]5007/Hbeta : {_fmt(res.oiii_5007_hbeta)}")
    print(f"pred He II4686/Hbeta   : {_fmt(res.heii4686_hbeta)}")
    print()
    print(f"success      : {res.success}")
    print(f"status       : {res.status}")
    print(f"Teff_hybrid  : {_fmt(res.teff, '.6g')} K")
    print(f"Teff_initial : {_fmt(res.teff_initial, '.6g')} K")
    print(f"Teff_O3      : {_fmt(res.teff_o3, '.6g')} K")
    print(f"Teff_HeII    : {_fmt(res.teff_heii, '.6g')} K")
    print(f"Teff_O3_low  : {_fmt(res.teff_o3_low, '.6g')} K")
    print(f"Teff_HeII_high: {_fmt(res.teff_heii_high, '.6g')} K")
    print(f"logU_low     : {_fmt(res.logu_low)}")
    print(f"logU_high    : {_fmt(res.logu_high)}")
    print(f"logU_eff     : {_fmt(res.logu_eff)}")
    print(f"weight_high  : {_fmt(res.weight_high)}")
    print()
    print("note         : observed [O III], He II, and Hbeta fluxes are not required;")
    print("               the line ratios above are predicted from ionic abundances.")


if __name__ == "__main__":
    main()
