#!/usr/bin/env python3
"""SuWt 2 excitation class and central-star Teff benchmark.

Uses relative line fluxes from Danehkar, Parker & Ercolano (2013,
arXiv:1307.2974), Table 2, where Hbeta = 100.  The paper reports
EC = 6.6 and Teff = 143 kK using the Dopita--Meatheringham scale, and
EC = 7.8 and Teff = 177 kK using the Reid--Parker Ex-rho scale.

Examples
--------
python examples/suwt2_excitation_teff.py
"""

from __future__ import annotations

from chianti_tools import diagnostics


# Danehkar et al. (2013), Table 2, total relative line fluxes.
# Observed F(lambda) values are used for the published EC comparison because
# the quoted DM90 EC=6.6 follows directly from F(He II 4686)/F(Hbeta)=0.4107. The published Teff=143 kK is closer to the dereddened He II ratio sensitivity check printed below.
SUWT2_TOTAL_OBSERVED = {
    "hbeta": 100.00,
    "heii_4686": 41.07,
    "oiii_4959": 224.48,
    "oiii_5007": 763.00,
}

# Dereddened I(lambda) values from the same table are included for reference.
SUWT2_TOTAL_DEREDDENED = {
    "hbeta": 100.00,
    "heii_4686": 43.76,
    "oiii_4959": 216.72,
    "oiii_5007": 724.02,
}


def _print_case(label: str, fluxes: dict[str, float], method: str, ref_ec: float, ref_teff_k: float) -> None:
    result = diagnostics.calc_teff_ec(method=method, return_info=True, **fluxes)
    teff = result.value
    ec = result.info["ec"]
    print(label)
    print("-" * len(label))
    print(f"method       : {method}")
    print(f"EC           : {ec:.2f}    published {ref_ec:.1f}    delta {ec-ref_ec:+.2f}")
    print(f"Teff         : {teff/1000.0:.1f} kK published {ref_teff_k/1000.0:.0f} kK delta {(teff-ref_teff_k)/1000.0:+.1f} kK")
    print(f"branch       : {result.info['ec_info'].get('branch')}")
    print(f"EC formula   : {result.info['ec_info'].get('formula')}")
    print()


def main() -> int:
    print("SuWt 2 excitation class and central-star effective temperature")
    print("==============================================================")
    print("Line fluxes are relative to Hbeta = 100.")
    print()

    _print_case(
        "Dopita--Meatheringham DM90/DM91 benchmark",
        SUWT2_TOTAL_OBSERVED,
        "DM90",
        ref_ec=6.6,
        ref_teff_k=143000.0,
    )
    _print_case(
        "Reid--Parker RP10 benchmark",
        SUWT2_TOTAL_OBSERVED,
        "RP10",
        ref_ec=7.8,
        ref_teff_k=177000.0,
    )

    print("Dereddened-flux sensitivity check")
    print("---------------------------------")
    for method in ("DM90", "RP10"):
        teff, ec = diagnostics.calc_teff_ec(method=method, **SUWT2_TOTAL_DEREDDENED)
        print(f"{method:5s}: EC={ec:.2f}, Teff={teff/1000.0:.1f} kK")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
