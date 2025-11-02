#!/usr/bin/env python3
"""Demonstrate auroral-line recombination corrections for CEL temperatures.

This example shows how to use ``ct.calc_temperature(...,
recombination_correction="liu2000")`` for the three auroral diagnostics
currently supported by chianti-tools:

* [N II] 5755 / (6548 + 6584), corrected with N2+/H+ from N II ORLs
* [O II] (7320 + 7330) / (3726 + 3729), corrected with O2+/H+ from O II ORLs
* [O III] 4363 / (5007 + 4959), corrected with O3+/H+ when available

The correction is applied to the auroral numerator before solving the CEL
statistical-equilibrium temperature.  The example uses illustrative line fluxes
on an I(Hbeta)=100 scale.  Replace the fluxes, ORL temperature, and ORL ionic
abundances with values from your object.
"""

from __future__ import annotations

import argparse

import chianti_tools as ct


def _solve_case(
    label: str,
    ion: str,
    wave_ratio: str,
    line_fluxes: dict[str, float],
    density: float,
    level_num: int,
    orl_temperature: float,
    orl_abundance: float,
    hbeta_flux: float,
    root: str | None,
) -> None:
    raw = ct.calc_temperature(
        ion,
        line_fluxes=line_fluxes,
        density=density,
        wave_ratio=wave_ratio,
        level_num=level_num,
        root=root,
    )
    corrected = ct.calc_temperature(
        ion,
        line_fluxes=line_fluxes,
        density=density,
        wave_ratio=wave_ratio,
        level_num=level_num,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=orl_temperature,
        recombination_abundance=orl_abundance,
        recombination_hbeta_flux=hbeta_flux,
        return_info=True,
    )

    # calc_temperature(..., return_info=True) returns a dictionary whose
    # top-level keys include "value" and, when requested,
    # "recombination_correction".  Older drafts of this example expected an
    # extra nested "info" dictionary, so keep a small compatibility fallback
    # to make the example robust if users run it against nearby development
    # versions.
    info = corrected.get("recombination_correction")
    if info is None and isinstance(corrected.get("info"), dict):
        info = corrected["info"].get("recombination_correction")
    if info is None:
        raise RuntimeError("calc_temperature did not report recombination-correction metadata.")
    print(label)
    print("-" * len(label))
    print(f"ion                  : {ion}")
    print(f"wave_ratio           : {wave_ratio}")
    print(f"density              : {density:g} cm^-3")
    print(f"ORL Te               : {orl_temperature:g} K")
    print(f"ORL abundance        : {orl_abundance:.4e}")
    print(f"I_R(auroral)/I(Hbeta): {info['correction_flux'] / hbeta_flux:.4e}")
    print(f"raw Te               : {raw:.2f} K")
    print(f"corrected Te         : {corrected['value']:.2f} K")
    print()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default=None, help="Optional CHIANTI data root.")
    parser.add_argument("--density", type=float, default=5000.0, help="Electron density in cm^-3.")
    parser.add_argument("--orl-temperature", type=float, default=8000.0, help="ORL temperature used in the recombination-correction formula.")
    parser.add_argument("--hbeta-flux", type=float, default=100.0, help="Hbeta flux scale used by the input line fluxes.")
    args = parser.parse_args()

    print("Auroral recombination corrections for CEL temperature diagnostics")
    print("===============================================================")
    print("Illustrative fluxes are on an I(Hbeta)=100 scale.\n")

    _solve_case(
        label="[N II] 5755 recombination correction",
        ion="n_ii",
        wave_ratio="5755/(6548+6584)",
        line_fluxes={"5755": 8.0, "6548": 120.0, "6584": 360.0},
        density=args.density,
        level_num=5,
        orl_temperature=args.orl_temperature,
        orl_abundance=1.0e-4,
        hbeta_flux=args.hbeta_flux,
        root=args.root,
    )

    _solve_case(
        label="[O II] 7320+7330 recombination correction",
        ion="o_ii",
        wave_ratio="(7320+7330)/(3726+3729)",
        line_fluxes={"7320": 4.0, "7330": 3.0, "3726": 80.0, "3729": 60.0},
        density=args.density,
        level_num=5,
        orl_temperature=args.orl_temperature,
        orl_abundance=3.0e-4,
        hbeta_flux=args.hbeta_flux,
        root=args.root,
    )

    _solve_case(
        label="[O III] 4363 recombination correction",
        ion="o_iii",
        wave_ratio="4363/(5007+4959)",
        line_fluxes={"4363": 12.0, "5007": 900.0, "4959": 300.0},
        density=args.density,
        level_num=5,
        orl_temperature=args.orl_temperature,
        orl_abundance=1.0e-4,
        hbeta_flux=args.hbeta_flux,
        root=args.root,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
