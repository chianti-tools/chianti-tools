#!/usr/bin/env python3
"""List and use available He I / He II recombination wavelengths."""

from __future__ import annotations

import numpy as np
from chianti_tools import rc


def main() -> None:
    temperature = np.float64(10000.0)
    density = np.float64(5000.0)

    print("He I PFSD13 wavelengths, first 12:")
    print(rc.get_he_i_wavelengths("PFSD13")[:12])

    print("\nHe I PPB91 wavelengths:")
    print(rc.get_he_i_wavelengths("PPB91"))

    print("\nHe I linenum for 4471.50 Å:")
    print(rc.he_i_wavelength_to_linenum(4471.50))

    print("\nHe I 4471 emissivity by source:")
    for source in ["PFSD13", "PFSD12", "S96", "PPB91"]:
        print(source, rc.calc_emiss_he_i_rl(
            temperature, density, wavelength=4471.50, he_i_source=source
        ))

    print("\nHe II SH95 wavelengths, first 12:")
    he2_sh95 = rc.get_he_ii_wavelengths("SH95", return_info=True)
    for wave, upper, lower in zip(
        he2_sh95["wavelength"][:12], he2_sh95["upper"][:12], he2_sh95["lower"][:12]
    ):
        print(f"{wave:10.3f} Å  {upper}->{lower}")

    print("\nHe II PPB91 wavelengths:")
    print(rc.get_he_ii_wavelengths("PPB91"))

    print("\nHe II transition near 4686 Å:")
    print(rc.he_ii_wavelength_to_transition(4686.0, source="SH95"))

    print("\nHe II emissivity examples:")
    print("4686 SH95:", rc.calc_emiss_he_ii_rl(
        temperature, density, wavelength=4686.0, he_ii_source="SH95"
    ))
    print("3203 SH95:", rc.calc_emiss_he_ii_rl(
        temperature, density, wavelength=3203.17, he_ii_source="SH95"
    ))
    print("3203 PPB91:", rc.calc_emiss_he_ii_rl(
        temperature, density, wavelength=3203.17, he_ii_source="PPB91"
    ))


if __name__ == "__main__":
    main()
