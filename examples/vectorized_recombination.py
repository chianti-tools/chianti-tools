#!/usr/bin/env python3
"""Vectorized recombination-line examples."""

from __future__ import annotations

import numpy as np
from chianti_tools import rc


def main() -> None:
    temperature = np.float64(10000.0)
    density = np.float64(5000.0)

    he_wavelengths = np.array([4471.50, 5875.66], dtype=float)
    he_fluxes = np.array([2.104, 15.0], dtype=float)

    print("He I emissivities:", rc.calc_emiss_he_i_rl(temperature, density, he_wavelengths))
    print("He I abundances:", rc.calc_abund_he_i_rl(
        temperature, density, wavelength=he_wavelengths, line_flux=he_fluxes
    ))

    print("He II emissivities:", rc.calc_emiss_he_ii_rl(
        temperature, density, wavelength=[4686.0, 3203.17, 6560.09]
    ))

    print("C II emissivities:", rc.calc_emiss_c_ii_rl(
        temperature, density, [6151.43]
    ))
    print("C III emissivities:", rc.calc_emiss_c_iii_rl(
        temperature, density, [4647.42]
    ))
    print("N II emissivities:", rc.calc_emiss_n_ii_rl(
        temperature, density, [4442.02]
    ))
    print("N III emissivities:", rc.calc_emiss_n_iii_rl(
        temperature, density, [4640.64]
    ))
    print("O II emissivities:", rc.calc_emiss_o_ii_rl(
        temperature, density, [4613.68]
    ))
    print("Ne II emissivities:", rc.calc_emiss_ne_ii_rl(
        temperature, density, [3777.14]
    ))


if __name__ == "__main__":
    main()
