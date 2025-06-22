#!/usr/bin/env python3
"""pyEQUIB-like recombination-line helper examples.

These examples assume rc_data are installed with:

    from chianti_tools import rc
    rc.download_rc()

The individual data objects below may need to be pointed to the appropriate
ASCII/TEXT source files for the line set you want to validate.
"""

from __future__ import annotations

import numpy as np
from chianti_tools import rc


def main() -> None:
    temperature = np.float64(10000.0)
    density = np.float64(5000.0)

    h_i_aeff_data = rc.read_h_i_aeff()

    # He I and He II grid examples.
    # Replace these with the corresponding PFSD12/SH95 arrays for production.
    he_i_aeff_data = rc.read_pfsd12_file(None, "he_i_aeff.dat")["data"] if False else h_i_aeff_data
    he_ii_aeff_data = rc.read_he_ii_aeff(case="b")

    linenum = 10  # 4471.50 in pyEQUIB examples
    he_i_4471_flux = np.float64(2.104)
    print("He I emissivity:", rc.calc_emiss_he_i_rl(temperature, density, linenum, he_i_aeff_data))
    print("N(He+)/N(H+):", rc.calc_abund_he_i_rl(
        temperature, density, linenum, he_i_4471_flux, he_i_aeff_data, h_i_aeff_data
    ))

    he_ii_4686_flux = np.float64(135.833)
    print("He II emissivity:", rc.calc_emiss_he_ii_rl(temperature, density, he_ii_aeff_data))
    print("N(He2+)/N(H+):", rc.calc_abund_he_ii_rl(
        temperature, density, he_ii_4686_flux, he_ii_aeff_data, h_i_aeff_data
    ))

    # The following examples show the pyEQUIB-like function signatures.
    # Load each rc_data object from the appropriate rc_data source file before use.
    wavelength = np.float64(6151.43)
    c_ii_rc_data = {"data": np.array([[6151.43, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    print("C II emissivity:", rc.calc_emiss_c_ii_rl(temperature, density, wavelength, c_ii_rc_data))
    print("N(C2+)/N(H+):", rc.calc_abund_c_ii_rl(
        temperature, density, wavelength, np.float64(0.028), c_ii_rc_data, h_i_aeff_data
    ))

    wavelength = np.float64(4647.42)
    c_iii_rc_data = {"data": np.array([[4647.42, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    print("C III emissivity:", rc.calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data))
    print("N(C3+)/N(H+):", rc.calc_abund_c_iii_rl(
        temperature, density, wavelength, np.float64(0.107), c_iii_rc_data, h_i_aeff_data
    ))

    wavelength = np.float64(4442.02)
    n_ii_rc_data = {"data": np.array([[4442.02, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    n_ii_rc_br = {"data": np.array([[4442.02, 1.0]])}
    print("N II emissivity:", rc.calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br))
    print("N(N2+)/N(H+):", rc.calc_abund_n_ii_rl(
        temperature, density, wavelength, np.float64(0.017), n_ii_rc_data, h_i_aeff_data, n_ii_rc_br=n_ii_rc_br
    ))

    wavelength = np.float64(4640.64)
    n_iii_rc_data = {"data": np.array([[4640.64, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    print("N III emissivity:", rc.calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data))
    print("N(N3+)/N(H+):", rc.calc_abund_n_iii_rl(
        temperature, density, wavelength, np.float64(0.245), n_iii_rc_data, h_i_aeff_data
    ))

    wavelength = np.float64(4613.68)
    o_ii_rc_data = {"data": np.array([[4613.68, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    o_ii_rc_br = {"data": np.array([[4613.68, 1.0]])}
    print("O II emissivity:", rc.calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br))
    print("N(O2+)/N(H+):", rc.calc_abund_o_ii_rl(
        temperature, density, wavelength, np.float64(0.009), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br=o_ii_rc_br
    ))

    wavelength = np.float64(3777.14)
    ne_ii_rc_data = {"data": np.array([[3777.14, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    print("Ne II emissivity:", rc.calc_emiss_ne_ii_rl(temperature, density, wavelength, ne_ii_rc_data))
    print("N(Ne2+)/N(H+):", rc.calc_abund_ne_ii_rl(
        temperature, density, wavelength, np.float64(0.056), ne_ii_rc_data, h_i_aeff_data
    ))


if __name__ == "__main__":
    main()
