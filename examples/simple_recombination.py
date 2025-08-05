#!/usr/bin/env python3
"""Simplified recombination-line examples.

This example uses the automatic rc_data loading added in v0.1.16.  Install the
data first with:

    import chianti_tools as ct
    ct.download_rc()

or set an external rc_data path with:

    from chianti_tools import rc
    # rc.set_rc_root("/path/to/rc_data")  # Optional: uncomment to override saved datapath.
"""

from __future__ import annotations

import numpy as np
from chianti_tools import rc


def main() -> None:
    temperature = np.float64(10000.0)
    density = np.float64(5000.0)

    he_i_4471 = np.float64(4471.50)
    he_i_4471_flux = np.float64(2.104)
    print("He I emissivity:", rc.calc_emiss_he_i_rl(temperature, density, wavelength=he_i_4471))
    print("N(He+)/N(H+):", rc.calc_abund_he_i_rl(
        temperature, density, wavelength=he_i_4471, line_flux=he_i_4471_flux
    ))

    he_ii_4686_flux = np.float64(135.833)
    print("He II emissivity:", rc.calc_emiss_he_ii_rl(temperature, density))
    print("N(He2+)/N(H+):", rc.calc_abund_he_ii_rl(
        temperature, density, he_ii_4686_flux
    ))
    print("He II 3203 emissivity SH95:", rc.calc_emiss_he_ii_rl(
        temperature=temperature, density=density, wavelength=3203.17, he_ii_source="SH95"
    ))
    print("He II 3203 emissivity PPB91:", rc.calc_emiss_he_ii_rl(
        temperature=temperature, density=density, wavelength=3203.17, he_ii_source="PPB91"
    ))
    print("Available He I PFSD13 wavelengths:", rc.get_he_i_wavelengths("PFSD13")[:5], "...")
    print("Available He II SH95 wavelengths:", rc.get_he_ii_wavelengths("SH95")[:5], "...")
    print("Available He II PPB91 wavelengths:", rc.get_he_ii_wavelengths("PPB91"))

    wavelength = np.float64(6151.43)
    print("C II emissivity:", rc.calc_emiss_c_ii_rl(temperature, density, wavelength))
    print("N(C2+)/N(H+):", rc.calc_abund_c_ii_rl(
        temperature, density, wavelength, np.float64(0.028)
    ))

    wavelength = np.float64(4647.42)
    print("C III emissivity:", rc.calc_emiss_c_iii_rl(temperature, density, wavelength))
    print("N(C3+)/N(H+):", rc.calc_abund_c_iii_rl(
        temperature, density, wavelength, np.float64(0.107)
    ))

    wavelength = np.float64(4442.02)
    print("N II emissivity:", rc.calc_emiss_n_ii_rl(temperature, density, wavelength))
    print("N(N2+)/N(H+):", rc.calc_abund_n_ii_rl(
        temperature, density, wavelength, np.float64(0.017)
    ))

    wavelength = np.float64(4640.64)
    print("N III emissivity:", rc.calc_emiss_n_iii_rl(temperature, density, wavelength))
    print("N(N3+)/N(H+):", rc.calc_abund_n_iii_rl(
        temperature, density, wavelength, np.float64(0.245)
    ))

    wavelength = np.float64(4613.68)
    print("O II emissivity:", rc.calc_emiss_o_ii_rl(temperature, density, wavelength))
    print("N(O2+)/N(H+):", rc.calc_abund_o_ii_rl(
        temperature, density, wavelength, np.float64(0.009)
    ))

    wavelength = np.float64(3777.14)
    print("Ne II emissivity:", rc.calc_emiss_ne_ii_rl(temperature, density, wavelength))
    print("N(Ne2+)/N(H+):", rc.calc_abund_ne_ii_rl(
        temperature, density, wavelength, np.float64(0.056)
    ))


if __name__ == "__main__":
    main()
