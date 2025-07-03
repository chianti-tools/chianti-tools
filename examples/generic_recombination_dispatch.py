#!/usr/bin/env python3
"""Generic recombination-line dispatcher examples."""

from __future__ import annotations

import numpy as np
from chianti_tools import rc


def main() -> None:
    temperature = np.float64(10000.0)
    density = np.float64(5000.0)

    print("He I 4471:", rc.calc_emiss_rl("he_i", temperature, density, 4471.50))
    print("He II 4686:", rc.calc_emiss_rl("he_ii", temperature, density, 4686.0))
    print("C II 6151:", rc.calc_emiss_rl("c_ii", temperature, density, 6151.43))
    print("C III 4647:", rc.calc_emiss_rl("c_iii", temperature, density, 4647.42))
    print("N II 4442:", rc.calc_emiss_rl("n_ii", temperature, density, 4442.02))
    print("N III 4641:", rc.calc_emiss_rl("n_iii", temperature, density, 4640.64))
    print("O II 4614:", rc.calc_emiss_rl("o_ii", temperature, density, 4613.68))
    print("Ne II 3777:", rc.calc_emiss_rl("ne_ii", temperature, density, 3777.14))

    print("He I abundance:", rc.calc_abund_rl(
        "he_i", temperature, density, 4471.50, line_flux=np.float64(2.104)
    ))
    print("He II abundance:", rc.calc_abund_rl(
        "he_ii", temperature, density, 4686.0, line_flux=np.float64(135.833)
    ))

    print("He I wavelengths:", rc.get_rl_wavelengths("he_i")[:5])
    print("He II wavelengths:", rc.get_rl_wavelengths("he_ii")[:5])
    print("C II wavelengths:", rc.get_rl_wavelengths("c_ii")[:5])


if __name__ == "__main__":
    main()
