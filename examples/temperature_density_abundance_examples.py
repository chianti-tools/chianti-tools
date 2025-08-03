#!/usr/bin/env python3
"""Simple PyEQUIB-like temperature, density, emissivity, and abundance examples.

This example uses the compact ion-name API.  chianti-tools loads the required
CHIANTI level, A-value, and collision-strength data internally.
"""

from __future__ import annotations

import os
import numpy as np

import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    ct.set_root(os.environ.get("CHIANTI_ROOT", "../chianti"))
    rc.set_rc_root(os.environ.get("RC_ROOT", "../rc_data"))

    temperature = ct.calc_temperature(
        "s_ii",
        line_flux_ratio=np.float64(10.753),
        density=np.float64(2550.0),
        wave_ratio="(6731+6716)/4069",
        level_num=5,
    )
    print("Electron Temperature:", temperature)

    density = ct.calc_density(
        "s_ii",
        line_flux_ratio=np.float64(1.506),
        temperature=np.float64(7000.0),
        wave_ratio="6731/6716",
        level_num=5,
    )
    print("Electron Density:", density)

    # Check which transitions were matched by the wavelength shorthand.
    print("S II 6731 match:", ct.match_wavelength("s_ii", 6731, level_num=5))
    print("S II density-ratio match:", ct.match_wave_ratio("s_ii", "6731/6716", level_num=5))

    emissivity_info = ct.calc_emissivity(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        wave="5007",  # [O III] 5007, wavelength lookup resolves lower=3, upper=4
        level_num=5,
        return_info=True,
    )
    print("Emissivity(O III 5007):", emissivity_info["value"])
    print("O III 5007 match:", emissivity_info["matches"])

    abundance = ct.calc_abundance(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        line_flux=np.float64(1200.0),
        wave="5007",  # [O III] 5007 relative to H-beta=100 by default
        level_num=5,
    )
    print("N(O^2+)/N(H+):", abundance)

    populations = ct.calc_populations(
        "s_ii",
        temperature=np.float64(10000.0),
        density=np.float64(1000.0),
        level_num=5,
    )
    print("Populations:", populations)

    ncrit = ct.calc_crit_density(
        "s_ii",
        temperature=np.float64(10000.0),
        level_num=5,
    )
    print("Critical Densities:", ncrit)


if __name__ == "__main__":
    main()
