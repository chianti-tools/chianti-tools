#!/usr/bin/env python3
"""EQUIB/pyEQUIB-like CEL diagnostics using bundled roots."""

from __future__ import annotations

import numpy as np
import chianti_tools as ct


def main() -> None:
    temperature = ct.calc_temperature(
        "s_ii",
        line_flux_ratio=np.float64(10.753),
        density=np.float64(2550.0),
        upper_levels="1,2,1,3/",
        lower_levels="1,5/",
        level_num=5,
    )
    print("Electron Temperature:", temperature)

    density = ct.calc_density(
        "s_ii",
        line_flux_ratio=np.float64(1.506),
        temperature=np.float64(7000.0),
        upper_levels="1,2/",
        lower_levels="1,3/",
        level_num=5,
    )
    print("Electron Density:", density)

    emis = ct.calc_emissivity(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        atomic_levels="3,4/",
        level_num=5,
    )
    print("Emissivity(O III 5007):", emis)

    pop = ct.calc_populations(
        "s_ii",
        temperature=np.float64(10000.0),
        density=np.float64(1000.0),
        level_num=5,
    )
    print("Populations:", pop)

    ncrit = ct.calc_crit_density(
        "s_ii",
        temperature=np.float64(10000.0),
        level_num=5,
    )
    print("Critical Densities:", ncrit)

    abundance = ct.calc_abundance(
        "o_iii",
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        line_flux=np.float64(1200.0),
        atomic_levels="3,4/",
        level_num=5,
    )
    print("N(O^2+)/N(H+):", abundance)


if __name__ == "__main__":
    main()
