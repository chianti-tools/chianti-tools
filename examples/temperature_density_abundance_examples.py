#!/usr/bin/env python3
"""PyEQUIB-like diagnostic examples with chianti_tools."""

from __future__ import annotations

import os
import numpy as np
import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    ct.set_root(os.environ.get("CHIANTI_ROOT", "../chianti11"))
    rc.set_rc_root(os.environ.get("RC_ROOT", "../rc_data"))

    # Example data. Replace level strings and ratios with the diagnostic you need.
    s_ii_elj = ct.read_elj("s_ii", level_num=5)
    s_ii_aij = ct.read_aij("s_ii", level_num=5)
    s_ii_omij = ct.read_omij("s_ii", level_num=5)

    o_iii_elj = ct.read_elj("o_iii", level_num=5)
    o_iii_aij = ct.read_aij("o_iii", level_num=5)
    o_iii_omij = ct.read_omij("o_iii")

    hi_rc_data = rc.read_h_i_aeff()  # default SH95 case B

    temperature = ct.calc_temperature(
        line_flux_ratio=np.float64(10.753),
        density=np.float64(2550.0),
        upper_levels="1,2,1,3/",
        lower_levels="1,5/",
        elj_data=s_ii_elj,
        omij_data=s_ii_omij,
        aij_data=s_ii_aij,
        level_num=5,
    )
    print("Electron Temperature:", temperature)

    density = ct.calc_density(
        line_flux_ratio=np.float64(1.506),
        temperature=np.float64(7000.0),
        upper_levels="1,2/",
        lower_levels="1,3/",
        elj_data=s_ii_elj,
        omij_data=s_ii_omij,
        aij_data=s_ii_aij,
        level_num=5,
    )
    print("Electron Density:", density)

    emis = ct.calc_emissivity(
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        atomic_levels="3,4/",
        elj_data=o_iii_elj,
        omij_data=o_iii_omij,
        aij_data=o_iii_aij,
    )
    print("Emissivity(O III 5007):", emis)

    abundance = ct.calc_abundance(
        temperature=np.float64(10000.0),
        density=np.float64(5000.0),
        line_flux=np.float64(1200.0),
        atomic_levels="3,4/",
        elj_data=o_iii_elj,
        omij_data=o_iii_omij,
        aij_data=o_iii_aij,
        h_i_aeff_data=hi_rc_data,
    )
    print("N(O^2+)/N(H+):", abundance)

    populations = ct.calc_populations(
        temperature=np.float64(10000.0),
        density=np.float64(1000.0),
        elj_data=s_ii_elj,
        omij_data=s_ii_omij,
        aij_data=s_ii_aij,
    )
    print("Populations:", populations)

    ncrit = ct.calc_crit_density(
        temperature=np.float64(10000.0),
        elj_data=s_ii_elj,
        omij_data=s_ii_omij,
        aij_data=s_ii_aij,
    )
    print("Critical Densities:", ncrit)


if __name__ == "__main__":
    main()
