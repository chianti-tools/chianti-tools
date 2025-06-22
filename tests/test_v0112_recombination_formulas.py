from __future__ import annotations

import numpy as np

from chianti_tools import rc
from chianti_tools.diagnostics import hbeta_emissivity_from_sh95


def test_find_aeff_sh95_column_hbeta_and_heii():
    assert rc.find_aeff_sh95_column(4, 2, 25) == 298
    assert rc.find_aeff_sh95_column(4, 3, 25) == 299


def test_hbeta_compact_column_uses_py_equib_index():
    temps = np.array([10000.0])
    dens = np.array([4.0])  # log10(ne)
    aeff = np.zeros((1, 300))
    aeff[0, 293] = 2.2e-26
    aeff[0, 295] = 1.237e-25
    data = {"temperature": temps, "density": dens, "aeff": aeff}
    assert np.isclose(hbeta_emissivity_from_sh95(data, 10000.0, 5000.0), 1.237e-25)


def test_he_i_log_emissivity_grid():
    # Minimal PFSD12-like table with one line value in log10 emissivity.
    arr = np.zeros((294, 46))
    # Fill all grid points so bilinear interpolation at exact 10000/log(5000)
    # has valid surrounding data.
    k = 0
    for T in 1000.0 * (np.arange(21) + 5):
        for ne_log in np.arange(14) + 1:
            arr[k, 0] = T
            arr[k, 1] = 10.0 ** ne_log
            arr[k, 11] = -25.0  # linenum=10 -> line1+2=11
            k += 1
    assert np.isclose(rc.calc_emiss_he_i_rl(10000.0, 5000.0, 10, arr), 1e-25)


def test_cii_formula_smoke():
    data = {"wavelength": np.array([6151.43]), "a": np.array([1.0]), "b": np.array([0.0]), "c": np.array([0.0]), "d": np.array([0.0]), "f": np.array([0.0])}
    val = rc.calc_emiss_c_ii_rl(10000.0, 5000.0, 6151.43, data)
    assert np.isfinite(val) and val > 0
