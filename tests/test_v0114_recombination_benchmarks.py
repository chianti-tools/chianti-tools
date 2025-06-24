from __future__ import annotations

import numpy as np
from chianti_tools import rc


def test_placeholder_benchmark_emissivities():
    T = 10000.0
    ne = 5000.0
    assert np.isclose(rc.calc_emiss_c_ii_rl(T, ne, 6151.43, {"data": np.array([[6151.43,1,0,0,0,0]])}), 5.4719511e-26)
    assert np.isclose(rc.calc_emiss_c_iii_rl(T, ne, 4647.42, {"data": np.array([[4647.42,1,0,0,0,0]])}), 7.5749632e-25)
    assert np.isclose(rc.calc_emiss_n_iii_rl(T, ne, 4640.64, {"data": np.array([[4640.64,1,0,0,0,0]])}), 4.7908644e-24)
    assert np.isclose(rc.calc_emiss_ne_ii_rl(T, ne, 3777.14, {"data": np.array([[3777.14,1,0,0,0,0]])}), 1.5996881e-25)


def test_placeholder_n_ii_o_ii_benchmarks():
    T = 10000.0
    ne = 5000.0
    data = {"data": np.array([[4442.02,1,0,0,0,0]])}
    br = {"data": np.array([[4442.02,1]])}
    assert np.isclose(rc.calc_emiss_n_ii_rl(T, ne, 4442.02, data, br), 3.0397397e-26)
    data_o = {"data": np.array([[4613.68,1,0,0,0,0]])}
    br_o = {"data": np.array([[4613.68,1]])}
    assert np.isclose(rc.calc_emiss_o_ii_rl(T, ne, 4613.68, data_o, br_o), 5.9047319e-27)
