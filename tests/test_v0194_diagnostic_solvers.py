import numpy as np
import pytest

import chianti_tools as ct
from chianti_tools import io
from chianti_tools.solver import calc_populations


def test_equib_diag_solver_matches_grid_for_o3_temperature():
    pytest.importorskip("numpy")
    try:
        grid = ct.calc_temperature(
            "o_iii",
            line_flux_ratio=0.01,
            density=1000.0,
            wave_ratio="4363/(5007+4959)",
            level_num=5,
            diag_solver="grid",
        )
        equib = ct.calc_temperature(
            "o_iii",
            line_flux_ratio=0.01,
            density=1000.0,
            wave_ratio="4363/(5007+4959)",
            level_num=5,
            diag_solver="equib",
        )
    except (FileNotFoundError, ValueError):
        pytest.skip("CHIANTI O III test data not available")
    if not (np.isfinite(grid) and np.isfinite(equib)):
        pytest.skip("O III temperature root is outside available test-data range")
    assert abs(equib - grid) / grid < 0.05


def test_solver_alias_maps_to_diag_solver():
    try:
        a = ct.calc_density(
            "s_ii",
            line_flux_ratio=1.3,
            temperature=10000.0,
            wave_ratio="6731/6716",
            level_num=5,
            diag_solver="equib",
        )
        b = ct.calc_density(
            "s_ii",
            line_flux_ratio=1.3,
            temperature=10000.0,
            wave_ratio="6731/6716",
            level_num=5,
            solver="equib",
        )
    except (FileNotFoundError, ValueError):
        pytest.skip("CHIANTI S II test data not available")
    if not (np.isfinite(a) and np.isfinite(b)):
        pytest.skip("S II density root is outside available test-data range")
    assert np.isclose(a, b)


def test_population_solver_auto_matches_numpy():
    try:
        elj = io.read_elj("o_iii", level_num=5)
        aij = io.read_aij("o_iii", level_num=5)
        omij = io.read_omij("o_iii", level_num=5)
    except (FileNotFoundError, ValueError):
        pytest.skip("CHIANTI O III test data not available")
    p_numpy = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="numpy")
    p_auto = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="auto")
    assert np.allclose(p_numpy, p_auto)


def test_population_solver_cpp_or_auto_is_clear():
    try:
        elj = io.read_elj("o_iii", level_num=5)
        aij = io.read_aij("o_iii", level_num=5)
        omij = io.read_omij("o_iii", level_num=5)
    except (FileNotFoundError, ValueError):
        pytest.skip("CHIANTI O III test data not available")
    pop_auto = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="auto")
    pop_numpy = calc_populations(10000.0, 1000.0, elj, omij, aij, nlevels=5, pop_solver="numpy")
    assert np.allclose(pop_auto, pop_numpy, rtol=1e-10, atol=1e-12)


def test_cpp_diag_solver_matches_equib_for_s2_density_when_available():
    try:
        equib = ct.calc_density(
            "s_ii",
            line_flux_ratio=1.3,
            temperature=10000.0,
            wave_ratio="6731/6716",
            level_num=5,
            diag_solver="equib",
        )
        cpp = ct.calc_density(
            "s_ii",
            line_flux_ratio=1.3,
            temperature=10000.0,
            wave_ratio="6731/6716",
            level_num=5,
            diag_solver="cpp",
            pop_solver="auto",
        )
    except (FileNotFoundError, ValueError, RuntimeError):
        pytest.skip("CHIANTI S II data or C++ density backend not available")
    if not (np.isfinite(equib) and np.isfinite(cpp)):
        pytest.skip("S II density root is outside available test-data range")
    assert abs(cpp - equib) / equib < 0.05
