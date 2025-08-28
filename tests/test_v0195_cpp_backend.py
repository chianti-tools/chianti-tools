from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from chianti_tools import cpp_backend
from chianti_tools.solver import _solve_populations_numpy_from_rates, _solve_populations_from_rates


def test_auto_population_solver_falls_back_or_uses_cpp():
    rates = np.array(
        [
            [0.0, 2.0, 0.0],
            [1.0, 0.0, 3.0],
            [0.5, 4.0, 0.0],
        ],
        dtype=float,
    )
    pop_numpy = _solve_populations_numpy_from_rates(rates)
    pop_auto = _solve_populations_from_rates(rates, solver="auto")
    assert np.allclose(pop_auto, pop_numpy, rtol=1e-11, atol=1e-13)
    assert np.isclose(pop_auto.sum(), 1.0)


def test_cpp_backend_requires_library_when_missing_or_matches_numpy_when_available():
    rates = np.array(
        [
            [0.0, 2.0, 0.0],
            [1.0, 0.0, 3.0],
            [0.5, 4.0, 0.0],
        ],
        dtype=float,
    )
    pop_numpy = _solve_populations_numpy_from_rates(rates)
    if cpp_backend.find_library_path() is None:
        with pytest.raises((FileNotFoundError, OSError, ImportError)):
            cpp_backend.load_library()
        return
    pop_cpp = cpp_backend.solve_populations_from_rates(rates)
    assert np.allclose(pop_cpp, pop_numpy, rtol=1e-11, atol=1e-13)


def test_cpp_source_and_build_script_are_packaged():
    root = Path(__file__).resolve().parents[1]
    assert (root / "src" / "chianti_tools" / "cpp" / "ct_populations.cpp").exists()
    assert (root / "src" / "chianti_tools" / "cpp" / "build_lib.sh").exists()


def test_cpp_makefile_is_packaged():
    root = Path(__file__).resolve().parents[1]
    assert (root / "src" / "chianti_tools" / "cpp" / "Makefile").exists()


def test_cpp_density_solver_matches_two_level_analytic_solution_when_available():
    if cpp_backend.find_library_path() is None:
        pytest.skip("C++ backend library not built")
    # Two-level toy system:
    #   level 1 -> 0 radiative rate A=1
    #   collisional excitation 0 -> 1: ne * 0.01
    #   collisional de-excitation 1 -> 0: ne * 0.005
    # The population ratio p1/p0 = 0.01 ne / (1 + 0.005 ne).
    # For target p1/p0 = 0.5, ne = 66.666666...
    radiative = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=float)
    coll = np.array([[0.0, 0.01], [0.005, 0.0]], dtype=float)
    num = np.array([0.0, 1.0], dtype=float)
    den = np.array([1.0, 0.0], dtype=float)
    ne, ratio = cpp_backend.solve_density_equib(
        radiative,
        coll,
        num,
        den,
        target_ratio=0.5,
        density_min=1.0,
        density_max=1.0e4,
        density_guess=100.0,
        n_sample=4,
        n_iter=12,
    )
    assert np.isclose(ne, 66.6666667, rtol=1e-2)
    assert np.isclose(ratio, 0.5, rtol=1e-2)


def test_cpp_backend_temperature_symbol_if_built():
    from chianti_tools import cpp_backend
    try:
        lib = cpp_backend.load_library()
    except Exception:
        return
    assert hasattr(lib, "ct_solve_temperature_equib")


def test_cpp_mc_symbols_if_built():
    try:
        lib = cpp_backend.load_library()
    except Exception:
        return
    assert hasattr(lib, "ct_solve_temperature_mc")
    assert hasattr(lib, "ct_solve_density_mc")
