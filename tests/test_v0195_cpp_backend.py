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
