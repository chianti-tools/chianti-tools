import numpy as np
import pytest

from chianti_tools import f90_backend
from chianti_tools.solver import _solve_populations_numpy_from_rates, _solve_populations_from_rates


def test_f90_backend_loads_or_reports_missing():
    if f90_backend.find_library_path() is None:
        with pytest.raises(FileNotFoundError):
            f90_backend.load_library()
    else:
        assert f90_backend.is_available()


def test_f90_population_solver_matches_numpy_when_available():
    if f90_backend.find_library_path() is None:
        pytest.skip("Fortran backend library is not built")
    rates = np.array([
        [0.0, 1.0, 0.0],
        [2.0, 0.0, 3.0],
        [0.5, 0.25, 0.0],
    ], dtype=float)
    ref = _solve_populations_numpy_from_rates(rates)
    got = f90_backend.solve_populations_from_rates(rates)
    assert np.allclose(got, ref, rtol=1e-12, atol=1e-12)
    got2 = _solve_populations_from_rates(rates, solver="f90")
    assert np.allclose(got2, ref, rtol=1e-12, atol=1e-12)


def test_f90_density_loop_synthetic_matches_simple_limit():
    if f90_backend.find_library_path() is None:
        pytest.skip("Fortran backend library is not built")
    # Two-level synthetic system.  The ratio uses population in level 2 over
    # population in level 1, so it rises monotonically with density.
    radiative = np.array([[0.0, 0.0], [1.0, 0.0]], dtype=float)
    coll_per_ne = np.array([[0.0, 1e-4], [1e-4, 0.0]], dtype=float)
    num = np.array([0.0, 1.0], dtype=float)
    den = np.array([1.0, 0.0], dtype=float)
    density, ratio = f90_backend.solve_density_equib(
        radiative, coll_per_ne, num, den, target_ratio=0.5,
        density_min=1.0, density_max=1e6, density_guess=1e4,
    )
    assert density > 0
    assert np.isfinite(ratio)
    assert abs(ratio - 0.5) < 1e-2


def test_f90_source_renamed_and_mc_symbols_if_built():
    root = __import__("pathlib").Path(__file__).resolve().parents[1]
    assert (root / "src" / "chianti_tools" / "f90" / "ct_populations.f90").exists()
    assert not (root / "src" / "chianti_tools" / "f90" / "ct_populations_f90.f90").exists()
    try:
        lib = f90_backend.load_library()
    except Exception:
        return
    assert hasattr(lib, "ct_f90_solve_temperature_mc")
    assert hasattr(lib, "ct_f90_solve_density_mc")
