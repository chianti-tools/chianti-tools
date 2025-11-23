
from pathlib import Path

import numpy as np

from chianti_tools import cie


FIXTURE_ROOT = Path("tests/data/ioneq_versions/chianti11")


def test_fit_method_returns_normalized_stage_grid():
    grid = cie.calc_fit_fraction_grid_for_z(8, 1.0e5)
    assert grid.shape == (9,)
    assert np.isclose(np.sum(grid), 1.0)
    assert np.all(grid >= 0.0)


def test_calc_ion_fraction_fit_scalar_array_and_alias():
    scalar = cie.calc_ion_fraction("O III", 1.0e5, method="fit")
    alias = cie.calc_ion_fraction("O III", 1.0e5, method="analytic")
    arr = cie.calc_ion_fraction("O III", [1.0e5, 2.0e5], method="fit")
    assert np.isfinite(scalar)
    assert np.isclose(scalar, alias)
    assert arr.shape == (2,)
    assert np.all(np.isfinite(arr))


def test_chianti_method_still_uses_ioneq():
    chianti = cie.calc_ion_fraction("O III", 1.0e5, root=FIXTURE_ROOT, method="chianti")
    default = cie.calc_ion_fraction("O III", 1.0e5, root=FIXTURE_ROOT)
    assert np.isclose(chianti, default)


def test_fit_method_return_info():
    info = cie.calc_ion_fraction("Fe XVII", 6.5, log_temperature=True, method="fit", return_info=True)
    assert info["method"] == "fit"
    assert info["z"] == 26
    assert info["stage"] == 17
    assert np.isfinite(info["fraction"])
    assert Path(info["path"]).name == "atomic"


def test_read_atomic_fit_data_has_expected_tables():
    data = cie.read_atomic_fit_data()
    assert len(data.col) > 100
    assert len(data.rr) > 100
    assert len(data.hdr) > 10
    assert len(data.ldr) > 0
