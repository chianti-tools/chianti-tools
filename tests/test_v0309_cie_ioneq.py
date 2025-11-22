
from pathlib import Path

import numpy as np

import chianti_tools as ct
from chianti_tools import cie


FIXTURES = Path("tests/data/ioneq_versions")


def _roots():
    return sorted(p for p in FIXTURES.iterdir() if p.is_dir())


def test_read_ioneq_all_supported_chianti_versions():
    roots = _roots()
    assert {p.name for p in roots} == {"chianti6", "chianti7", "chianti8", "chianti9", "chianti10", "chianti11"}
    for root in roots:
        table = cie.read_ioneq(root=root)
        assert table.n_temperature == 101
        assert table.n_elements == 30
        assert table.log_temperature[0] == 4.0
        assert table.log_temperature[-1] == 9.0
        assert len(table.fractions) >= 495
        assert table.ion_fraction(8, 3).shape == (101,)


def test_calc_ion_fraction_scalar_and_array():
    root = FIXTURES / "chianti11"
    scalar = cie.calc_ion_fraction("O III", 1.0e5, root=root)
    by_log = cie.calc_ion_fraction("o_iii", 5.0, root=root, log_temperature=True)
    assert np.isfinite(scalar)
    assert np.isclose(scalar, by_log)

    arr = cie.calc_ion_fraction("O III", [1.0e5, 2.0e5], root=root)
    assert arr.shape == (2,)
    assert np.all(np.isfinite(arr))


def test_get_ion_fraction_grid_and_info():
    root = FIXTURES / "chianti10"
    info = cie.get_ion_fraction_grid("Fe XVII", root=root, return_info=True)
    assert info["z"] == 26
    assert info["stage"] == 17
    assert info["temperature"].shape == (101,)
    assert info["fraction"].shape == (101,)

    interp = cie.calc_ion_fraction("Fe XVII", info["temperature"][20], root=root)
    assert np.isclose(interp, info["fraction"][20])


def test_out_of_range_clip_and_no_clip():
    root = FIXTURES / "chianti9"
    clipped = cie.calc_ion_fraction("H I", 1.0, root=root, clip=True)
    unclipped = cie.calc_ion_fraction("H I", 1.0, root=root, clip=False)
    assert np.isfinite(clipped)
    assert np.isnan(unclipped)


def test_top_level_exports():
    root = FIXTURES / "chianti8"
    assert np.isclose(ct.calc_cie_fraction("C IV", 1.0e5, root=root), cie.calc_ion_fraction("C IV", 1.0e5, root=root))
    assert cie.ion_to_z_stage("O III") == (8, 3, "o")
