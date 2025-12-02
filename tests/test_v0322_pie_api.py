from __future__ import annotations

from pathlib import Path

import pytest

from chianti_tools import pie

ROOT = Path(__file__).resolve().parents[1]
ATOMIC = ROOT / "atomic"


def test_pie_calc_icfs_pb6_deterministic_cpp():
    result = pie.calc_icfs(
        teff=103000.0,
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        atomic_data_root=ATOMIC,
        solver="cpp",
    )
    assert result.two_zone.n_valid >= 1
    assert result.icf["O"].value == pytest.approx(2.27195, rel=2e-4)
    assert result.icf["Ne"].value == pytest.approx(1.98049, rel=2e-4)


def test_pie_calc_ion_fractions_element_and_ion_agree():
    fractions = pie.calc_ion_fractions(
        "O",
        te=11300.0,
        ne=1800.0,
        teff=103000.0,
        logu=-3.5,
        atomic_data_root=ATOMIC,
        solver="cpp",
    )
    f_oiii = pie.calc_ion_fractions(
        "O III",
        te=11300.0,
        ne=1800.0,
        teff=103000.0,
        logu=-3.5,
        atomic_data_root=ATOMIC,
        solver="cpp",
    )
    assert sum(fractions.values()) == pytest.approx(1.0, rel=1e-12, abs=1e-12)
    assert f_oiii == pytest.approx(fractions["O III"], rel=1e-12)


def test_pie_calc_icfs_mc_solution_resample_small():
    result = pie.calc_icfs(
        teff=103000.0,
        te=11300.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        o_plus_err=2.5e-6,
        o_plusplus_err=7.3e-6,
        he_plus_err=2.3e-3,
        he_plusplus_err=5.1e-3,
        teff_err=0.0,
        te_err=0.0,
        ne_err=0.0,
        atomic_data_root=ATOMIC,
        error_method="mc",
        mc_mode="solution_resample",
        calib_nsample=8,
        nsample=20,
        seed=123,
        solver="cpp",
    )
    assert set(result.icf) >= {"O", "N", "Ne", "S", "Cl", "Ar"}
    assert result.icf["O"].median is not None
    assert result.icf["O"].lower < result.icf["O"].upper
    assert result.timing and result.timing["runtime_s"] >= 0.0
