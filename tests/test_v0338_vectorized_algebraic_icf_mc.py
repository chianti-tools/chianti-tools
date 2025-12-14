from __future__ import annotations

import math

from chianti_tools import icf


PB6 = dict(
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    s_plus=3.86842e-7,
    s_plusplus=2.22875e-6,
)


def test_classic_calc_icfs_mc_uses_vectorized_backend_and_keeps_cl_fe():
    result = icf.calc_icfs(
        scheme="classic",
        error_method="mc",
        nsample=512,
        seed=1,
        sample_distribution="uniform",
        o_plus_err=1.0e-6,
        o_plusplus_err=2.0e-6,
        he_plus_err=1.0e-3,
        he_plusplus_err=1.0e-3,
        s_plus_err=1.0e-8,
        s_plusplus_err=1.0e-7,
        **PB6,
    )
    assert result.diagnostics["mc_backend"] == "vectorized_algebraic"
    assert result.icf["O"].n == 512
    assert "Cl" in result.icf
    assert "Fe" in result.icf
    deterministic = icf.calc_icfs(scheme="classic", **PB6)
    assert math.isclose(result.icf["O"].median, float(deterministic.icf["O"]), rel_tol=0.03)
    assert math.isclose(result.icf["Cl"].median, float(deterministic.icf["Cl"]), rel_tol=0.08)


def test_dms14_calc_icfs_mc_uses_vectorized_backend():
    result = icf.calc_icfs(
        scheme="DMS14",
        error_method="mc",
        nsample=512,
        seed=2,
        sample_distribution="normal",
        o_plus_err=1.0e-6,
        o_plusplus_err=2.0e-6,
        he_plus_err=1.0e-3,
        he_plusplus_err=1.0e-3,
        **PB6,
    )
    assert result.diagnostics["mc_backend"] == "vectorized_algebraic"
    assert "Fe" not in result.icf
    assert set(["O", "N", "Ne", "S", "Cl", "Ar", "C"]).issubset(result.icf)
    deterministic = icf.calc_icfs(scheme="DMS14", **PB6)
    assert math.isclose(result.icf["O"].median, float(deterministic.icf["O"]), rel_tol=0.03)
    assert math.isclose(result.icf["Cl"].median, float(deterministic.icf["Cl"]), rel_tol=0.08)
