from __future__ import annotations

import math

from chianti_tools import icf


PB6 = dict(
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
)
SULFUR = dict(s_plus=3.86842e-7, s_plusplus=2.22875e-6)


def test_classic_calc_icfs_skips_cl_without_sulfur_inputs():
    result = icf.calc_icfs(scheme="classic", **PB6)
    assert "Cl" not in result.icf
    assert result.validity["Cl"].eligible is False
    assert "S+" in result.validity["Cl"].reason or "S++" in result.validity["Cl"].reason


def test_classic_calc_icfs_returns_l00_cl_when_sulfur_inputs_are_supplied():
    result = icf.calc_icfs(scheme="classic", **PB6, **SULFUR)
    assert "Cl" in result.icf

    helper = icf.calc_cl_abundance(cl_plusplus=1.0, ions={**PB6, **SULFUR})
    assert math.isclose(float(result.icf["Cl"]), helper.icf, rel_tol=1e-12)
    assert "S/S++" in result.diagnostics["results"]["Cl"]["formula"]


def test_classic_calc_icfs_mc_samples_l00_cl_with_sulfur_errors():
    result = icf.calc_icfs(
        scheme="classic",
        error_method="mc",
        nsample=64,
        seed=123,
        sample_distribution="uniform",
        o_plus_err=1.0e-6,
        o_plusplus_err=2.0e-6,
        s_plus_err=1.0e-8,
        s_plusplus_err=2.0e-8,
        **PB6,
        **SULFUR,
    )
    assert "Cl" in result.icf
    assert result.icf["Cl"].n == 64
    assert result.icf["Cl"].lower < result.icf["Cl"].median < result.icf["Cl"].upper
