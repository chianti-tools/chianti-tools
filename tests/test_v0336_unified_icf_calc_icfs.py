from __future__ import annotations

import math

import pytest

from chianti_tools import icf


PB6 = dict(
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
)


def test_calc_icfs_classic_returns_oxygen_based_icfs():
    result = icf.calc_icfs(scheme="classic", **PB6)
    assert set(["O", "N", "Ne", "S", "Ar", "C", "Fe"]).issubset(result.icf)

    o_total = icf.calc_o_abundance(ions=PB6).value
    assert math.isclose(float(result.icf["O"]), o_total / (PB6["o_plus"] + PB6["o_plusplus"]), rel_tol=1e-12)
    assert math.isclose(float(result.icf["N"]), o_total / PB6["o_plus"], rel_tol=1e-12)
    assert math.isclose(float(result.icf["Ne"]), o_total / PB6["o_plusplus"], rel_tol=1e-12)
    assert math.isclose(float(result.icf["Ar"]), 1.0 / (1.0 - PB6["o_plus"] / o_total), rel_tol=1e-12)
    assert result.two_zone.mode == "algebraic_icf"


def test_calc_icfs_dms14_matches_element_helpers():
    result = icf.calc_icfs(scheme="DMS14", **PB6)
    assert set(["O", "N", "Ne", "S", "Cl", "Ar", "C"]).issubset(result.icf)
    templates = {
        "O": {},
        "N": {"N+": 1.0},
        "Ne": {"Ne++": 1.0},
        "S": {"S+": 1.0, "S++": 1.0},
        "Cl": {"Cl++": 1.0},
        "Ar": {"Ar++": 1.0},
        "C": {"C++": 1.0},
    }
    for elem in ["O", "N", "Ne", "S", "Cl", "Ar", "C"]:
        helper = icf.calc_element_abundance(elem, {**PB6, **templates[elem]}, scheme="DMS14")
        assert math.isclose(float(result.icf[elem]), helper.icf, rel_tol=1e-12)
    assert "omega" in result.diagnostics
    assert "upsilon" in result.diagnostics


def test_calc_icfs_classic_mc_is_fast_and_keeps_samples_when_requested():
    result = icf.calc_icfs(
        scheme="classic",
        error_method="mc",
        nsample=128,
        seed=123,
        sample_distribution="uniform",
        o_plus_err=1.0e-6,
        o_plusplus_err=2.0e-6,
        he_plus_err=1.0e-3,
        he_plusplus_err=1.0e-3,
        return_samples=True,
        **PB6,
    )
    assert result.icf["O"].n == 128
    assert result.icf["O"].lower < result.icf["O"].median < result.icf["O"].upper
    assert result.samples is not None
    assert len(result.samples) == 128


def test_calc_icfs_pie_delegates_to_pie_module(monkeypatch):
    calls = {}

    class FakeResult:
        pass

    fake = FakeResult()

    def fake_calc_icfs(**kwargs):
        calls.update(kwargs)
        return fake

    import chianti_tools.pie as pie

    monkeypatch.setattr(pie, "calc_icfs", fake_calc_icfs)
    result = icf.calc_icfs(
        scheme="pie",
        teff=103000.0,
        ne=1800.0,
        o_plus=PB6["o_plus"],
        o_plusplus=PB6["o_plusplus"],
        he_plus=PB6["he_plus"],
        he_plusplus=PB6["he_plusplus"],
        error_method="mc",
        solver="cpp",
    )
    assert result is fake
    assert calls["te"] == 10000.0
    assert calls["teff"] == 103000.0
    assert calls["ne"] == 1800.0
    assert calls["solver"] == "cpp"
    assert calls["mc_mode"] == "solution_resample"
    assert calls["error_method"] == "mc"


def test_calc_icfs_pie_requires_ne_but_allows_auto_teff(monkeypatch):
    with pytest.raises(ValueError, match="ne is required"):
        icf.calc_icfs(scheme="pie", teff=103000.0, **PB6)

    calls = {}
    fake = object()

    def fake_calc_icfs(**kwargs):
        calls.update(kwargs)
        return fake

    import chianti_tools.pie as pie

    monkeypatch.setattr(pie, "calc_icfs", fake_calc_icfs)
    result = icf.calc_icfs(scheme="pie", ne=1800.0, **PB6)
    assert result is fake
    assert calls["teff"] is None
    assert calls["te"] == 10000.0
    assert calls["ne"] == 1800.0
