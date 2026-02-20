from __future__ import annotations

from types import SimpleNamespace

import pytest

from chianti_tools import icf, pie
from test_v03114_pie_icfs_auto_teff import _patch_lightweight_icf


def test_pie_calc_icfs_auto_teff_emission_proxy_does_not_pass_low_ions(monkeypatch):
    _patch_lightweight_icf(monkeypatch)
    seen = {}

    def fake_hybrid(**kwargs):
        seen.update(kwargs)
        return SimpleNamespace(teff=187065.0, status="hybrid_emis_failed_missing_ionic_twozone_constraints", success=False)

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    res = pie.calc_icfs(
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        auto_teff_mode="emission_proxy",
        elements=("O",),
    )

    assert seen["o_plusplus"] == pytest.approx(1.45255e-4)
    assert seen["he_plusplus"] == pytest.approx(1.028380e-1)
    assert "o_plus" not in seen
    assert "he_plus" not in seen
    assert res.diagnostics["auto_teff"]["auto_teff_mode"] == "emission_proxy"
    assert res.diagnostics["auto_teff"]["teff"] == pytest.approx(187065.0)


def test_pie_calc_icfs_auto_teff_twozone_ionic_passes_full_ohe_set(monkeypatch):
    _patch_lightweight_icf(monkeypatch)
    seen = {}

    def fake_hybrid(**kwargs):
        seen.update(kwargs)
        return SimpleNamespace(teff=230005.0, status="hybrid_twozone_ionic_logu_constrained", success=True)

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    res = pie.calc_icfs(
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        auto_teff_mode="twozone_ionic",
        elements=("O",),
    )

    assert seen["o_plus"] == pytest.approx(4.92764e-5)
    assert seen["he_plus"] == pytest.approx(4.571410e-2)
    assert seen["o_plusplus"] == pytest.approx(1.45255e-4)
    assert seen["he_plusplus"] == pytest.approx(1.028380e-1)
    assert res.diagnostics["auto_teff"]["auto_teff_mode"] == "twozone_ionic"
    assert res.diagnostics["auto_teff"]["teff"] == pytest.approx(230005.0)


def test_icf_calc_icfs_forwards_auto_teff_mode_to_pie(monkeypatch):
    seen = {}

    def fake_pie_calc_icfs(**kwargs):
        seen.update(kwargs)
        return "pie-result"

    monkeypatch.setattr(pie, "calc_icfs", fake_pie_calc_icfs)

    assert icf.calc_icfs(
        scheme="pie",
        ne=1800.0,
        o_plus=4.9e-5,
        o_plusplus=1.45e-4,
        he_plus=4.6e-2,
        he_plusplus=1.0e-1,
        auto_teff_mode="twozone_ionic",
    ) == "pie-result"
    assert seen["auto_teff_mode"] == "twozone_ionic"


def test_pie_icfs_auto_teff_example_prints_both_modes():
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "pie_icfs_auto_teff.py").read_text(encoding="utf-8")
    assert 'auto_teff_mode="twozone_ionic"' in text
    assert 'auto_teff_mode="emission_proxy"' in text
    assert "Mode 1: two-zone ionic" in text
    assert "Mode 2: emission-proxy" in text
