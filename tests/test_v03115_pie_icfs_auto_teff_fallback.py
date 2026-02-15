from __future__ import annotations

import math
from types import SimpleNamespace

import pytest

from chianti_tools import pie

from test_v03114_pie_icfs_auto_teff import _patch_lightweight_icf


def test_pie_calc_icfs_auto_teff_uses_initial_when_final_is_nan(monkeypatch):
    recorded = _patch_lightweight_icf(monkeypatch)

    def fake_hybrid(**kwargs):
        return SimpleNamespace(
            teff=math.nan,
            teff_bb=math.nan,
            teff_initial=187000.0,
            teff_o3=86828.0,
            teff_heii=300000.0,
            status="hybrid_emis_failed_ionic_logu_failed",
            success=False,
            logu=math.nan,
            logu_low=math.nan,
            logu_high=math.nan,
            weight_high=math.nan,
        )

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    res = pie.calc_icfs(
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        elements=("O", "N"),
    )

    assert recorded["teff"] == pytest.approx(187000.0)
    assert res.diagnostics["auto_teff"]["teff_candidate_source"] == "teff_initial"
    assert res.diagnostics["auto_teff"]["status"] == "hybrid_emis_failed_ionic_logu_failed"


def test_pie_calc_icfs_auto_teff_uses_split_when_needed(monkeypatch):
    recorded = _patch_lightweight_icf(monkeypatch)

    def fake_hybrid(**kwargs):
        return SimpleNamespace(
            teff=math.nan,
            teff_bb=math.nan,
            teff_initial=math.nan,
            teff_o3=90000.0,
            teff_heii=250000.0,
            status="hybrid_emis_failed_ionic_logu_failed",
            success=False,
            logu=math.nan,
            logu_low=math.nan,
            logu_high=math.nan,
            weight_high=math.nan,
        )

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    pie.calc_icfs(
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        elements=("O", "N"),
    )

    assert recorded["teff"] == pytest.approx(math.sqrt(90000.0 * 250000.0))


def test_pie_icfs_auto_teff_example_imports_and_contains_no_explicit_teff():
    from pathlib import Path

    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "pie_icfs_auto_teff.py").read_text(encoding="utf-8")
    assert "pie.calc_icfs(" in text
    assert "auto Teff" in text
    call_block = text.split("res = pie.calc_icfs(", 1)[1].split(")", 1)[0]
    assert "teff=" not in call_block
