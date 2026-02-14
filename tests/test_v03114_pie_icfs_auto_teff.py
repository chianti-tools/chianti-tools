from __future__ import annotations

from types import SimpleNamespace

import pytest

from chianti_tools import icf, pie


def _patch_lightweight_icf(monkeypatch):
    recorded = {}

    def fake_solver_kwargs(**kwargs):
        return {"pie_backend": "python", "family_backend": "python"}

    def fake_pie_icf_from_oxygen(**kwargs):
        recorded.update(kwargs)
        return SimpleNamespace(
            two_zone_model={
                "available": True,
                "n_valid": 1,
                "mode": "solve_o_he_family",
                "representative": {
                    "logu_low": -4.2,
                    "logu_high": -2.4,
                    "weight_high": 0.7,
                    "weight_low": 0.3,
                    "icfs": {"O": 1.1, "N": 3.0},
                },
            }
        )

    monkeypatch.setattr(pie, "_solver_kwargs", fake_solver_kwargs)
    monkeypatch.setattr(pie, "pie_icf_from_oxygen", fake_pie_icf_from_oxygen)
    monkeypatch.setattr(pie, "result_to_dict", lambda res: {"patched": True})
    return recorded


def test_pie_calc_icfs_estimates_teff_when_missing(monkeypatch):
    recorded = _patch_lightweight_icf(monkeypatch)

    def fake_hybrid(**kwargs):
        assert kwargs["te"] == 10000.0
        assert kwargs["ne"] == 1800.0
        assert kwargs["o_plus"] == pytest.approx(4.9e-5)
        assert kwargs["o_plusplus"] == pytest.approx(1.45e-4)
        assert kwargs["he_plus"] == pytest.approx(4.6e-2)
        assert kwargs["he_plusplus"] == pytest.approx(1.0e-1)
        return SimpleNamespace(
            teff=222000.0,
            status="hybrid_twozone_ionic_logu_constrained",
            success=True,
            logu=-3.0,
            logu_low=-4.2,
            logu_high=-2.4,
            weight_high=0.7,
        )

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    res = pie.calc_icfs(
        ne=1800.0,
        o_plus=4.9e-5,
        o_plusplus=1.45e-4,
        he_plus=4.6e-2,
        he_plusplus=1.0e-1,
        elements=("O", "N"),
    )

    assert recorded["teff"] == pytest.approx(222000.0)
    assert recorded["te"] == pytest.approx(10000.0)
    assert res.icf["O"].value == pytest.approx(1.1)
    assert res.two_zone.logu_low == pytest.approx(-4.2)
    assert res.diagnostics["auto_teff"]["teff_source"] == "calc_teff_hybrid"
    assert res.diagnostics["auto_teff"]["teff"] == pytest.approx(222000.0)


def test_pie_calc_icfs_requires_ne_when_teff_missing(monkeypatch):
    _patch_lightweight_icf(monkeypatch)
    with pytest.raises(ValueError, match="ne is required"):
        pie.calc_icfs(
            o_plus=4.9e-5,
            o_plusplus=1.45e-4,
            he_plus=4.6e-2,
            he_plusplus=1.0e-1,
        )


def test_icf_calc_icfs_pie_allows_missing_teff(monkeypatch):
    recorded = {}

    def fake_pie_calc_icfs(**kwargs):
        recorded.update(kwargs)
        return "pie-result"

    monkeypatch.setattr(pie, "calc_icfs", fake_pie_calc_icfs)

    res = icf.calc_icfs(
        scheme="pie",
        ne=1800.0,
        o_plus=4.9e-5,
        o_plusplus=1.45e-4,
        he_plus=4.6e-2,
        he_plusplus=1.0e-1,
    )

    assert res == "pie-result"
    assert recorded["teff"] is None
    assert recorded["te"] == pytest.approx(10000.0)
    assert recorded["ne"] == pytest.approx(1800.0)
