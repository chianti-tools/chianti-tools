from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from chianti_tools import pie
from test_v03114_pie_icfs_auto_teff import _patch_lightweight_icf


def test_pie_icf_from_oxygen_does_not_reference_stale_he2_value(monkeypatch):
    recorded = _patch_lightweight_icf(monkeypatch)

    def fake_hybrid(**kwargs):
        assert "o_plus" not in kwargs
        assert "he_plus" not in kwargs
        assert kwargs["o_plusplus"] == pytest.approx(1.45255e-4)
        assert kwargs["he_plusplus"] == pytest.approx(1.028380e-1)
        return SimpleNamespace(
            teff=187065.0,
            status="hybrid_emis_failed_ionic_logu_failed",
            success=False,
            logu=float("nan"),
            logu_low=float("nan"),
            logu_high=float("nan"),
            weight_high=float("nan"),
        )

    monkeypatch.setattr(pie, "calc_teff_hybrid", fake_hybrid)

    res = pie.calc_icfs(
        te=14220.0,
        ne=1800.0,
        o_plus=4.92764e-5,
        o_plusplus=1.45255e-4,
        he_plus=4.571410e-2,
        he_plusplus=1.028380e-1,
        elements=("O", "N"),
    )

    assert recorded["teff"] == pytest.approx(187065.0)
    assert recorded["he_plusplus"] == pytest.approx(1.028380e-1)
    assert res.diagnostics["auto_teff"]["teff"] == pytest.approx(187065.0)


def test_pie_icfs_auto_teff_example_uses_pb6_benchmark_temperature():
    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "pie_icfs_auto_teff.py").read_text(encoding="utf-8")
    assert "te = 14220.0" in text
    assert "about 1.87e5 K" in text
