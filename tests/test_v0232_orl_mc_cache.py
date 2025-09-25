from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import pytest

from chianti_tools import rc


def _load_orl_example_module():
    path = Path(__file__).resolve().parents[1] / "examples" / "orl_abundance_monte_carlo.py"
    spec = importlib.util.spec_from_file_location("orl_abundance_monte_carlo_example", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_he_ii_cache_uses_native_case_b_sh95_grid(monkeypatch):
    mod = _load_orl_example_module()
    calls = []

    def fake_read_he_ii_aeff(*args, **kwargs):
        calls.append(kwargs)
        assert kwargs.get("case") == "b"
        assert kwargs.get("atomneb_compatible", False) is False
        return {"aeff": "SH95_GRID", "temperature": "T", "density": "NE", "atomneb_compatible": False}

    monkeypatch.setattr(rc, "read_he_ii_aeff", fake_read_he_ii_aeff)
    line = mod.ORLLine("He++", 4686.0, 0.40, 0.03, source="SH95", label="He II 4686")
    cache = mod._prepare_orl_line_cache(line, h_i_aeff_data="HBETA", o_ii_source="SSB17", n_ii_source="FSL13")

    assert calls
    assert cache.kwargs["he_ii_aeff_data"]["aeff"] == "SH95_GRID"
    assert cache.kwargs["h_i_aeff_data"] == "HBETA"


def test_cached_orl_nominal_check_accepts_matching_paths(monkeypatch):
    mod = _load_orl_example_module()

    def fake_calc_abund_rl(*args, **kwargs):
        # Direct and cached calls intentionally return the same value.
        return 1.234e-4

    monkeypatch.setattr(rc, "calc_abund_rl", fake_calc_abund_rl)
    line = mod.ORLLine("O++", 4649.13, 1.20, 0.10, source="SSB17", label="O II 4649")
    cache = mod.ORLLineCache(source="SSB17", kwargs={"o_ii_rc_data": object(), "h_i_aeff_data": object()})

    direct, cached, diff = mod._check_cached_abundance_matches_direct(
        line,
        temperature=10000.0,
        density=5000.0,
        hbeta_flux=100.0,
        cache=cache,
    )
    assert direct == pytest.approx(cached)
    assert diff == pytest.approx(0.0)


def test_cached_orl_nominal_check_raises_on_mismatch(monkeypatch):
    mod = _load_orl_example_module()
    calls = {"n": 0}

    def fake_calc_abund_rl(*args, **kwargs):
        calls["n"] += 1
        return 1.0 if calls["n"] == 1 else 1.1

    monkeypatch.setattr(rc, "calc_abund_rl", fake_calc_abund_rl)
    line = mod.ORLLine("He++", 4686.0, 0.40, 0.03, source="SH95", label="He II 4686")
    cache = mod.ORLLineCache(source="SH95", kwargs={"he_ii_aeff_data": object(), "h_i_aeff_data": object()})

    with pytest.raises(RuntimeError, match="Cached ORL abundance path disagrees"):
        mod._check_cached_abundance_matches_direct(
            line,
            temperature=10000.0,
            density=5000.0,
            hbeta_flux=100.0,
            cache=cache,
        )
