from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest


def _load_orl_example_module():
    path = Path(__file__).resolve().parents[1] / "examples" / "orl_abundance_monte_carlo.py"
    spec = importlib.util.spec_from_file_location("orl_abundance_monte_carlo_example_v034", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_vectorized_interp_matches_scalar_formula():
    mod = _load_orl_example_module()
    x_grid = np.array([0.0, 1.0, 2.0])
    y_grid = np.array([0.0, 10.0, 20.0])
    tab = np.add.outer(x_grid, 0.1 * y_grid)
    x = np.array([0.25, 0.5, 1.5])
    y = np.array([5.0, 15.0, 10.0])
    got = mod._interp2d_regular_vectorized(tab, x, y, x_grid, y_grid)
    expected = x + 0.1 * y
    assert np.allclose(got, expected)


def test_vectorized_mc_falls_back_for_unknown_source(monkeypatch):
    mod = _load_orl_example_module()
    line = mod.ORLLine("C++", 6151.43, 0.028, 0.004, source="unknown", label="C II 6151")
    cache = mod.ORLLineCache(source="unknown", kwargs={"h_i_aeff_data": object()})
    with pytest.raises(NotImplementedError):
        mod._line_emissivity_vectorized(line, cache, np.array([10000.0]), np.array([5000.0]))
