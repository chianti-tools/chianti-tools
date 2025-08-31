import numpy as np

import chianti_tools as ct
from chianti_tools import diagnostics as d


def test_diagnostic_result_float_and_array():
    res = ct.DiagnosticResult(value=10000.0, err_minus=100.0, err_plus=200.0, unit="K", samples=np.array([9900.0, 10000.0, 10200.0]))
    assert float(res) == 10000.0
    assert np.asarray(res).shape == (3,)
    assert "DiagnosticResult" in repr(res)


def test_line_flux_ratio_from_fluxes_sum_denominator():
    ratio = d._line_flux_ratio_from_fluxes(
        "4363/(4959+5007)",
        {"4363": 15.2, "4959": 430.0, "5007": 1280.0},
    )
    assert np.isclose(ratio, 15.2 / (430.0 + 1280.0))


def test_flux_sampling_is_line_flux_level_and_reproducible():
    fluxes = {"6731": (85.0, 5.0), "6716": (64.0, 4.0)}
    rng1 = np.random.default_rng(123)
    rng2 = np.random.default_rng(123)
    nominal1, samples1 = d._draw_flux_samples("6731/6716", fluxes, 32, rng1)
    nominal2, samples2 = d._draw_flux_samples("6731/6716", fluxes, 32, rng2)
    assert np.isclose(nominal1, 85.0 / 64.0)
    assert np.isclose(nominal2, nominal1)
    assert np.allclose(samples1, samples2)
    assert samples1.shape == (32,)
    assert np.nanstd(samples1) > 0.0


def test_mc_default_solver_is_cpp_fast_when_unspecified():
    name = d._normalize_diag_solver(diag_solver=None, solver=None)
    assert name == "grid"
    assert d._default_mc_diag_solver(name, error_method="mc") == "cpp_fast"
    assert d._default_mc_diag_solver("equib", diag_solver="equib", error_method="mc") == "equib"
    assert d._default_mc_diag_solver("grid", error_method=None) == "grid"
