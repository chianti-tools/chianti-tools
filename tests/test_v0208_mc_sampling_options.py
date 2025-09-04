import numpy as np

from chianti_tools import diagnostics as diag


def test_percentiles_from_ci():
    assert diag._percentiles_from_ci(68) == (16.0, 50.0, 84.0)
    assert diag._percentiles_from_ci(90) == (5.0, 50.0, 95.0)


def test_draw_flux_samples_uniform_respects_bounds():
    rng = np.random.default_rng(123)
    nominal, ratios = diag._draw_flux_samples(
        "5007/4861",
        {"5007": (100.0, 10.0, 20.0), "4861": (50.0, 5.0, 5.0)},
        500,
        rng,
        sample_distribution="uniform",
    )
    assert np.isclose(nominal, 2.0)
    assert np.all(np.isfinite(ratios))
    assert np.nanmin(ratios) > 0.0


def test_summarize_samples_ci90():
    samples = np.arange(100.0)
    res = diag._summarize_samples(samples, ci=90)
    assert np.isclose(res.value, 49.5)
    assert np.isclose(res.err_minus, 44.55)
    assert np.isclose(res.err_plus, 44.55)
    assert res.info is None
