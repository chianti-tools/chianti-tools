from __future__ import annotations

import numpy as np

import chianti_tools as ct
from chianti_tools import rc


def test_he_i_temperature_ratio_round_trip():
    ratio = rc.he_i_temperature_ratio(5580.0, 1800.0, ratio="5876/4471")
    temp = rc.calc_he_i_temperature(ratio, 1800.0, ratio="5876/4471")
    assert abs(temp - 5580.0) <= 10.0


def test_he_i_temperature_supported_ratios_round_trip():
    for ratio_name in ["5876/4471", "6678/4471", "6678/5876", "7281/4471", "7281/5876", "7281/6678"]:
        ratio = rc.he_i_temperature_ratio(7000.0, 1.0e4, ratio=ratio_name)
        temp = rc.calc_he_i_temperature(ratio, 1.0e4, ratio=ratio_name)
        assert abs(temp - 7000.0) <= 10.0


def test_he_i_temperature_mc_keeps_samples():
    ratio = rc.he_i_temperature_ratio(5580.0, 1800.0, ratio="5876/4471")
    result = rc.calc_he_i_temperature(
        (ratio, 0.02 * ratio),
        (1800.0, 400.0),
        ratio="5876/4471",
        error_method="mc",
        nsample=128,
        seed=123,
        keep_samples=True,
    )
    assert result.unit == "K"
    assert result.samples is not None
    assert len(result.samples) == 128
    assert np.isfinite(result.value)


def test_he_i_temperature_line_fluxes_mc():
    ratio = rc.he_i_temperature_ratio(5580.0, 1800.0, ratio="5876/4471")
    result = rc.calc_he_i_temperature(
        density=(1800.0, 400.0),
        line_fluxes={"5876": (ratio, 0.02 * ratio), "4471": (1.0, 0.02)},
        ratio="5876/4471",
        error_method="mc",
        nsample=64,
        seed=456,
        keep_samples=False,
    )
    assert result.samples is None
    assert result.err_minus is not None
    assert result.err_plus is not None
    assert np.isfinite(result.value)
