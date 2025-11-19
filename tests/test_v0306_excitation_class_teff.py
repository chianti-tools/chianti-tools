
import math

import chianti_tools as ct
from chianti_tools import diagnostics, icf


def test_calc_ec_dm90_low_branch():
    result = diagnostics.calc_ec(hbeta=100.0, oiii_5007=600.0, method="DM90", return_info=True)
    assert math.isclose(result.value, 2.7)
    assert result.info["branch"] == "low"


def test_calc_ec_dm90_high_branch():
    result = diagnostics.calc_ec(hbeta=100.0, oiii_5007=1200.0, heii_4686=20.0, method="DM91", return_info=True)
    expected = 5.54 * (0.20 + 0.78)
    assert math.isclose(result.value, expected)
    assert result.info["branch"] == "high"


def test_calc_ec_rp10_high_branch_uses_oiii_sum():
    result = diagnostics.calc_ec(
        hbeta=100.0,
        oiii_5007=1200.0,
        oiii_4959=400.0,
        heii_4686=20.0,
        method="RP10",
        return_info=True,
    )
    expected = 5.54 * (0.20 + math.log10(16.0))
    assert math.isclose(result.value, expected)
    assert result.info["method"] == "RP10"


def test_calc_ec_uses_4959_when_5007_missing():
    result = diagnostics.calc_ec(hbeta=100.0, oiii_4959=200.0, method="DM90", return_info=True)
    assert math.isclose(result.value, 0.45 * 2.98 * 200.0 / 100.0)
    assert "Estimated" in result.info["note"]


def test_calc_teff_from_ec():
    teff = diagnostics.calc_teff(ec=2.0)
    expected = 10 ** (4.439 + 0.1174 * 2.0 - 0.00172 * 4.0)
    assert math.isclose(teff, expected)


def test_top_level_and_icf_wrappers():
    assert math.isclose(ct.calc_ec(hbeta=100.0, oiii_5007=600.0), 2.7)
    assert math.isclose(icf.calc_ec(hbeta=100.0, oiii_5007=600.0), 2.7)
    assert math.isclose(icf.calc_teff(ec=2.0), diagnostics.calc_teff(ec=2.0))
