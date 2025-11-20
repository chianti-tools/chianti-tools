
import importlib.util
import math
from pathlib import Path

import chianti_tools as ct
from chianti_tools import diagnostics, icf


def test_calc_teff_ec_returns_tuple():
    teff, ec = diagnostics.calc_teff_ec(hbeta=100.0, oiii_5007=600.0, method="DM90")
    assert math.isclose(ec, 2.7)
    assert math.isclose(teff, diagnostics.calc_teff(ec=2.7))


def test_calc_teff_ec_return_info():
    result = diagnostics.calc_teff_ec(hbeta=100.0, oiii_5007=1200.0, heii_4686=20.0, method="DM90", return_info=True)
    assert result.unit == "K"
    assert "ec" in result.info
    assert result.info["ec_info"]["branch"] == "high"


def test_top_level_and_icf_calc_teff_ec():
    expected = diagnostics.calc_teff_ec(hbeta=100.0, oiii_5007=600.0)
    assert ct.calc_teff_ec(hbeta=100.0, oiii_5007=600.0) == expected
    assert icf.calc_teff_ec(hbeta=100.0, oiii_5007=600.0) == expected


def test_suwt2_example_reproduces_reported_ec_values():
    path = Path("examples/suwt2_excitation_teff.py")
    spec = importlib.util.spec_from_file_location("suwt2_excitation_teff", path)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    teff_dm, ec_dm = diagnostics.calc_teff_ec(method="DM90", **module.SUWT2_TOTAL_OBSERVED)
    teff_rp, ec_rp = diagnostics.calc_teff_ec(method="RP10", **module.SUWT2_TOTAL_OBSERVED)
    assert abs(ec_dm - 6.6) < 0.2
    assert abs(teff_dm / 1000.0 - 143.0) < 6.0
    assert abs(ec_rp - 7.8) < 0.2
    assert abs(teff_rp / 1000.0 - 177.0) < 5.0
