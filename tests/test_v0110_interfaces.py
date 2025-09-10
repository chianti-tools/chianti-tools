from __future__ import annotations

import numpy as np
import pytest

import chianti_tools as ct
from chianti_tools import rc


def test_rc_download_function_is_available():
    assert hasattr(ct, "download_rc")
    assert hasattr(rc, "download_rc")
    assert hasattr(ct, "download_rc_oii")
    assert hasattr(rc, "download_rc_oii")
    assert hasattr(ct, "build_o_ii_ssb17_orl_b_cache")
    assert hasattr(rc, "build_o_ii_ssb17_orl_b_cache")


def test_recombination_helpers_are_available():
    for name in [
        "calc_emiss_he_i_rl", "calc_abund_he_i_rl",
        "calc_emiss_he_ii_rl", "calc_abund_he_ii_rl",
        "calc_emiss_c_ii_rl", "calc_abund_c_ii_rl",
        "calc_emiss_c_iii_rl", "calc_abund_c_iii_rl",
        "calc_emiss_n_ii_rl", "calc_abund_n_ii_rl",
        "calc_emiss_n_iii_rl", "calc_abund_n_iii_rl",
        "calc_emiss_o_ii_rl", "calc_abund_o_ii_rl",
        "calc_emiss_ne_ii_rl", "calc_abund_ne_ii_rl",
    ]:
        assert hasattr(rc, name)


def test_calc_abundance_has_hbeta_column_parameter():
    import inspect
    assert "hbeta_column" in inspect.signature(ct.calc_abundance).parameters


def test_rc_collection_emissivity_smoke():
    data = {"data": np.array([[6151.43, 1.0, 0.0, 0.0, 0.0, 0.0]])}
    val = rc.calc_emiss_c_ii_rl(10000.0, 5000.0, 6151.43, data)
    assert np.isfinite(val)
    assert val > 0


def test_top_level_redlaw_x_export():
    import chianti_tools as ct
    assert hasattr(ct, "redlaw_x")
