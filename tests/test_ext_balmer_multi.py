from __future__ import annotations

import numpy as np

from chianti_tools import ext


def _toy_h_i_data():
    # Raw SH95-like columns: density, temperature, and 300 coefficients.
    arr = np.zeros((2, 302), dtype=float)
    arr[:, 0] = 1000.0
    arr[:, 1] = [5000.0, 10000.0]
    # raw columns for Balmer n->2: Halpha 300, Hbeta 297, Hgamma 293.
    arr[:, 297] = [2.0, 1.0]
    arr[:, 293] = [1.0, 0.47]
    arr[:, 300] = [6.0, 2.86]
    return {"aeff": arr, "temperature": arr[:, 1], "density": arr[:, 0], "atomneb_compatible": True}


def test_h_i_balmer_intrinsic_ratio_hgamma():
    h = _toy_h_i_data()
    ratio = ext.h_i_balmer_intrinsic_ratio("B5", 10000.0, 1000.0, h_i_aeff_data=h)
    assert np.isclose(ratio, 0.47)


def test_c_hbeta_from_balmer_multi_recovers_known_value():
    h = _toy_h_i_data()
    c_true = 0.65
    f = ext.redlaw(4340.47, law="GAL") - ext.redlaw(4861.33, law="GAL")
    intrinsic = ext.h_i_balmer_intrinsic_ratio(5, 10000.0, 1000.0, h_i_aeff_data=h)
    observed = 100.0 * intrinsic / (10.0 ** (c_true * f))
    out = ext.c_hbeta_from_balmer_multi(
        [{"label": "B5", "wavelength": 4340.47, "observed": observed, "err": 0.0}],
        temperature=10000.0,
        density=1000.0,
        h_i_aeff_data=h,
    )
    assert np.isclose(out.value, c_true, atol=1e-12)


def test_c_hbeta_from_balmer_multi_mc_keeps_samples():
    h = _toy_h_i_data()
    out = ext.c_hbeta_from_balmer_multi(
        [{"label": "B5", "wavelength": 4340.47, "observed": 40.0, "err": 1.0}],
        temperature=10000.0,
        density=1000.0,
        h_i_aeff_data=h,
        error_method="mc",
        nsample=32,
        random_seed=1,
        keep_samples=True,
    )
    assert out.samples is not None
    assert len(out.samples) == 32
    assert np.isfinite(out.value)
    assert out.err_minus >= 0.0
    assert out.err_plus >= 0.0
