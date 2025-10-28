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


def test_balmer_line_list_full_and_short():
    full = ext.balmer_line_list("full", include_halpha=True)
    labels = {r["label"] for r in full}
    assert "B25" in labels
    assert "B3" in labels
    assert "B4" not in labels
    short = ext.balmer_line_list("short")
    short_labels = {r["label"] for r in short}
    assert short_labels == {"B17", "B15", "B13", "B12", "B11", "B10", "B9", "B7", "B6", "B5"}


def test_filter_balmer_lines_selected_wavelengths():
    rows = [
        {"label": "B5", "wavelength": 4340.47, "observed": 40.0},
        {"label": "B6", "wavelength": 4101.74, "observed": 20.0},
        {"label": "B3", "wavelength": 6562.77, "observed": 300.0},
    ]
    sel = ext.filter_balmer_lines(rows, wavelengths=[4340.5], tolerance=1.0)
    assert len(sel) == 1
    assert sel[0]["label"] == "B5"
    full_noha = ext.filter_balmer_lines(rows, line_set="full", include_halpha=False)
    assert {r["label"] for r in full_noha} == {"B5", "B6"}


def test_balmer_lines_from_table_normalizes_to_hbeta():
    table = [
        {"ion": "h_i", "wavelength_lab": 4861.33, "flux_obs": 100.0, "flux_err_low_percent": 2.0},
        {"ion": "h_i", "wavelength_lab": 4340.47, "flux_obs": 45.0, "flux_err_low_percent": 10.0},
        {"ion": "h_i", "wavelength_lab": 4101.74, "flux_obs": 25.0, "flux_err_low_percent": 8.0},
    ]
    lines = ext.balmer_lines_from_table(table, balmer_set="full", tolerance=1.0)
    # selected with no wavelength filter falls back to all matched non-Hbeta rows
    labels = {row["label"] for row in lines}
    assert "B5" in labels
    b5 = [row for row in lines if row["label"] == "B5"][0]
    assert np.isclose(b5["observed"], 45.0)
    assert np.isclose(b5["err"], 4.5)


def test_deredden_line_table_adds_output_column():
    table = [{"wavelength_lab": 4340.47, "flux_obs": 40.0}]
    out = ext.deredden_line_table(table, 0.5, value_col="flux_obs", output_col="I")
    assert out is not table
    assert "I" in out[0]
    assert out[0]["I"] > 40.0
    assert "I" not in table[0]
