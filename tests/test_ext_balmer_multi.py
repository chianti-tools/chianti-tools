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
        [{"label": "B5", "wavelength": 4340.47, "wavelength_lab": 4340.47, "observed": observed, "err": 0.0}],
        temperature=10000.0,
        density=1000.0,
        h_i_aeff_data=h,
    )
    assert np.isclose(out.value, c_true, atol=1e-12)


def test_c_hbeta_from_balmer_multi_mc_keeps_samples():
    h = _toy_h_i_data()
    out = ext.c_hbeta_from_balmer_multi(
        [{"label": "B5", "wavelength": 4340.47, "wavelength_lab": 4340.47, "observed": 40.0, "err": 1.0}],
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
        {"label": "B5", "wavelength": 4340.47, "wavelength_lab": 4340.47, "observed": 40.0},
        {"label": "B6", "wavelength": 4101.74, "wavelength_lab": 4101.74, "observed": 20.0},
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



def test_iterative_balmer_extinction_uses_balmer_set_keyword(monkeypatch):
    """Regression test for the balmer_set/line_set keyword mismatch."""
    from chianti_tools import ext
    import chianti_tools.obs as obs
    import chianti_tools.diagnostics as diagnostics

    table = [
        {"ion": "h_i", "wavelength": 4861.33, "wavelength_lab": 4861.33, "flux_obs": 100.0},
        {"ion": "h_i", "wavelength": 4340.47, "wavelength_lab": 4340.47, "flux_obs": 45.0},
        {"ion": "h_i", "wavelength": 4101.74, "wavelength_lab": 4101.74, "flux_obs": 25.0},
        {"ion": "n_ii", "wavelength": 5755.0, "wavelength_lab": 5755.0, "flux_obs": 1.0},
        {"ion": "n_ii", "wavelength": 6548.0, "wavelength_lab": 6548.0, "flux_obs": 10.0},
        {"ion": "n_ii", "wavelength": 6584.0, "wavelength_lab": 6584.0, "flux_obs": 30.0},
        {"ion": "o_ii", "wavelength": 3726.0, "wavelength_lab": 3726.0, "flux_obs": 20.0},
        {"ion": "o_ii", "wavelength": 3729.0, "wavelength_lab": 3729.0, "flux_obs": 25.0},
    ]

    def fake_extinction_result(lines, **kwargs):
        return ext.ExtinctionResult(value=0.5, lines=list(lines))

    monkeypatch.setattr(ext, "c_hbeta_from_balmer_multi", fake_extinction_result)
    monkeypatch.setattr(obs, "calc_line_ratio_from_table", lambda *args, **kwargs: 1.0)
    monkeypatch.setattr(diagnostics, "calc_temperature", lambda *args, **kwargs: 10000.0)
    monkeypatch.setattr(diagnostics, "calc_density", lambda *args, **kwargs: 1000.0)

    result = ext.iterate_balmer_extinction_conditions(
        table,
        value_col="flux_obs",
        balmer_set="short",
        temp_ion="n_ii",
        temp_wave_ratio="5755/(6548+6584)",
        dens_ion="o_ii",
        dens_wave_ratio="3726/3729",
        initial_temperature=10000.0,
        initial_density=1000.0,
        max_iter=2,
        use_cross_temden=False,
        error_method=None,
        h_i_aeff_data=object(),
    )

    assert result.value == 0.5
    assert result.iterations >= 1
    assert result.dereddened_table


def test_iterative_balmer_extinction_passes_fixed_recombination_inputs(monkeypatch):
    """Temperature diagnostic receives fixed ORL recombination-correction inputs."""
    from chianti_tools import ext
    import chianti_tools.obs as obs
    import chianti_tools.diagnostics as diagnostics

    table = [
        {"ion": "h_i", "wavelength": 4861.33, "wavelength_lab": 4861.33, "flux_obs": 100.0},
        {"ion": "h_i", "wavelength": 4340.47, "wavelength_lab": 4340.47, "flux_obs": 45.0},
        {"ion": "h_i", "wavelength": 4101.74, "wavelength_lab": 4101.74, "flux_obs": 25.0},
        {"ion": "n_ii", "wavelength": 5755.0, "wavelength_lab": 5755.0, "flux_obs": 2.0},
        {"ion": "n_ii", "wavelength": 6548.0, "wavelength_lab": 6548.0, "flux_obs": 10.0},
        {"ion": "n_ii", "wavelength": 6584.0, "wavelength_lab": 6584.0, "flux_obs": 30.0},
        {"ion": "o_ii", "wavelength": 3726.0, "wavelength_lab": 3726.0, "flux_obs": 20.0},
        {"ion": "o_ii", "wavelength": 3729.0, "wavelength_lab": 3729.0, "flux_obs": 25.0},
    ]

    captured = {}

    def fake_extinction_result(lines, **kwargs):
        return ext.ExtinctionResult(value=0.5, lines=list(lines))

    def fake_temperature(*args, **kwargs):
        captured.update(kwargs)
        return 10000.0

    monkeypatch.setattr(ext, "c_hbeta_from_balmer_multi", fake_extinction_result)
    monkeypatch.setattr(obs, "calc_line_ratio_from_table", lambda *args, **kwargs: 1.0)
    monkeypatch.setattr(diagnostics, "calc_temperature", fake_temperature)
    monkeypatch.setattr(diagnostics, "calc_density", lambda *args, **kwargs: 1000.0)

    result = ext.iterate_balmer_extinction_conditions(
        table,
        value_col="flux_obs",
        balmer_set="short",
        temp_ion="n_ii",
        temp_wave_ratio="5755/(6548+6584)",
        dens_ion="o_ii",
        dens_wave_ratio="3726/3729",
        initial_temperature=10000.0,
        initial_density=1000.0,
        max_iter=1,
        use_cross_temden=False,
        error_method=None,
        h_i_aeff_data=object(),
        recombination_correction="liu2000",
        recombination_temperature=8000.0,
        recombination_abundance=1.0e-4,
    )

    assert result.value == 0.5
    info = result.history[0]["temperature_recombination_info"]
    assert info is not None
    assert info["ion"] == "n_ii"
    assert info["temperature"] == 8000.0
    assert info["abundance"] == 1.0e-4
    assert info["hbeta_flux"] == 100.0
    assert "corrected_ratio" in info


def test_iterative_balmer_extinction_can_use_observed_density_diagnostic(monkeypatch):
    """Close-line density diagnostics can use the original observed flux column."""
    from chianti_tools import ext
    import chianti_tools.obs as obs
    import chianti_tools.diagnostics as diagnostics

    table = [
        {"ion": "h_i", "wavelength": 4861.33, "wavelength_lab": 4861.33, "flux_obs": 100.0},
        {"ion": "h_i", "wavelength": 4340.47, "wavelength_lab": 4340.47, "flux_obs": 45.0},
        {"ion": "h_i", "wavelength": 4101.74, "wavelength_lab": 4101.74, "flux_obs": 25.0},
        {"ion": "n_ii", "wavelength": 5755.0, "wavelength_lab": 5755.0, "flux_obs": 2.0},
        {"ion": "n_ii", "wavelength": 6548.0, "wavelength_lab": 6548.0, "flux_obs": 10.0},
        {"ion": "n_ii", "wavelength": 6584.0, "wavelength_lab": 6584.0, "flux_obs": 30.0},
        {"ion": "o_ii", "wavelength": 3726.0, "wavelength_lab": 3726.0, "flux_obs": 20.0},
        {"ion": "o_ii", "wavelength": 3729.0, "wavelength_lab": 3729.0, "flux_obs": 25.0},
    ]
    calls = []

    def fake_extinction_result(lines, **kwargs):
        return ext.ExtinctionResult(value=0.5, lines=list(lines))

    def fake_ratio(rows, **kwargs):
        calls.append((kwargs.get("ion"), kwargs.get("value_col"), rows is table))
        return 1.0

    monkeypatch.setattr(ext, "c_hbeta_from_balmer_multi", fake_extinction_result)
    monkeypatch.setattr(obs, "calc_line_ratio_from_table", fake_ratio)
    monkeypatch.setattr(diagnostics, "calc_temperature", lambda *args, **kwargs: 10000.0)
    monkeypatch.setattr(diagnostics, "calc_density", lambda *args, **kwargs: 1000.0)

    result = ext.iterate_balmer_extinction_conditions(
        table,
        value_col="flux_obs",
        balmer_set="short",
        temp_ion="n_ii",
        temp_wave_ratio="5755/(6548+6584)",
        dens_ion="o_ii",
        dens_wave_ratio="3726/3729",
        dens_diagnostic_value_col="observed",
        initial_temperature=10000.0,
        initial_density=1000.0,
        max_iter=1,
        use_cross_temden=False,
        error_method=None,
        h_i_aeff_data=object(),
    )

    assert result.history[0]["density_diagnostic_source"] == "observed"
    assert result.history[0]["density_diagnostic_value_col"] == "flux_obs"
    assert ("o_ii", "flux_obs", True) in calls


def test_iterative_balmer_extinction_uses_cross_temden_by_default(monkeypatch):
    """The IC 4997-style loop solves Te/ne with the coupled cross-diagnostic solver."""
    from chianti_tools import ext
    import chianti_tools.obs as obs
    import chianti_tools.diagnostics as diagnostics

    table = [
        {"ion": "h_i", "wavelength": 4861.33, "wavelength_lab": 4861.33, "flux_obs": 100.0},
        {"ion": "h_i", "wavelength": 4340.47, "wavelength_lab": 4340.47, "flux_obs": 45.0},
        {"ion": "h_i", "wavelength": 4101.74, "wavelength_lab": 4101.74, "flux_obs": 25.0},
        {"ion": "n_ii", "wavelength": 5755.0, "wavelength_lab": 5755.0, "flux_obs": 2.0},
        {"ion": "n_ii", "wavelength": 6548.0, "wavelength_lab": 6548.0, "flux_obs": 10.0},
        {"ion": "n_ii", "wavelength": 6584.0, "wavelength_lab": 6584.0, "flux_obs": 30.0},
        {"ion": "o_ii", "wavelength": 3726.0, "wavelength_lab": 3726.0, "flux_obs": 20.0},
        {"ion": "o_ii", "wavelength": 3729.0, "wavelength_lab": 3729.0, "flux_obs": 25.0},
    ]
    captured = {}

    def fake_extinction_result(lines, **kwargs):
        return ext.ExtinctionResult(value=0.5, lines=list(lines))

    def fake_cross_temden(**kwargs):
        captured.update(kwargs)
        return {
            "temperature": 18000.0,
            "density": 30000.0,
            "converged": True,
            "iterations": 3,
        }

    monkeypatch.setattr(ext, "c_hbeta_from_balmer_multi", fake_extinction_result)
    monkeypatch.setattr(obs, "calc_line_ratio_from_table", lambda *args, **kwargs: 1.0)
    monkeypatch.setattr(diagnostics, "calc_cross_temden", fake_cross_temden)

    result = ext.iterate_balmer_extinction_conditions(
        table,
        value_col="flux_obs",
        balmer_set="short",
        temp_ion="n_ii",
        temp_wave_ratio="5755/(6548+6584)",
        dens_ion="o_ii",
        dens_wave_ratio="3729/3726",
        initial_temperature=10000.0,
        initial_density=1000.0,
        max_iter=1,
        error_method=None,
        h_i_aeff_data=object(),
    )

    assert result.temperature == 18000.0
    assert result.density == 30000.0
    assert result.history[0]["cross_temden"] is True
    assert captured["temp_wave_ratio"] == "5755/(6548+6584)"
    assert captured["dens_wave_ratio"] == "3729/3726"
