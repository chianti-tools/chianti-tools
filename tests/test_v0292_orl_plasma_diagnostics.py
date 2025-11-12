
import numpy as np

from chianti_tools import rc


def test_calc_orl_temperature_diagnostic_fits_cii_temperature(monkeypatch):
    def fake_hb(temperature, density, wavelength=4861.33, **kwargs):
        return 1.0

    def fake_emiss(ion, temperature, density, wavelength, **kwargs):
        # C II: make two lines with a temperature-sensitive ratio.
        if abs(float(wavelength) - 6151.43) < 1.0:
            return 1.0e-3 * (float(temperature) / 10000.0) ** -1.0
        if abs(float(wavelength) - 6461.95) < 1.0:
            return 2.0e-3 * (float(temperature) / 10000.0) ** -0.2
        return np.nan

    monkeypatch.setattr(rc, "calc_emiss_h_i_rl", fake_hb)
    monkeypatch.setattr(rc, "calc_emiss_rl", fake_emiss)

    true_te = 8000.0
    abundance = 2.0e-4
    hbeta = 100.0
    fluxes = {
        6151.43: (abundance * hbeta * fake_emiss("c_ii", true_te, 1000.0, 6151.43), 1.0e-6),
        6461.95: (abundance * hbeta * fake_emiss("c_ii", true_te, 1000.0, 6461.95), 1.0e-6),
    }
    result = rc.calc_orl_temperature_diagnostic(
        "c_ii",
        fluxes,
        density=1000.0,
        temperature_grid=np.linspace(6000.0, 10000.0, 41),
        h_i_aeff_data=object(),
    )
    assert result.ion == "c_ii"
    assert abs(result.temperature - true_te) <= 100.0
    assert abs(result.abundance - abundance) / abundance < 0.05
    assert result.density == 1000.0
    assert len(result.line_set) == 2


def test_calc_orl_plasma_diagnostic_fits_oii_temperature_density(monkeypatch):
    def fake_hb(temperature, density, wavelength=4861.33, **kwargs):
        return 1.0

    def fake_emiss(ion, temperature, density, wavelength, **kwargs):
        t = float(temperature) / 10000.0
        n = float(density) / 10000.0
        if abs(float(wavelength) - 4089.29) < 1.0:
            return 1.0e-3 * t ** -1.0 * n ** 0.10
        if abs(float(wavelength) - 4649.13) < 1.0:
            return 2.0e-3 * t ** -0.2 * n ** -0.20
        if abs(float(wavelength) - 4661.63) < 1.0:
            return 1.5e-3 * t ** 0.3 * n ** 0.35
        return np.nan

    monkeypatch.setattr(rc, "calc_emiss_h_i_rl", fake_hb)
    monkeypatch.setattr(rc, "calc_emiss_rl", fake_emiss)

    true_te = 9000.0
    true_ne = 20000.0
    abundance = 3.0e-4
    hbeta = 100.0
    waves = [4089.29, 4649.13, 4661.63]
    fluxes = {
        w: (abundance * hbeta * fake_emiss("o_ii", true_te, true_ne, w), 1.0e-6)
        for w in waves
    }
    result = rc.calc_orl_plasma_diagnostic(
        "o_ii",
        fluxes,
        temperature_grid=np.linspace(7000.0, 11000.0, 41),
        density_grid=np.linspace(10000.0, 30000.0, 41),
        h_i_aeff_data=object(),
    )
    assert result.ion == "o_ii"
    assert abs(result.temperature - true_te) <= 200.0
    assert abs(result.density - true_ne) <= 1000.0
    assert abs(result.abundance - abundance) / abundance < 0.05
    assert result.chi2_grid.shape == (41, 41)
    assert len(result.line_set) == 3


def test_calc_orl_plasma_diagnostic_rejects_single_line():
    try:
        rc.calc_orl_plasma_diagnostic("o_ii", {4649.13: 0.2})
    except ValueError as exc:
        assert "At least two" in str(exc)
    else:
        raise AssertionError("single-line diagnostic should fail")


def test_calc_orl_plasma_diagnostic_records_model_wavelength(monkeypatch):
    def fake_hb(temperature, density, wavelength=4861.33, **kwargs):
        return 1.0

    def fake_get_waves(ion):
        return np.array([4661.64, 4890.86])

    def fake_emiss(ion, temperature, density, wavelength, **kwargs):
        if abs(float(wavelength) - 4661.64) < 1e-6:
            return 2.0e-3
        if abs(float(wavelength) - 4890.86) < 1e-6:
            return 1.0e-3
        return np.nan

    monkeypatch.setattr(rc, "calc_emiss_h_i_rl", fake_hb)
    monkeypatch.setattr(rc, "calc_emiss_rl", fake_emiss)
    monkeypatch.setattr(rc, "get_rl_wavelengths", fake_get_waves)
    monkeypatch.setattr(rc, "read_o_ii_rc_data", lambda: (_ for _ in ()).throw(RuntimeError("no data")))

    result = rc.calc_orl_plasma_diagnostic(
        "o_ii",
        {4661.63: (0.2, 0.01), 4890.86: (0.1, 0.01)},
        temperature_grid=[1000.0, 2000.0],
        density_grid=[1000.0],
        h_i_aeff_data=object(),
        wavelength_tolerance=1.5,
    )
    assert np.allclose(result.model_wavelengths, [4661.64, 4890.86])
    assert result.line_set[0]["model_wavelength"] == 4661.64
