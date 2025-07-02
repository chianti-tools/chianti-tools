from __future__ import annotations

import numpy as np
from chianti_tools import rc


def test_he_i_vectorized_emissivity(monkeypatch):
    monkeypatch.setattr(rc, "_original_calc_emiss_he_i_rl", lambda *args, **kwargs: float(kwargs.get("wavelength", args[2] if len(args) > 2 else 0.0)))
    out = rc.calc_emiss_he_i_rl(10000.0, 5000.0, wavelength=[4471.5, 5875.66])
    assert isinstance(out, np.ndarray)
    assert np.allclose(out, [4471.5, 5875.66])


def test_he_i_vectorized_abundance(monkeypatch):
    monkeypatch.setattr(rc, "_original_calc_abund_he_i_rl", lambda *args, **kwargs: float(kwargs.get("wavelength", args[2] if len(args) > 2 else 0.0)) + float(args[3]))
    out = rc.calc_abund_he_i_rl(10000.0, 5000.0, wavelength=[4471.5, 5875.66], line_flux=[2.0, 3.0])
    assert isinstance(out, np.ndarray)
    assert np.allclose(out, [4473.5, 5878.66])


def test_c_ii_vectorized_emissivity(monkeypatch):
    monkeypatch.setattr(rc, "_original_calc_emiss_c_ii_rl", lambda temperature, density, wavelength, c_ii_rc_data=None: float(wavelength))
    out = rc.calc_emiss_c_ii_rl(10000.0, 5000.0, [6151.43, 6461.95])
    assert isinstance(out, np.ndarray)
    assert np.allclose(out, [6151.43, 6461.95])


def test_c_ii_vectorized_abundance(monkeypatch):
    monkeypatch.setattr(rc, "_original_calc_abund_c_ii_rl", lambda temperature, density, wavelength, line_flux, c_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux=100.0: float(wavelength) + float(line_flux))
    out = rc.calc_abund_c_ii_rl(10000.0, 5000.0, [6151.43, 6461.95], line_flux=[0.028, 0.1])
    assert isinstance(out, np.ndarray)
    assert np.allclose(out, [6151.458, 6462.05])


def test_shape_mismatch_raises():
    try:
        rc.calc_abund_he_i_rl(10000.0, 5000.0, wavelength=[4471.5, 5875.66], line_flux=[2.0])
    except ValueError:
        pass
    else:
        raise AssertionError("Expected ValueError for mismatched array shapes")
