from __future__ import annotations

import numpy as np
import chianti_tools as ct
from chianti_tools import rc, ext


def test_generic_rl_dispatch_uses_specific_functions(monkeypatch):
    monkeypatch.setattr(rc, "calc_emiss_he_i_rl", lambda temperature, density, wavelength, *args, **kwargs: float(wavelength))
    monkeypatch.setattr(rc, "calc_emiss_he_ii_rl", lambda temperature, density, wavelength=4686.0, *args, **kwargs: float(wavelength))
    assert rc.calc_emiss_rl("he_i", 10000.0, 5000.0, 4471.5) == 4471.5
    assert rc.calc_emiss_rl("he_ii", 10000.0, 5000.0, 4686.0) == 4686.0


def test_generic_abund_dispatch_uses_specific_functions(monkeypatch):
    monkeypatch.setattr(rc, "calc_abund_c_ii_rl", lambda temperature, density, wavelength, line_flux, *args, **kwargs: float(wavelength) + float(line_flux))
    assert np.isclose(rc.calc_abund_rl("c_ii", 10000.0, 5000.0, 6151.43, line_flux=0.028), 6151.458)


def test_generic_rl_wavelengths(monkeypatch):
    monkeypatch.setattr(rc, "get_he_i_wavelengths", lambda *args, **kwargs: np.array([4471.5, 5875.66]))
    assert np.allclose(rc.get_rl_wavelengths("he_i"), [4471.5, 5875.66])
    assert np.allclose(rc.get_rel_wavelengths("he_i"), [4471.5, 5875.66])


def test_ext_module_imports_and_redlaw_normalization():
    assert hasattr(ct, "ext")
    assert np.isclose(ext.redlaw(4861.0), 0.0, atol=1e-6)
    assert ext.redlaw(6563.0) < 0.0


def test_deredden_flux_and_relflux_shapes():
    waves = np.array([4861.0, 6563.0])
    flux = np.array([100.0, 286.0])
    out_abs = ext.deredden_flux(waves, flux, 1.0)
    out_rel = ext.deredden_relflux(waves, flux, 1.0)
    assert out_abs.shape == waves.shape
    assert out_rel.shape == waves.shape
    assert np.isclose(out_rel[0], flux[0], rtol=1e-6)


def test_c_hbeta_ebv_roundtrip():
    c = 1.0
    ebv = ext.ebv_from_c_hbeta(c)
    assert np.isclose(ext.c_hbeta_from_ebv(ebv), c)
