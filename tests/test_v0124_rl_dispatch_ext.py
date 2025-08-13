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


def test_eq1_deredden_intensity_alias():
    waves = np.array([4861.0, 6563.0])
    flux = np.array([100.0, 286.0])
    out = ext.deredden_intensity(waves, flux, 1.0)
    out2 = ext.apply_extinction_correction(waves, flux, 1.0)
    assert np.allclose(out, ext.deredden_relflux(waves, flux, 1.0))
    assert np.allclose(out2, out)
    assert np.isclose(out[0], flux[0], rtol=1e-6)


def test_eq1_absolute_mode_matches_deredden_flux():
    assert np.isclose(
        ext.deredden_intensity(6563.0, 1.0e-13, 1.0, relative=False),
        ext.deredden_flux(6563.0, 1.0e-13, 1.0),
    )


def test_c_hbeta_from_radio_hbeta_milne_aller_formula():
    s_5ghz = 0.10
    f_hbeta = 1.0e-11
    temperature = 10000.0
    y = 0.11
    xpp = 0.2
    t = temperature / 1.0e4
    expected = np.log10(
        (3.28e-9 * t ** (-0.4) * s_5ghz / f_hbeta)
        / (np.log(9900.0 * t ** 1.5) * (1.0 + (1.0 - xpp) * y + 3.7 * xpp * y))
    )
    got = ext.c_hbeta_from_radio_hbeta(
        s_5ghz_jy=s_5ghz,
        hbeta_flux=f_hbeta,
        temperature=temperature,
        he_abund=y,
        he2_fraction=xpp,
    )
    assert np.isclose(got, expected)
    assert np.isclose(ext.c_hbeta_from_radio(s_5ghz, f_hbeta, temperature, he_abund=y, he2_fraction=xpp), expected)


def test_c_hbeta_from_radio_hbeta_vectorized_shape():
    out = ext.c_hbeta_from_radio_hbeta(
        s_5ghz_jy=np.array([0.10, 0.20]),
        hbeta_flux=np.array([1.0e-11, 2.0e-11]),
        temperature=10000.0,
    )
    assert out.shape == (2,)
    assert np.all(np.isfinite(out))
