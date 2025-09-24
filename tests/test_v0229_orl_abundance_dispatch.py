import numpy as np
from chianti_tools import rc


def test_charge_aliases_normalize_to_orl_spectra():
    assert rc._normalize_rl_ion("He+") == "he_i"
    assert rc._normalize_rl_ion("He++") == "he_ii"
    assert rc._normalize_rl_ion("C++") == "c_ii"
    assert rc._normalize_rl_ion("C3+") == "c_iii"
    assert rc._normalize_rl_ion("N2+") == "n_ii"
    assert rc._normalize_rl_ion("N3+") == "n_iii"
    assert rc._normalize_rl_ion("O++") == "o_ii"


def test_available_rl_sources_include_defaults():
    assert rc.available_rl_sources("O++")[0] == "SSB17"
    assert rc.available_rl_sources("N2+")[0] == "FSL13"
    assert "PFSD13" in rc.available_rl_sources("He+")
    assert "SH95" in rc.available_rl_sources("He++")
    all_sources = rc.available_rl_sources()
    assert "c_ii" in all_sources and "c_iii" in all_sources and "n_iii" in all_sources


def test_generic_charge_dispatches_to_specific_abundance_helpers(monkeypatch):
    calls = []

    def fake_o(temperature, density, wavelength, line_flux, *args, **kwargs):
        calls.append((wavelength, line_flux, kwargs.get("source")))
        return 12.34

    monkeypatch.setattr(rc, "calc_abund_o_ii_rl", fake_o)
    assert rc.calc_abund_rl("O++", 10000.0, 5000.0, 4649.13, line_flux=1.20, source="SSB17") == 12.34
    assert calls == [(4649.13, 1.20, "SSB17")]


def test_generic_c_and_n_charge_dispatch(monkeypatch):
    monkeypatch.setattr(rc, "calc_abund_c_ii_rl", lambda *args, **kwargs: 2.0)
    monkeypatch.setattr(rc, "calc_abund_c_iii_rl", lambda *args, **kwargs: 3.0)
    monkeypatch.setattr(rc, "calc_abund_n_iii_rl", lambda *args, **kwargs: 4.0)
    assert rc.calc_abund_rl("C++", 10000.0, 5000.0, 6151.43, line_flux=0.02) == 2.0
    assert rc.calc_abund_rl("C3+", 10000.0, 5000.0, 4647.42, line_flux=0.03) == 3.0
    assert rc.calc_abund_rl("N3+", 10000.0, 5000.0, 4640.64, line_flux=0.04) == 4.0
