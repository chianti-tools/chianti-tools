import numpy as np

from chianti_tools import rc


def _toy_sh95_h_data():
    arr = np.zeros((130, 302), dtype=float)
    row = 0
    for dens in 10.0 ** np.arange(2, 15):
        for temp in [500., 1000., 3000., 5000., 7500., 10000., 12500., 15000., 20000., 30000.]:
            arr[row, 0] = dens
            arr[row, 1] = temp
            arr[row, rc.find_aeff_sh95_column(4, 2, 25) - 1] = 1.23e-25
            arr[row, rc.find_aeff_sh95_column(3, 2, 25) - 1] = 3.45e-25
            row += 1
    return arr


def test_h_i_wavelength_and_energy_units():
    waves_a = rc.get_h_i_wavelengths()
    waves_um = rc.get_h_i_wavelengths(unit="um")
    energies_ev = rc.get_h_i_energies()
    assert np.isclose(waves_um[0], waves_a[0] * 1e-4)
    assert np.isclose(energies_ev[0], 12398.419843320026 / waves_a[0])
    assert rc.h_i_wavelength_to_transition(4861.33) == (4, 2)


def test_h_i_sh95_default_and_generic_dispatcher():
    data = _toy_sh95_h_data()
    hb = rc.calc_emiss_h_i_rl(10000.0, 1e4, h_i_aeff_data=data)
    ha = rc.calc_emiss_h_i_rl(10000.0, 1e4, wavelength=6562.8, h_i_aeff_data=data)
    assert np.isclose(hb, 1.23e-25)
    assert np.isclose(ha, 3.45e-25)
    assert np.isclose(rc.calc_emiss_rl("h_i", 10000.0, 1e4, 4861.33, h_i_aeff_data=data), hb)


def test_generic_wavelength_energy_helpers_include_h_i_and_he_units():
    assert rc.get_rl_wavelengths("h_i", unit="cm")[0] == rc.get_h_i_wavelengths(unit="cm")[0]
    assert rc.get_rl_energies("h_i", unit="keV")[0] == rc.get_h_i_energies(unit="keV")[0]
    assert np.isclose(rc.get_he_i_wavelengths(unit="um")[0], rc.get_he_i_wavelengths()[0] * 1e-4)
    assert np.isclose(rc.get_he_ii_energies(unit="keV")[0], 12.398419843320026 / rc.get_he_ii_wavelengths()[0])
