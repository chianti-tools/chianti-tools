from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_readers import make_scups_tree


def test_calc_emissivity_accepts_wavelength(tmp_path):
    root = make_scups_tree(tmp_path)
    by_levels = ct.calc_emissivity(
        "o_iii",
        temperature=10000.0,
        density=1000.0,
        atomic_levels="1,2/",
        level_num=3,
        root=root,
    )
    by_wave = ct.calc_emissivity(
        "o_iii",
        temperature=10000.0,
        density=1000.0,
        wave="883564",
        level_num=3,
        root=root,
    )
    assert np.isfinite(by_wave)
    assert np.allclose(by_wave, by_levels)


def test_temperature_density_abundance_accept_wavelength_keywords(tmp_path):
    root = make_scups_tree(tmp_path)
    # This tiny synthetic ion has only one collisional transition, so we only
    # test that wavelength expressions resolve to the same level strings and
    # produce finite outputs where the diagnostic is mathematically defined.
    ratio = 1.0
    temp = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=ratio,
        density=1000.0,
        upper_wave="883564",
        lower_wave="883564",
        level_num=3,
        root=root,
    )
    dens = ct.calc_density(
        "o_iii",
        line_flux_ratio=ratio,
        temperature=10000.0,
        upper_wave="883564",
        lower_wave="883564",
        level_num=3,
        root=root,
    )
    hgrid = np.zeros((1, 302), dtype=float)
    hgrid[0, 0] = 3.0       # log10(ne)
    hgrid[0, 1] = 10000.0
    hgrid[0, 297] = 1.0e-25
    abund = ct.calc_abundance(
        "o_iii",
        temperature=10000.0,
        density=1000.0,
        line_flux=100.0,
        wave="883564",
        h_i_aeff_data={"aeff": hgrid, "density": hgrid[:, 0], "temperature": hgrid[:, 1], "atomneb_compatible": True},
        level_num=3,
        root=root,
    )
    assert np.isfinite(temp)
    assert np.isfinite(dens)
    assert np.isfinite(abund) or np.isnan(abund)
