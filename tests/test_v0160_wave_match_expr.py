from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_readers import make_scups_tree


def test_match_wavelength_reporting(tmp_path):
    root = make_scups_tree(tmp_path)
    match = ct.match_wavelength("o_iii", 883564, level_num=3, root=root)
    assert match["level1"] == 1
    assert match["level2"] == 2
    assert np.isclose(match["matched_wavelength"], 883563.94)
    assert "delta_wavelength" in match

    matches = ct.match_wavelengths("o_iii", "883564+326000", level_num=3, root=root)
    assert [(m["level1"], m["level2"]) for m in matches] == [(1, 2), (1, 3)]


def test_wave_ratio_expression_and_return_info(tmp_path):
    root = make_scups_tree(tmp_path)
    info = ct.match_wave_ratio("o_iii", "883564/326000", level_num=3, root=root)
    assert info["numerator_levels"] == "1,2/"
    assert info["denominator_levels"] == "1,3/"

    temp_by_pair = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=1.0,
        density=1000.0,
        upper_wave="883564",
        lower_wave="326000",
        level_num=3,
        root=root,
    )
    temp_by_expr = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=1.0,
        density=1000.0,
        wave_ratio="883564/326000",
        level_num=3,
        root=root,
    )
    assert np.isfinite(temp_by_expr)
    assert np.allclose(temp_by_expr, temp_by_pair, equal_nan=True)

    dens_info = ct.calc_density(
        "o_iii",
        line_flux_ratio=1.0,
        temperature=10000.0,
        wave_ratio="883564/326000",
        level_num=3,
        root=root,
        return_info=True,
    )
    assert np.isfinite(dens_info["value"])
    assert dens_info["wave_ratio"]["numerator_levels"] == "1,2/"


def test_emissivity_and_abundance_return_info_for_wavelength(tmp_path):
    root = make_scups_tree(tmp_path)
    einfo = ct.calc_emissivity(
        "o_iii",
        temperature=10000.0,
        density=1000.0,
        wave="883564",
        level_num=3,
        root=root,
        return_info=True,
    )
    assert np.isfinite(einfo["value"])
    assert einfo["atomic_levels"] == "1,2/"
    assert einfo["matches"][0]["level2"] == 2
