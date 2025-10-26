from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_readers import make_scups_tree


def make_o3_optical_diagnostic_tree(tmp_path):
    """Return a small O III-like tree with a physical optical ratio.

    The general wavelength-matching tests use the compact synthetic wavelengths
    from ``make_scups_tree``.  For the temperature wave-ratio test, however, use
    a recognizable nebular diagnostic so the example is physically meaningful:

        [O III] 4363 / (5007 + 4959)

    The atomic data below are deliberately minimal and are not intended to be a
    precision O III model; they only provide populated upper levels and radiative
    decays needed to verify that the wavelength-ratio expression and the explicit
    numerator/denominator form select the same transitions.
    """
    root = tmp_path / "chianti"
    ion_dir = root / "o" / "o_3"
    ion_dir.mkdir(parents=True)

    (ion_dir / "o_3.elvlc").write_text(
        "\n".join([
            "1 2s2.2p2 3 P 0.0 0.000 0.000",
            "2 2s2.2p2 3 P 1.0 113.200 113.200",
            "3 2s2.2p2 3 P 2.0 306.200 306.200",
            "4 2s2.2p2 1 D 2.0 20273.000 20273.000",
            "5 2s2.2p2 1 S 0.0 43185.000 43185.000",
            "-1",
            "% experimental energies: Minimal O III optical test fixture",
        ])
    )
    (ion_dir / "o_3.wgfa").write_text(
        "\n".join([
            "1 2 883563.94 0.000e+00 2.5969e-05 2s2.2p2 3P0 - 2s2.2p2 3P1",
            "1 3 326000.00 0.000e+00 1.0000e-06 label text",
            "2 4 4960.29 0.000e+00 6.9510e-03 [O III] 4959",
            "3 4 5008.24 0.000e+00 2.0290e-02 [O III] 5007",
            "4 5 4364.45 0.000e+00 1.6850e+00 [O III] 4363",
            "-1",
            "% A values: Minimal O III optical test fixture",
        ])
    )
    (ion_dir / "o_3.scups").write_text(
        "\n".join([
            "1 2 1.033e-03 0.000e+00 -1 5 2 3.670e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "4.830e-01 5.083e-01 5.287e-01 5.613e-01 6.046e-01",
            "1 3 2.800e-03 0.000e+00 -1 5 2 7.500e+01",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "2.200e-01 2.500e-01 2.900e-01 3.300e-01 3.800e-01",
            "1 4 2.500e-01 0.000e+00 -1 5 2 2.500e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "8.000e-01 9.000e-01 1.000e+00 1.100e+00 1.200e+00",
            "1 5 5.300e-01 0.000e+00 -1 5 2 5.300e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "1.500e-01 1.700e-01 2.000e-01 2.400e-01 2.800e-01",
            "-1",
            "%Effective collision strength: Minimal O III optical test fixture",
        ])
    )
    return root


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
    root = make_o3_optical_diagnostic_tree(tmp_path)
    info = ct.match_wave_ratio("o_iii", "4363/(5007+4959)", level_num=5, root=root)
    assert info["numerator_levels"] == "4,5/"
    assert info["denominator_levels"] == "3,4,2,4/"

    temp_by_pair = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.01,
        density=1000.0,
        upper_wave="4363",
        lower_wave="5007+4959",
        level_num=5,
        root=root,
    )
    temp_by_expr = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.01,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
    )
    assert np.isfinite(temp_by_expr)
    assert np.allclose(temp_by_expr, temp_by_pair, equal_nan=True)

    dens_info = ct.calc_density(
        "o_iii",
        line_flux_ratio=0.01,
        temperature=10000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        return_info=True,
    )
    assert "value" in dens_info
    assert dens_info["wave_ratio"]["numerator_levels"] == "4,5/"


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
