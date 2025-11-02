from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_v0160_wave_match_expr import make_o3_optical_diagnostic_tree


def test_recombination_auroral_contribution_formulas():
    n2 = ct.recombination_auroral_contribution(
        "n_ii",
        temperature=5580.0,
        abundance=3.455e-3,
        hbeta_flux=100.0,
    )
    expected_n2 = 100.0 * 3.19 * (5580.0 / 1.0e4) ** 0.30 * 3.455e-3
    assert np.isclose(n2, expected_n2)

    o3 = ct.recombination_auroral_contribution(
        "o_iii",
        temperature=10000.0,
        abundance=1.0e-4,
        hbeta_flux=100.0,
    )
    assert np.isclose(o3, 100.0 * 12.4 * 1.0e-4)


def test_calc_temperature_recombination_correction_from_line_fluxes(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    # Hbeta=100 scale, auroral numerator = 1, nebular denominator = 100.
    # The O III correction below subtracts 0.1 from 4363, so the corrected
    # diagnostic ratio is 0.9 / 100 = 0.009.
    line_fluxes = {"4363": 1.0, "5007": 75.0, "4959": 25.0}
    correction = ct.recombination_auroral_contribution(
        "o_iii",
        temperature=10000.0,
        abundance=0.1 / (12.4 * 100.0),
        hbeta_flux=100.0,
    )
    assert np.isclose(correction, 0.1)

    corrected = ct.calc_temperature(
        "o_iii",
        density=1000.0,
        line_fluxes=line_fluxes,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=10000.0,
        recombination_abundance=0.1 / (12.4 * 100.0),
        recombination_hbeta_flux=100.0,
    )
    expected = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.009,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
    )
    uncorrected = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.010,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
    )
    assert np.isfinite(corrected)
    assert np.isclose(corrected, expected)
    assert not np.isclose(corrected, uncorrected)


def test_calc_temperature_recombination_correction_from_precomputed_ratio(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    corrected = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.010,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        recombination_correction={
            "method": "liu2000",
            "temperature": 10000.0,
            "abundance": 0.1 / (12.4 * 100.0),
            "hbeta_flux": 100.0,
        },
        recombination_denominator_flux=100.0,
    )
    expected = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.009,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
    )
    assert np.isclose(corrected, expected)


def test_calc_temperature_return_info_reports_recombination_correction(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    info = ct.calc_temperature(
        "o_iii",
        line_flux_ratio=0.010,
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=10000.0,
        recombination_abundance=0.1 / (12.4 * 100.0),
        recombination_hbeta_flux=100.0,
        recombination_denominator_flux=100.0,
        return_info=True,
    )
    rc = info["recombination_correction"]
    assert rc["method"] == "liu2000"
    assert rc["auroral_wave"] == 4363.0
    assert np.isclose(rc["correction_flux"], 0.1)


def make_o2_auroral_diagnostic_tree(tmp_path):
    """Return a compact O II-like tree for 7320+7330 diagnostics."""
    root = tmp_path / "chianti"
    ion_dir = root / "o" / "o_2"
    ion_dir.mkdir(parents=True, exist_ok=True)
    (ion_dir / "o_2.elvlc").write_text(
        "\n".join([
            "1 2s2.2p3 4 S 1.5 0.000 0.000",
            "2 2s2.2p3 2 D 1.5 26810.000 26810.000",
            "3 2s2.2p3 2 D 2.5 26830.000 26830.000",
            "4 2s2.2p3 2 P 0.5 40468.000 40468.000",
            "-1",
            "% minimal O II auroral diagnostic fixture",
        ])
    )
    (ion_dir / "o_2.wgfa").write_text(
        "\n".join([
            "1 2 3726.03 0.000e+00 1.7000e-04 [O II] 3726",
            "1 3 3728.82 0.000e+00 1.8000e-04 [O II] 3729",
            "2 4 7319.99 0.000e+00 4.0000e-02 [O II] 7320",
            "3 4 7330.73 0.000e+00 3.5000e-02 [O II] 7330",
            "-1",
            "% minimal O II auroral diagnostic fixture",
        ])
    )
    (ion_dir / "o_2.scups").write_text(
        "\n".join([
            "1 2 3.300e-01 0.000e+00 -1 5 2 3.850e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "8.000e-01 8.600e-01 9.300e-01 1.000e+00 1.080e+00",
            "1 3 3.300e-01 0.000e+00 -1 5 2 3.850e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "7.000e-01 7.700e-01 8.300e-01 9.000e-01 9.800e-01",
            "1 4 5.000e-01 0.000e+00 -1 5 2 5.800e+03",
            "0.000e+00 2.500e-01 5.000e-01 7.500e-01 1.000e+00",
            "1.200e-01 1.500e-01 1.900e-01 2.300e-01 2.800e-01",
            "-1",
            "% effective collision strength: minimal O II fixture",
        ])
    )
    return root


def test_recombination_auroral_contribution_includes_oii_7320_7330():
    value = ct.recombination_auroral_contribution(
        "o_ii",
        temperature=8000.0,
        abundance=2.0e-4,
        hbeta_flux=100.0,
    )
    expected = 100.0 * 9.36 * (8000.0 / 1.0e4) ** 0.44 * 2.0e-4
    assert np.isclose(value, expected)


def test_calc_temperature_oii_7320_7330_recombination_from_line_fluxes(tmp_path):
    root = make_o2_auroral_diagnostic_tree(tmp_path)
    line_fluxes = {"7320": 3.0, "7330": 2.0, "3726": 70.0, "3729": 30.0}
    abundance = 0.5 / (9.36 * 100.0)  # correction = 0.5 on Hbeta=100 scale at t=1
    corrected = ct.calc_temperature(
        "o_ii",
        density=1000.0,
        line_fluxes=line_fluxes,
        wave_ratio="(7320+7330)/(3726+3729)",
        level_num=4,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=10000.0,
        recombination_abundance=abundance,
        recombination_hbeta_flux=100.0,
    )
    expected = ct.calc_temperature(
        "o_ii",
        line_flux_ratio=0.045,
        density=1000.0,
        wave_ratio="(7320+7330)/(3726+3729)",
        level_num=4,
        root=root,
    )
    assert np.isfinite(corrected)
    assert np.isclose(corrected, expected)


def test_calc_temperature_oii_7320_7330_return_info(tmp_path):
    root = make_o2_auroral_diagnostic_tree(tmp_path)
    info = ct.calc_temperature(
        "o_ii",
        line_flux_ratio=0.050,
        density=1000.0,
        wave_ratio="(7320+7330)/(3726+3729)",
        level_num=4,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=10000.0,
        recombination_abundance=0.5 / (9.36 * 100.0),
        recombination_hbeta_flux=100.0,
        recombination_denominator_flux=100.0,
        return_info=True,
    )
    rc = info["recombination_correction"]
    assert rc["ion"] == "o_ii"
    assert rc["auroral_wave"] == [7320.0, 7330.0]
    assert np.isclose(rc["correction_flux"], 0.5)


def test_return_info_has_top_level_recombination_metadata(tmp_path):
    root = make_o3_optical_diagnostic_tree(tmp_path)
    info = ct.calc_temperature(
        "o_iii",
        line_fluxes={"4363": 1.0, "5007": 75.0, "4959": 25.0},
        density=1000.0,
        wave_ratio="4363/(5007+4959)",
        level_num=5,
        root=root,
        recombination_correction="liu2000",
        recombination_temperature=10000.0,
        recombination_abundance=0.1 / (12.4 * 100.0),
        recombination_hbeta_flux=100.0,
        return_info=True,
    )
    assert "value" in info
    assert "recombination_correction" in info
    assert info["recombination_correction"]["correction_flux"] > 0.0


def test_auroral_example_help_runs():
    import subprocess
    import sys
    from pathlib import Path

    script = Path("examples/auroral_recombination_temperature_corrections.py")
    result = subprocess.run(
        [sys.executable, str(script), "--help"],
        check=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    assert "recombination_correction" in result.stdout
