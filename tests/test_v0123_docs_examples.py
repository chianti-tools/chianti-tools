from __future__ import annotations

from pathlib import Path
import re

import chianti_tools as ct


def test_version_bumped():
    # Keep this test future-proof: the package version should be a semantic
    # development version in an active pre-1.0 series, not a hard-coded
    # historical whitelist that must be edited every release.
    assert re.match(r"^0\.[1-9]\d*\.\d+(?:\.\d+)*$", ct.__version__)


def test_docs_are_current_and_synced():
    root = Path(__file__).resolve().parents[1]
    md = (root / "docs" / "user_guide.md").read_text()
    sphinx_md = (root / "docs" / "sphinx" / "user_guide.md").read_text()
    latex = (root / "docs" / "latex" / "user_guide.tex").read_text()

    assert md == sphinx_md
    for needle in [
        "He II",
        "he_ii_source",
        "get_h_i_wavelengths",
        "calc_emiss_h_i_rl",
        "get_he_i_wavelengths",
        "get_he_ii_wavelengths",
        "get_rl_energies",
        "Vectorized recombination",
        "download_chianti",
        "download_rc",
        "download_rc_oii",
        "OIIlines_ABC_ORL_b",
        "SSB17_full",
        "redlaw_x",
        'error_method="mc"',
        "line_fluxes",
        "calc_cel_ionic_abundance_from_table",
        "DiagnosticResult",
        'law="GAL"',
        "redlaw_fm",
        "synth.read_snapshot",
        "synth.plasma_state",
        "synth.cie_model",
        "synth.project",
        "synth.luminosity",
        "surface_brightness_arcsec2",
    ]:
        assert needle in md
        assert needle.replace("_", "\\_") in latex or needle in latex


def test_new_examples_exist():
    root = Path(__file__).resolve().parents[1]
    for name in [
        "roots_and_available_data.py",
        "he_wavelength_sources.py",
        "h_i_recombination.py",
        "h_i_series_recombination.py",
        "simple_recombination.py",
        "equib_like_recombination.py",
        "vectorized_recombination.py",
        "benchmark_chiantipy.py",
        "benchmark_pyneb.py",
        "benchmark_pyequib.py",
        "benchmark_atomdb.py",
        "benchmark_xstar.py",
        "benchmark_cloudy.py",
        "xray_helpers.py",
        "cel_wavelengths.py",
        "diagnostic_monte_carlo.py",
        "benchmark_diagnostic_monte_carlo.py",
        "extinction_law_plot.py",
        "extinction_law_values.py",
        "observational_line_table.py",
        "pb6_mcmc_physical_conditions.py",
    ]:
        assert (root / "examples" / name).exists()


def test_top_level_wavelength_exports():
    for name in [
        "get_he_i_wavelengths",
        "available_he_i_wavelengths",
        "get_he_ii_wavelengths",
        "available_he_ii_wavelengths",
        "he_ii_wavelength_to_transition",
        "get_h_i_wavelengths",
        "get_h_i_energies",
        "calc_emiss_h_i_rl",
        "get_rl_energies",
        "get_wavelengths",
        "get_energies",
    ]:
        assert hasattr(ct, name)
