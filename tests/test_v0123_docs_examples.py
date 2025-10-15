from __future__ import annotations

from pathlib import Path
import chianti_tools as ct


def test_version_bumped():
    assert ct.__version__ in {"0.1.23", "0.1.24", "0.1.25", "0.1.26", "0.1.27", "0.1.28", "0.1.29", "0.1.30", "0.1.31", "0.1.32", "0.1.33", "0.1.34", "0.1.35", "0.1.36", "0.1.37", "0.1.38", "0.1.39", "0.1.40", "0.1.41", "0.1.42", "0.1.43", "0.1.44", "0.1.45", "0.1.46", "0.1.47", "0.1.48", "0.1.49", "0.1.50", "0.1.51", "0.1.52", "0.1.53", "0.1.54", "0.1.55", "0.1.56", "0.1.57", "0.1.58", "0.1.59", "0.1.60", "0.1.61", "0.1.62", "0.1.63", "0.1.64", "0.1.65", "0.1.66", "0.1.67", "0.1.68", "0.1.69", "0.1.70", "0.1.71", "0.1.72", "0.1.73", "0.1.74", "0.1.75", "0.1.76", "0.1.77", "0.1.78", "0.1.79", "0.1.80", "0.1.81", "0.1.85", "0.1.86", "0.1.87", "0.1.88", "0.1.89", "0.1.90", "0.1.91", "0.1.92", "0.1.93", "0.1.94", "0.1.95", "0.1.96", "0.1.97", "0.1.98", "0.1.99", "0.2.00", "0.2.01", "0.2.02", "0.2.03", "0.2.05", "0.2.06", "0.2.07", "0.2.08", "0.2.09", "0.2.10", "0.2.11", "0.2.12", "0.2.13", "0.2.14", "0.2.15", "0.2.16", "0.2.17", "0.2.18", "0.2.19", "0.2.20", "0.2.21", "0.2.22", "0.2.23", "0.2.24", "0.2.25", "0.2.26", "0.2.27", "0.2.28", "0.2.29", "0.2.30", "0.2.31", "0.2.32", "0.2.33", "0.2.34", "0.2.35", "0.2.36", "0.2.37", "0.2.38", "0.2.39", "0.2.40", "0.2.41", "0.2.42", "0.2.43", "0.2.44", "0.2.45", "0.2.46", "0.2.47", "0.2.48", "0.2.49", "0.2.50", "0.2.51", "0.2.52", "0.2.53", "0.2.54", "0.2.55"}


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
