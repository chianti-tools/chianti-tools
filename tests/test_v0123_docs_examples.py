from __future__ import annotations

from pathlib import Path
import chianti_tools as ct


def test_version_bumped():
    assert ct.__version__ in {"0.1.23", "0.1.24", "0.1.25", "0.1.26", "0.1.27", "0.1.28", "0.1.29", "0.1.30", "0.1.31", "0.1.32", "0.1.33", "0.1.34"}


def test_docs_are_current_and_synced():
    root = Path(__file__).resolve().parents[1]
    md = (root / "docs" / "user_guide.md").read_text()
    sphinx_md = (root / "docs" / "sphinx" / "user_guide.md").read_text()
    latex = (root / "docs" / "latex" / "user_guide.tex").read_text()

    assert md == sphinx_md
    for needle in [
        "He II",
        "he_ii_source",
        "get_he_i_wavelengths",
        "get_he_ii_wavelengths",
        "Vectorized recombination",
        "download_chianti",
        "download_rc",
    ]:
        assert needle in md
        assert needle.replace("_", "\\_") in latex or needle in latex


def test_new_examples_exist():
    root = Path(__file__).resolve().parents[1]
    for name in [
        "roots_and_available_data.py",
        "he_wavelength_sources.py",
        "simple_recombination.py",
        "equib_like_recombination.py",
        "vectorized_recombination.py",
        "benchmark_chiantipy.py",
        "benchmark_atomdb.py",
    ]:
        assert (root / "examples" / name).exists()


def test_top_level_wavelength_exports():
    for name in [
        "get_he_i_wavelengths",
        "available_he_i_wavelengths",
        "get_he_ii_wavelengths",
        "available_he_ii_wavelengths",
        "he_ii_wavelength_to_transition",
    ]:
        assert hasattr(ct, name)
