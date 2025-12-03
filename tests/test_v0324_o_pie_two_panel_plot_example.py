from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "o_pie_ion_fractions_plot.py"


def test_o_pie_plot_example_two_panel_defaults():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "plt.subplots(2, 1, figsize=(8.0, 8.0), sharey=True)" in text
    assert "default=-6.0" in text
    assert "default=4.0" in text
    assert "default=0.1" in text
    assert "default=50000.0" in text
    assert "default=250000.0" in text
    assert "default=20000.0" in text
    assert "default=-3.0" in text
    assert "oxygen_pie_ion_fractions.png" in text
    assert "oxygen_pie_ion_fractions.eps" in text


def test_o_pie_plot_example_axes_are_logu_and_teff_not_cie_temperature():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert 'axes[0].set_xlabel(r"log $U$")' in text
    assert 'axes[1].set_xlabel(r"$T_{\\rm eff}$ [K]")' in text
    assert "Electron temperature [K]" not in text
    assert "method=\"chianti\"" not in text
    assert "method=\"fit\"" not in text
