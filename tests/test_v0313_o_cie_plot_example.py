
from pathlib import Path


def test_o_cie_plot_example_contains_expected_outputs():
    text = Path("examples/o_cie_ion_fractions_plot.py").read_text()
    assert 'method="chianti"' in text
    assert 'method="fit"' in text
    assert "oxygen_cie_ion_fractions.png" in text
    assert "oxygen_cie_ion_fractions.eps" in text
    assert "required=True" not in text
    assert "configured default CHIANTI root" in text
    assert "plt.subplots(2, 1" in text
