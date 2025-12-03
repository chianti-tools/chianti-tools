from __future__ import annotations

import ast
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "o_pie_ion_fractions_plot.py"


def _module_ast():
    return ast.parse(EXAMPLE.read_text(encoding="utf-8"))


def test_o_pie_plot_example_exists_and_has_expected_defaults():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "pie.calc_ion_fractions" in text
    assert '"O"' in text
    assert "default=10000.0" in text
    assert "default=1000.0" in text
    assert "default=100000.0" in text
    assert "default=-6.0" in text
    assert "default=4.0" in text
    assert "default=0.1" in text
    assert "oxygen_pie_ion_fractions.png" in text
    assert "oxygen_pie_ion_fractions.eps" in text


def test_o_pie_plot_example_imports_without_side_effects():
    tree = _module_ast()
    assert any(isinstance(node, ast.FunctionDef) and node.name == "main" for node in tree.body)
    assert any(
        isinstance(node, ast.If)
        and isinstance(node.test, ast.Compare)
        and "__main__" in ast.unparse(node.test)
        for node in tree.body
    )


def test_o_pie_plot_example_uses_two_panels_not_cie_temperature_axis():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "plt.subplots(2, 1, figsize=(8.0, 8.0), sharey=True)" in text
    assert "log $U$" in text
    assert "T_{\\rm eff}" in text
    assert "Electron temperature [K]" not in text
    assert "method=\"chianti\"" not in text
    assert "method=\"fit\"" not in text
