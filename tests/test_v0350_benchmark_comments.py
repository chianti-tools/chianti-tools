from __future__ import annotations

from pathlib import Path


def test_v0350_apjs257_benchmark_comment_uses_local_tables_and_links():
    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "benchmark_pie_line_ratio_dm90_apjs257.py").read_text()
    assert "table4.dat table6.dat table13.dat" in text
    assert "/path/to/table4.dat" not in text
    assert "https://doi.org/10.26093/cds/vizier.22570058" in text
    assert "https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58" in text
    assert "He/H=0.24 only as a" in text
