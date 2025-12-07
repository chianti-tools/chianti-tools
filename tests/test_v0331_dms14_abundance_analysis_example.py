from __future__ import annotations

import py_compile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "pb6_mcmc_abundance_analysis_dm14.py"
README = ROOT / "examples" / "README.md"


def test_pb6_mcmc_abundance_analysis_dm14_example_exists_and_compiles():
    assert EXAMPLE.exists()
    py_compile.compile(str(EXAMPLE), doraise=True)


def test_pb6_mcmc_abundance_analysis_dm14_uses_dms14_scheme():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "scheme=\"DMS14\"" in text
    assert "icf.calc_total_abundances_mc" in text
    assert "PB 6 combined CEL+RL abundance MC analysis with DMS14 ICFs" in text
    assert "DMS14 ICF / total elemental abundances" in text
    assert "DMS14" in text


def test_pb6_mcmc_abundance_analysis_dm14_is_documented_in_examples_readme():
    text = README.read_text(encoding="utf-8")
    assert "pb6_mcmc_abundance_analysis_dm14.py" in text
    assert "scheme=\"DMS14\"" in text
