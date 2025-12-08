from __future__ import annotations

import importlib.util
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "pb6_mcmc_abundance_classic_dms14.py"


def test_classic_dms14_table_example_exists_and_imports():
    spec = importlib.util.spec_from_file_location("pb6_mcmc_abundance_classic_dms14", EXAMPLE)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    assert hasattr(module, "main")
    assert hasattr(module, "_fmt_row")


def test_classic_dms14_table_example_documents_table13_columns_and_schemes():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh" in text
    assert 'scheme="classic"' in text
    assert 'scheme="DMS14"' in text
    assert "KB94" in text
    assert "WL07" in text
    assert "L00" in text
    assert "DMS14" in text
    assert "--header" in text
    assert "--notes" in text


def test_classic_dms14_table_example_formats_pipe_rows():
    spec = importlib.util.spec_from_file_location("pb6_mcmc_abundance_classic_dms14", EXAMPLE)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)

    class Args:
        png = "PNG278.8+04.9"
        name = "PB 6"

    class Result:
        value = 1.23e-4
        err_minus = 1.0e-6
        err_plus = 2.0e-6

    row = module._fmt_row(Args, "O/H", "CEL", "DMS14", Result())
    parts = row.split("|")
    assert len(parts) == 8
    assert parts[0].strip() == "PNG278.8+04.9"
    assert parts[1].strip() == "PB 6"
    assert parts[2].strip() == "O/H"
    assert parts[3].strip() == "CEL"
    assert parts[4].strip() == "DMS14"
    assert parts[5].strip() == "1.23000e-04"
    assert parts[6].strip() == "-1.00000e-06"
    assert parts[7].strip() == "2.00000e-06"
