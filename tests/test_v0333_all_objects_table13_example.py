from __future__ import annotations

import importlib.util
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "table13_mcmc_abundance_classic_dms14_all_objects.py"


def _load_example():
    examples_dir = str(ROOT / "examples")
    if examples_dir not in sys.path:
        sys.path.insert(0, examples_dir)
    spec = importlib.util.spec_from_file_location("table13_all_objects_example", EXAMPLE)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def test_all_objects_example_exists_and_documents_output_file():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "table13_mcmc_abundance_classic_dms14_all_objects.py" in text
    assert "table13_classic_dms14_mcmc.txt" in text
    assert "PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh" in text
    assert "--out" in text
    assert "--continue-on-error" in text
    assert "pb6_mcmc_abundance_classic_dms14" in text


def test_read_table13_objects_preserves_unique_order(tmp_path: Path):
    mod = _load_example()
    table13 = tmp_path / "table13.dat"
    table13.write_text(
        "PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh\n"
        "PNG001|Obj A|O/H|CEL|KB94|1|-0.1|0.2\n"
        "PNG001|Obj A|N/H|CEL|KB94|1|-0.1|0.2\n"
        "PNG002|Obj B|O/H|CEL|DMS14|1|-0.1|0.2\n",
        encoding="utf-8",
    )
    assert mod.read_table13_objects(table13) == [("PNG001", "Obj A"), ("PNG002", "Obj B")]


def test_filter_table_rows_keeps_only_pipe_rows():
    mod = _load_example()
    text = """
warning: something
PNG|Name|Ion|Type|ICF|Abund|ErrLow|ErrHigh
PNG001|Obj A       |O/H         |CEL    |DMS14   |1.00000e-04 |-1.00000e-05|1.00000e-05
Saved something
"""
    rows = mod._filter_table_rows(text)
    assert rows == ["PNG001|Obj A       |O/H         |CEL    |DMS14   |1.00000e-04 |-1.00000e-05|1.00000e-05"]
