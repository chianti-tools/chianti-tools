from __future__ import annotations

import importlib.util
from pathlib import Path


def _load_benchmark_module():
    root = Path(__file__).resolve().parents[1]
    path = root / "examples" / "benchmark_pie_line_ratio_dm90_apjs257.py"
    spec = importlib.util.spec_from_file_location("benchmark_pie_line_ratio_dm90_apjs257", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_v0349_main_example_labels_he_rich_case_and_optional_ionic_diagnostics():
    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "pie_teff_logu_from_o_he.py").read_text()
    assert "One-zone blackbody PIE line-ratio solve: abundance-feasible He-rich case" in text
    assert "--include-ionic-diagnostics" in text
    assert "diagnostic sensitivity value only" in text


def test_v0349_apjs257_benchmark_parsers(tmp_path):
    mod = _load_benchmark_module()
    table4 = tmp_path / "table4.dat"
    table6 = tmp_path / "table6.dat"
    table13 = tmp_path / "table13.dat"
    table4.write_text(
        "PNG000.0+00.0|Obj A        |D21 |5006.84 |[O III]  |5007.00 | 10.0    | 1.0| 123.4   | 1.0| 1.0 |F1    |x|y| 1| 1\n"
        "PNG000.0+00.0|Obj A        |D21 |4685.68 |He II     |4686.00 |  5.0    | 1.0|  12.3   | 1.0| 1.0 |3.4   |x|y| 1| 1\n"
    )
    table6.write_text(
        "PNG000.0+00.0|Obj A        |Te   |[O III]   |(4958.91+5006.84)/(4363.21)                                      | 12000    |  -100    |  100\n"
        "PNG000.0+00.0|Obj A        |Ne   |[S II]    |(6730.82)/(6716.44)                                              |  2000    |  -100    |  100\n"
    )
    table13.write_text(
        "PNG000.0+00.0|Obj A        |He/H        |ORL    |        |1.20000e-01 |-1.0e-03|1.0e-03\n"
        "PNG000.0+00.0|Obj A        |O/H         |CEL    |KB94    |4.50000e-04 |-1.0e-05|1.0e-05\n"
    )
    lines = mod._read_lines_table4(table4)
    cond = mod._read_conditions_table6(table6)
    abund = mod._read_abundances_table13(table13)
    assert lines["Obj A"]["oiii_5007"] == 123.4
    assert lines["Obj A"]["heii_4686"] == 12.3
    assert cond["Obj A"]["te"] == 12000.0
    assert cond["Obj A"]["ne"] == 2000.0
    assert abund["Obj A"]["he_h"] == 0.12
    assert abund["Obj A"]["o_h"] == 4.5e-4
