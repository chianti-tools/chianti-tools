from pathlib import Path
import importlib.util


def _load_module():
    root = Path(__file__).resolve().parents[1]
    path = root / "examples" / "benchmark_pie_line_ratio_dm90_apjs257.py"
    spec = importlib.util.spec_from_file_location("benchmark_pie_line_ratio_dm90_apjs257", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_zero_heii_option_and_status_are_documented():
    root = Path(__file__).resolve().parents[1]
    text = (root / "examples" / "benchmark_pie_line_ratio_dm90_apjs257.py").read_text()
    assert "--include-zero-heii" in text
    assert "zero_HeII_no_unique_PIE" in text
    assert "HeII/Hb" in text
    assert "status" in text


def test_iter_objects_can_include_missing_heii():
    mod = _load_module()
    lines = {
        "A": {"oiii_5007": 100.0, "heii_4686": 1.0},
        "B": {"oiii_5007": 200.0},
        "C": {"oiii_5007": 300.0, "heii_4686": 0.0},
        "D": {"heii_4686": 2.0},
    }
    assert list(mod._iter_objects(lines)) == ["A", "B", "C"]
    assert list(mod._iter_objects(lines, include_zero_heii=False)) == ["A"]
    assert list(mod._iter_objects(lines, include_zero_heii=True)) == ["A", "B", "C"]
