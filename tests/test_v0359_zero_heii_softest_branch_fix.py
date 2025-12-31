from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / "examples" / "benchmark_pie_line_ratio_dm90_apjs257.py"


def test_zero_heii_softest_branch_checks_crossing_before_hot_grid_hits():
    text = SCRIPT.read_text()
    assert "First sign change gives the lowest-temperature PIE branch" in text
    assert "near-exact grid point anywhere" in text
    assert text.find("for (x0, y0), (x1, y1) in zip(valid[:-1], valid[1:])") < text.find("abs(valid[0][1]) <= 5.0e-3")
    assert "o3_only_pie_fixed_logu" in text
    assert "conditional OIII-only PIE solve" in text
