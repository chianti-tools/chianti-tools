from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "benchmark_pie_hybrid_teff_all_apjs257.py"


def test_all_object_hybrid_example_exists_and_uses_o3_only_branch():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "All-object hybrid PIE Teff/logU benchmark" in text
    assert "require a detected He++ abundance" in text
    assert "OIII-only" in text
    assert "--require-hepp" in text
    assert '"o_plusplus"' in text
    assert "pie.calc_teff_hybrid(**kwargs)" in text


def test_all_object_selector_requires_only_o_plusplus_by_default():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert 'if "o_plusplus" not in d' in text
    assert "require_hepp" in text
    assert "he_plusplus" in text
    assert "needed = (\"o_plus\", \"o_plusplus\", \"he_plus\", \"he_plusplus\")" not in text


def test_all_object_hybrid_example_help_runs():
    import os
    import subprocess
    import sys

    env = dict(os.environ)
    env["PYTHONPATH"] = str(ROOT / "src") + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, str(EXAMPLE), "--help"],
        check=True,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
    )
    assert "--require-hepp" in proc.stdout
    assert "table4" in proc.stdout
