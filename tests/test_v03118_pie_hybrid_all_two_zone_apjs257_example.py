from __future__ import annotations

from pathlib import Path
import subprocess
import sys
import os

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "benchmark_pie_hybrid_teff_all_two_zone_apjs257.py"


def test_two_zone_all_object_hybrid_example_exists_and_allows_partial_o_he_set():
    text = EXAMPLE.read_text(encoding="utf-8")
    assert "All-object two-zone hybrid PIE Teff/logU benchmark" in text
    assert 'if _positive_value(d, "o_plusplus")' in text
    assert 'kwargs = {' in text
    assert '"o_plusplus": float(d["o_plusplus"])' in text
    assert 'kwargs["o_plus"] = float(d["o_plus"])' in text
    assert 'kwargs["he_plus"] = float(d["he_plus"])' in text
    assert 'kwargs["he_plusplus"] = float(d["he_plusplus"])' in text
    assert 'return "OHe-twozone"' in text
    assert 'return "OIII-only"' in text
    assert "columns: object, Te, Ne, O+/H, O++/H, He+/H, He++/H, mode" in text
    assert "--require-hepp" not in text


def test_two_zone_all_object_hybrid_example_help_runs():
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
    assert "table4" in proc.stdout
    assert "table6" in proc.stdout
    assert "table13" in proc.stdout
    assert "two-zone" in proc.stdout.lower()
