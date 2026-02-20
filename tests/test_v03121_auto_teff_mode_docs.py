from __future__ import annotations

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def test_auto_teff_modes_are_documented_in_markdown_and_latex():
    files = [
        ROOT / "docs" / "user_guide.md",
        ROOT / "docs" / "sphinx" / "user_guide.md",
        ROOT / "docs" / "latex" / "user_guide.tex",
    ]
    for path in files:
        text = path.read_text(encoding="utf-8")
        assert "auto_teff_mode" in text or "auto\\_teff\\_mode" in text
        assert "emission_proxy" in text or "emission\\_proxy" in text
        assert "twozone_ionic" in text or "twozone\\_ionic" in text
