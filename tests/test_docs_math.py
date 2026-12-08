"""Keep display mathematics isolated from prose in the Markdown guides."""
import re
from pathlib import Path

import pytest

DOCS = Path(__file__).resolve().parents[1] / "docs"


@pytest.mark.parametrize("name", ["user_guide.md", "sphinx/user_guide.md",
                                  "teff_pie_methods.md", "sphinx/teff_pie_methods.md"])
def test_display_math_delimiters(name):
    lines = (DOCS / name).read_text(encoding="utf-8").splitlines()
    fence = None
    start = None
    count = 0
    for i, line in enumerate(lines):
        marker = re.match(r"^\s*(`{3,}|~{3,})(.*)$", line)
        if fence:
            if marker and marker[1][0] == fence[0] and len(marker[1]) >= len(fence) and not marker[2].strip():
                fence = None
            continue
        if marker:
            assert start is None, (name, i + 1, "code fence inside math")
            fence = marker[1]
            continue
        assert line.strip() not in (r"\[", r"\]"), (name, i + 1)
        if "$$" not in line:
            if start is not None:
                assert line.strip(), (name, i + 1, "blank line inside math")
            continue
        assert line == "$$", (name, i + 1, "standalone delimiters required")
        if start is None:
            assert i == 0 or not lines[i - 1].strip(), (name, i + 1)
            start = i
        else:
            assert i > start + 1, (name, i + 1, "empty math")
            assert i == len(lines) - 1 or not lines[i + 1].strip(), (name, i + 1)
            start = None
            count += 1
    assert start is None, (name, "unclosed display math")
    assert count > 0


def test_user_guide_copies_match():
    assert (DOCS / "user_guide.md").read_bytes() == (DOCS / "sphinx/user_guide.md").read_bytes()
