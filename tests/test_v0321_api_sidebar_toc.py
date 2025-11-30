from pathlib import Path


def test_api_reference_has_local_module_contents():
    text = Path("docs/sphinx/api_reference.rst").read_text(encoding="utf-8")
    assert ".. contents:: Module groups" in text
    assert "   :local:" in text
    assert "   :depth: 2" in text


def test_sidebar_does_not_collapse_current_api_reference():
    js = Path("docs/sphinx/_static/custom.js").read_text(encoding="utf-8")
    assert "function isCurrentItem" in js
    assert "if (!li || isCurrentItem(li)) return;" in js
    assert "if (isCurrentItem(apiReference)) expandItem(apiReference);" in js
    assert "isIndexPage()" in js
