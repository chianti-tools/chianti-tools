from pathlib import Path


def test_sphinx_index_has_separate_api_reference_after_user_guide():
    index = Path("docs/sphinx/index.rst").read_text(encoding="utf-8")
    assert "   user_guide\n   api_reference\n   validation_report" in index


def test_api_reference_automodules_are_present():
    api = Path("docs/sphinx/api_reference.rst")
    text = api.read_text(encoding="utf-8")
    assert text.startswith("chianti-tool api reference")
    for module in [
        "chianti_tools.cel",
        "chianti_tools.rc",
        "chianti_tools.ext",
        "chianti_tools.cie",
        "chianti_tools.diagnostics",
        "chianti_tools.icf",
        "chianti_tools.xray",
    ]:
        assert f".. automodule:: {module}" in text
    assert ":members:" in text


def test_sidebar_default_navigation_script_is_configured():
    js_path = Path("docs/sphinx/_static/custom.js")
    js = js_path.read_text(encoding="utf-8")
    assert "expandItem(findTopLevelItem" in js
    assert "user_guide" in js
    assert "api_reference" in js
    assert "validation_report" in js
