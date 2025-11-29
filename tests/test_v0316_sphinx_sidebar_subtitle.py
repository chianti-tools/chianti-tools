from pathlib import Path


def test_sphinx_sidebar_subtitle_css_is_configured():
    conf = Path("docs/sphinx/conf.py").read_text(encoding="utf-8")
    css = Path("docs/sphinx/_static/custom.css")

    assert 'html_css_files = ["custom.css"]' in conf
    assert 'html_js_files = ["custom.js"]' in conf
    assert css.exists()
    text = css.read_text(encoding="utf-8")
    assert "Plasma Diagnostic and Analysis Tools for the CHIANTI Atomic Database" in text
    assert ".wy-side-nav-search > a::after" in text
