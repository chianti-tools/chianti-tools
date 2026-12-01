from pathlib import Path
import runpy


def test_sphinx_sidebar_subtitle_css_is_configured():
    conf = runpy.run_path(str(Path("docs/sphinx/conf.py").resolve()))
    css = Path("docs/sphinx/_static/custom.css")

    assert conf["html_css_files"] == ["custom.css"]
    assert conf["html_js_files"] == ["custom.js"]
    assert css.exists()
    text = css.read_text(encoding="utf-8")
    assert "Plasma Diagnostic and Analysis Tools for the CHIANTI Atomic Database" in text
    assert ".wy-side-nav-search > a::after" in text
