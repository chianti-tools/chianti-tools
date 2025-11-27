from pathlib import Path


def test_sphinx_sidebar_subtitle_css_is_configured():
    conf = Path("docs/sphinx/conf.py").read_text(encoding="utf-8")
    css = Path("docs/sphinx/_static/custom.css")

    assert 'html_css_files = ["custom.css"]' in conf
    assert css.exists()
    text = css.read_text(encoding="utf-8")
    assert "Atomic data tools for nebular and X-ray plasma diagnostics" in text
    assert ".wy-side-nav-search > a::after" in text
