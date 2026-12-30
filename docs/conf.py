"""Shared Sphinx configuration for Read the Docs and local documentation."""
from __future__ import annotations

import importlib.util
import os
import re
import sys
from pathlib import Path

DOCS = Path(__file__).resolve().parent
ROOT = DOCS.parent
SRC = ROOT / "src"
SPHINX = DOCS / "sphinx"
sys.path.insert(0, str(SRC))

# Autodoc must not prompt for multi-gigabyte atomic data downloads.
os.environ["CHIANTI_TOOLS_NO_PROMPT"] = "1"

project = "chianti-tools"
author = "Ashkbiz Danehkar"
_pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
_match = re.search(r'^version\s*=\s*["\']([^"\']+)["\']', _pyproject, re.MULTILINE)
if _match is None:
    raise RuntimeError("Cannot determine package version from pyproject.toml")
release = version = _match.group(1)

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
    "sphinx.ext.mathjax",
]

# MyST parses mathematics before Sphinx renders it through MathJax.
myst_enable_extensions = ["dollarmath", "amsmath"]
root_doc = "index"
source_suffix = {".rst": "restructuredtext", ".md": "markdown"}
# The active documentation is in sphinx/. The generated assets are still
# available to image and literalinclude directives, but are not documents.
exclude_patterns = [
    "_build", "sphinx/_build", "sphinx/index.rst", "sphinx/user_guide_.md", "sphinx/amr_*.md",
    "README.md", "CHANGELOG-legacy.md", "development_history.md", "scientific_scope.md", "user_guide.md", "user_guide_.md", "teff_pie_methods.md",
    "validation_report.md", "generated", "generated/**", "latex", "latex/**",
    "validation", "validation/**",
    "M12*.md", "development_roadmap.md",
    "chianti-tools-roadmap-*.md", "amr_observer_stream_m12_12_6.md",
    "Thumbs.db", ".DS_Store",
]

html_theme = "sphinx_rtd_theme"
html_static_path = ["sphinx/_static"]
html_logo = "sphinx/_static/chianti-tools-logo.png"
html_favicon = "sphinx/_static/favicon.ico"
html_css_files = ["custom.css"]
html_js_files = ["custom.js"]
html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 4,
    "logo_only": False,
}

# Preserve the grouped API reference and regenerate it from the current code.
_spec = importlib.util.spec_from_file_location(
    "chianti_tools_sphinx_api_reference", SPHINX / "generate_api_reference.py"
)
if _spec is None or _spec.loader is None:
    raise RuntimeError("Cannot load API reference generator")
_api_reference = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_api_reference)
_api_reference.build_api_reference(str(SRC), str(SPHINX / "api_reference.rst"))

numfig = True
numfig_format = {
    "figure": "Fig. %s",
    "table": "Table %s",
    "code-block": "Listing %s",
}


# M12.5j documentation amendment: two public PlasmaState classes exist.
# Resolve the FilterSelection constructor's synth type explicitly. Do not
# suppress Sphinx warnings or change the runtime annotation/physics API.
def _qualify_filter_selection_signature(app, what, name, obj, options,
                                        signature, return_annotation):
    if name == "chianti_tools.synth.filters.FilterSelection" and signature:
        fixed = re.sub(r"(?<![\w.])PlasmaState\b",
                       "chianti_tools.synth.model.PlasmaState", signature)
        if fixed != signature:
            return fixed, return_annotation
    return None


def setup(app):
    app.connect("autodoc-process-signature", _qualify_filter_selection_signature)
