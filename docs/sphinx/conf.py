project = "chianti-tools"
author = "Ashkbiz Danehkar"
release = "0.3.131.1"

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
]

templates_path = ["_templates"]
exclude_patterns = []

html_theme = "sphinx_rtd_theme"

# Static assets for the HTML documentation.
html_static_path = ["_static"]
html_logo = "_static/chianti-tools-logo.png"
html_favicon = "_static/favicon.ico"

# Custom sidebar styling and navigation behavior.
html_css_files = ["custom.css"]
html_js_files = ["custom.js"]


import importlib.util
import os
import sys
from pathlib import Path

_CONF_DIR = Path(__file__).resolve().parent
_SRC_DIR = (_CONF_DIR / "../../src").resolve()
sys.path.insert(0, str(_SRC_DIR))

# Regenerate the grouped API reference from the current source tree at build time.
# Load the local generator by absolute path so `make html` works regardless of
# Sphinx's current working directory or sys.path behavior.
_GENERATOR_PATH = _CONF_DIR / "generate_api_reference.py"
_spec = importlib.util.spec_from_file_location("chianti_tools_sphinx_api_reference", _GENERATOR_PATH)
if _spec is None or _spec.loader is None:
    raise RuntimeError(f"Could not load API reference generator: {_GENERATOR_PATH}")
_api_reference = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_api_reference)
_api_reference.build_api_reference(str(_SRC_DIR), str(_CONF_DIR / "api_reference.rst"))


html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 4,
    "logo_only": False,
}

# Number figures/tables/listings for MyST {numref} references.
numfig = True

numfig_format = {
    "figure": "Fig. %s",
    "table": "Table %s",
    "code-block": "Listing %s",
}
