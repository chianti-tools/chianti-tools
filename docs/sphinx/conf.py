project = "chianti-tools"
author = "Ashkbiz Danehkar"
release = "0.3.19"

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


import os
import sys
sys.path.insert(0, os.path.abspath("../../src"))

# Regenerate the grouped API reference from the current source tree at build time.
from generate_api_reference import build_api_reference
build_api_reference(os.path.abspath("../../src"), os.path.abspath("api_reference.rst"))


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
