project = "chianti-tools"
author = "Ashkbiz Danehkar"
release = "0.1.22"

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
]

templates_path = ["_templates"]
exclude_patterns = []

html_theme = "sphinx_rtd_theme"

import os
import sys
sys.path.insert(0, os.path.abspath("../../src"))


html_theme_options = {
    "collapse_navigation": False,
    "navigation_depth": 4,
}
