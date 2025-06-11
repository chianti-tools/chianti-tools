project = "chianti-raw"
author = "Ashkbiz Danehkar"
release = "0.1.0"

extensions = [
    "myst_parser",
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",
]

templates_path = ["_templates"]
exclude_patterns = []

html_theme = "alabaster"

import os
import sys
sys.path.insert(0, os.path.abspath("../../src"))
