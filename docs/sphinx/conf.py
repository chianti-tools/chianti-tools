"""Local Sphinx entry point; reuse the Read the Docs configuration."""
from pathlib import Path
import runpy

_shared = runpy.run_path(str(Path(__file__).resolve().parents[1] / "conf.py"))
globals().update({key: value for key, value in _shared.items() if not key.startswith("_")})

# Paths here are relative to docs/sphinx rather than docs/.
exclude_patterns = ["_build", "user_guide_.md", "amr_*.md", "Thumbs.db", ".DS_Store"]
html_static_path = ["_static"]
html_logo = "_static/chianti-tools-logo.png"
html_favicon = "_static/favicon.ico"
