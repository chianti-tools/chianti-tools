"""Optional conversion wrappers.

The full CHIANTI-to-AtomNeb and recombination-to-AtomNeb FITS converters are
kept as standalone scripts because they require Astropy.  This module provides a
small helper to run such scripts from Python without making Astropy a hard
dependency of the core package.
"""

from __future__ import annotations

from pathlib import Path
from typing import Sequence
import runpy
import sys


def run_converter(script: str | Path, argv: Sequence[str] | None = None) -> int:
    """Run a standalone converter script with the supplied arguments."""

    script = str(Path(script))
    old_argv = sys.argv[:]
    try:
        sys.argv = [script] + list(argv or [])
        runpy.run_path(script, run_name="__main__")
    except SystemExit as exc:
        return int(exc.code or 0)
    finally:
        sys.argv = old_argv
    return 0


def run_chianti2atomneb(script: str | Path = "chianti2atomneb.py", argv: Sequence[str] | None = None) -> int:
    """Run a standalone ``chianti2atomneb.py`` converter."""

    return run_converter(script, argv)


def run_rc2atomneb(script: str | Path = "rc2atomneb.py", argv: Sequence[str] | None = None) -> int:
    """Run a standalone ``rc2atomneb.py`` converter."""

    return run_converter(script, argv)
