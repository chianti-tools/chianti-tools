"""Backward-compatible imports for the old core module.

New code should import from :mod:`chianti_tools.io`.
"""
from .io import *  # noqa: F401,F403
