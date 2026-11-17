"""Thin setuptools hook; metadata is entirely in pyproject.toml."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from setuptools import setup

spec = spec_from_file_location("chianti_tools_build_support", Path(__file__).with_name("build_support.py"))
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load build_support.py")
support = module_from_spec(spec)
spec.loader.exec_module(support)
setup(distclass=support.ChiantiDistribution, cmdclass={
    "build_py": support.ChiantiBuildPy,
    "bdist_wheel": support.ChiantiWheel,
    "editable_wheel": support.ChiantiEditableWheel,
    "sdist": support.ChiantiSdist,
})
