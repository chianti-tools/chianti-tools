from __future__ import annotations

import importlib.util
from pathlib import Path


def test_sphinx_conf_loads_local_api_generator_by_absolute_path():
    conf = Path('docs/sphinx/conf.py').read_text()
    assert 'spec_from_file_location' in conf
    assert 'generate_api_reference.py' in conf
    assert 'from generate_api_reference import build_api_reference' not in conf


def test_sphinx_conf_executes_from_outside_docs_directory(tmp_path, monkeypatch):
    # Reproduce Sphinx-like loading from an arbitrary working directory.  The
    # previous v0.3.19 config used a plain import and failed with
    # ModuleNotFoundError when docs/sphinx was not on sys.path.
    monkeypatch.chdir(tmp_path)
    conf_path = Path.cwd().parent / 'chianti-tools-0.3.19' / 'docs' / 'sphinx' / 'conf.py'
    if not conf_path.exists():
        conf_path = Path(__file__).resolve().parents[1] / 'docs' / 'sphinx' / 'conf.py'
    spec = importlib.util.spec_from_file_location('ct_sphinx_conf_test', conf_path)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    from chianti_tools import __version__
    assert module.release == __version__
