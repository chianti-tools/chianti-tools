"""Release identity must follow metadata, not a previous milestone."""
import importlib.util
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location('ct_release_version', ROOT / 'qualification/release/release_version.py')
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_release_version_follows_project(tmp_path):
    p = tmp_path / 'src/chianti_tools'
    p.mkdir(parents=True)
    (tmp_path / 'pyproject.toml').write_text('[project]\nname="chianti-tools"\nversion="9.8.7"\n[other]\nversion="1.2.3"\n')
    (p / '__init__.py').write_text('__version__ = "9.8.7"\n')
    assert MODULE.release_version(tmp_path) == '9.8.7'
    (p / '__init__.py').write_text('__version__ = "9.8.6"\n')
    with pytest.raises(ValueError, match='Inconsistent release versions'):
        MODULE.release_version(tmp_path)


def test_current_release_version():
    import chianti_tools as ct
    assert MODULE.release_version(ROOT) == ct.__version__
