from __future__ import annotations

from pathlib import Path

from chianti_tools import rc


def test_rc_data_root_detection(tmp_path: Path):
    root = tmp_path / "rc_data"
    (root / "rc_SH95").mkdir(parents=True)
    assert rc._is_rc_data_root(root)


def test_find_extracted_rc_data_direct(tmp_path: Path):
    (tmp_path / "rc_SH95").mkdir()
    assert rc._find_extracted_rc_data(tmp_path) == tmp_path


def test_find_extracted_rc_data_nested(tmp_path: Path):
    nested = tmp_path / "repo-main" / "rc_data"
    (nested / "rc_SH95").mkdir(parents=True)
    assert rc._find_extracted_rc_data(tmp_path) == nested
