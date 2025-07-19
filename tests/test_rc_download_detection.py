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


def test_prompt_download_rc_noninteractive_noop(monkeypatch, tmp_path: Path):
    monkeypatch.setattr(rc, "bundled_rc_path", lambda: tmp_path / "missing_rc_data")
    monkeypatch.setattr(rc, "_saved_rc_path", lambda: None)
    monkeypatch.setattr(rc, "_DEFAULT_RC_ROOT", None)
    assert rc.prompt_download_rc_if_missing(enabled=False) is None


def test_prompt_download_rc_accepts_yes(monkeypatch, tmp_path: Path):
    import builtins

    dest = tmp_path / "rc_data"
    called = {}

    def fake_download(*, dest=None, overwrite=False, url=rc.RC_DATA_ZIP_URL):
        called["dest"] = dest
        return dest or Path("/tmp/fake-rc-data")

    monkeypatch.setattr(rc, "bundled_rc_path", lambda: dest)
    monkeypatch.setattr(rc, "_saved_rc_path", lambda: None)
    monkeypatch.setattr(rc, "_DEFAULT_RC_ROOT", None)
    monkeypatch.setattr(builtins, "input", lambda prompt: "y")
    monkeypatch.setattr(rc, "download_rc", fake_download)
    out = rc.prompt_download_rc_if_missing(enabled=True)
    assert out == Path("/tmp/fake-rc-data")
    assert called["dest"] is None
