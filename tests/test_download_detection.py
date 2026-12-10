from __future__ import annotations

from pathlib import Path

from chianti_tools.io import _find_extracted_chianti_dir


def test_find_extracted_chianti_dir_accepts_parent(tmp_path: Path):
    (tmp_path / "VERSION").write_text("test-version\n")
    (tmp_path / "o" / "o_3").mkdir(parents=True)
    (tmp_path / "o" / "o_3" / "o_3.elvlc").write_text("-1\n")
    assert _find_extracted_chianti_dir(tmp_path) == tmp_path


def test_find_extracted_chianti_dir_accepts_nested(tmp_path: Path):
    db = tmp_path / "database"
    (db / "VERSION").parent.mkdir(parents=True, exist_ok=True)
    (db / "VERSION").write_text("test-version\n")
    (db / "o" / "o_3").mkdir(parents=True)
    assert _find_extracted_chianti_dir(tmp_path) == db


def test_prompt_download_chianti_noninteractive_noop(monkeypatch, tmp_path: Path):
    import chianti_tools.io as cio

    monkeypatch.setattr(cio, "bundled_chianti_path", lambda: tmp_path / "missing_chianti")
    monkeypatch.setattr(cio, "_saved_chianti_path", lambda: None)
    monkeypatch.setattr(cio, "_DEFAULT_CHIANTI_ROOT", None)
    assert cio.prompt_download_chianti_if_missing(enabled=False) is None


def test_prompt_download_chianti_accepts_yes(monkeypatch, tmp_path: Path):
    import builtins
    import chianti_tools.io as cio

    dest = tmp_path / "chianti"
    called = {}

    def fake_download(version="latest", *, dest=None, clean=None, overwrite=False):
        called["version"] = version
        called["dest"] = dest
        called["clean"] = clean
        return dest or Path("/tmp/fake-chianti")

    monkeypatch.setattr(cio, "bundled_chianti_path", lambda: dest)
    monkeypatch.setattr(cio, "_saved_chianti_path", lambda: None)
    monkeypatch.setattr(cio, "_DEFAULT_CHIANTI_ROOT", None)
    monkeypatch.setattr(builtins, "input", lambda prompt: "y")
    monkeypatch.setattr(cio, "download_chianti", fake_download)
    out = cio.prompt_download_chianti_if_missing(enabled=True)
    assert out == Path("/tmp/fake-chianti")
    assert called["version"] == "11.0.2"
    assert called["dest"] is None
    assert called["clean"] is False


def test_update_chianti_wraps_qualified_overwrite(monkeypatch, tmp_path: Path):
    import chianti_tools.io as cio

    called = {}

    def fake_download(version="latest", *, dest=None, clean=None, overwrite=False):
        called["version"] = version
        called["dest"] = dest
        called["clean"] = clean
        called["overwrite"] = overwrite
        return tmp_path / "chianti"

    monkeypatch.setattr(cio, "download_chianti", fake_download)
    out = cio.update_chianti(dest=tmp_path / "chianti", clean=False)
    assert out == tmp_path / "chianti"
    assert called == {
        "version": "11.0.2",
        "dest": tmp_path / "chianti",
        "clean": False,
        "overwrite": True,
    }


def test_update_explicit_latest(monkeypatch, tmp_path):
    from chianti_tools import io
    called = {}
    def download(version, **kwargs):
        called.update(version=version, **kwargs)
    monkeypatch.setattr(io, 'download_chianti', download)
    io.update_chianti(version='latest', dest=tmp_path)
    assert called == dict(version='latest', dest=tmp_path, clean=False, overwrite=True)
