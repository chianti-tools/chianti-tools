from pathlib import Path

from chianti_tools import rc


def test_download_rc_oii_writes_expected_default_path(monkeypatch, tmp_path: Path):
    calls = []

    def fake_download(url, destination, *, label="download"):
        calls.append((url, Path(destination), label))
        Path(destination).write_text("fake OIIlines_ABC\n")

    monkeypatch.setattr(rc, "_download_with_progress", fake_download)
    out = rc.download_rc_oii(rc_root=tmp_path / "rc_data", url=rc.OII_SSB17_CDS_URL, build_orl_b=False)

    assert out == tmp_path / "rc_data" / "rc_o_iii_SSB17" / "OIIlines_ABC"
    assert out.exists()
    assert calls
    assert calls[0][0] == rc.OII_SSB17_CDS_URL
    assert calls[0][2] == "downloading OIIlines_ABC"


def test_download_rc_oii_skips_existing_without_overwrite(monkeypatch, tmp_path: Path):
    dest = tmp_path / "OIIlines_ABC"
    dest.write_text("existing\n")

    def fail_download(*args, **kwargs):  # pragma: no cover
        raise AssertionError("download should not be called")

    monkeypatch.setattr(rc, "_download_with_progress", fail_download)
    out = rc.download_rc_oii(dest=dest, overwrite=False)
    assert out == dest
    assert dest.read_text() == "existing\n"
