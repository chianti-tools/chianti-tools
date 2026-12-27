"""Offline qualification of pinned Zenodo acquisition; real archives optional."""
import dataclasses
import hashlib
import io
import os
from pathlib import Path
import re
import shutil
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import numpy as np
import chianti_tools as ct
from chianti_tools import rc, supplemental_data as data


class SupplementalDataTest(unittest.TestCase):
    def test_pins(self):
        self.assertEqual(data.DATA_VERSION, "1.0.0")
        self.assertEqual(data.DATA_DOI, "10.5281/zenodo.25700590")
        self.assertEqual(len(data.DATA_ARCHIVES), 4)
        for spec in data.DATA_ARCHIVES.values():
            self.assertIn("/records/25700590/files/", spec.url)
            self.assertEqual(len(spec.sha256), 64)

    def test_archive_rejects_checksum_and_unsafe_member(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bad = root / "bad.tar.gz"
            bad.write_bytes(b"bad")
            with self.assertRaises(RuntimeError):
                data.stage_archive("hydrogenic_data", root, archive=bad)
            for name, kind in [("../escape", tarfile.REGTYPE),
                               ("hydrogenic_data/link", tarfile.SYMTYPE)]:
                with self.subTest(name=name), tempfile.TemporaryDirectory() as td:
                    path = Path(td)
                    archive = path / "bad.tar.gz"
                    with tarfile.open(archive, "w:gz") as t:
                        entry = tarfile.TarInfo(name)
                        entry.type = kind
                        entry.linkname = "/tmp/escape"
                        t.addfile(entry, io.BytesIO(b"") if kind == tarfile.REGTYPE else None)
                    spec = dataclasses.replace(data.DATA_ARCHIVES["hydrogenic_data"],
                                               size=archive.stat().st_size, sha256=data.sha256(archive))
                    with patch.dict(data.DATA_ARCHIVES, {"hydrogenic_data": spec}):
                        with self.assertRaises(ValueError):
                            data.stage_archive("hydrogenic_data", path, archive=archive)

    def test_merge_preserves_unrelated_and_rejects_conflict(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            stage, dest, work = [root / k for k in ("stage", "dest", "work")]
            for p in (stage, dest, work):
                p.mkdir()
            (dest / "optional").write_text("keep")
            (dest / "shared").write_text("original")
            (stage / "shared").write_text("updated")
            with self.assertRaises(ValueError):
                data.install_tree(stage, dest, work)
            self.assertEqual((dest / "shared").read_text(), "original")
            shutil.rmtree(work / "merged")
            data.install_tree(stage, dest, work, overwrite=True)
            self.assertEqual((dest / "optional").read_text(), "keep")
            self.assertEqual((dest / "shared").read_text(), "updated")

    def test_no_implicit_network(self):
        with patch.object(data, "get_hydrogenic_root", return_value=None), \
             patch.object(data, "download_hydrogenic_data", side_effect=AssertionError("network")):
            self.assertIsNone(data.prompt_download_hydrogenic_if_missing(enabled=False))

    def test_explicit_legacy_rc_download_and_cli(self):
        from chianti_tools import cli
        import zipfile
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            oldzip = root / "legacy.zip"
            with zipfile.ZipFile(oldzip, "w") as z:
                z.writestr("repo/rc_data/rc_SH95/example.dat", "example")
            def fake_download(url, target, **kw):
                if url == rc.RC_DATA_ZIP_URL:
                    shutil.copyfile(oldzip, target)
                else:
                    self.assertEqual(url, rc.OII_SSB17_CDS_URL)
                    Path(target).write_text("raw O II fixture")
            with patch.object(rc, "_download_with_progress", side_effect=fake_download), \
                 patch.object(rc, "_write_datapath_entry"), patch.object(rc, "_DEFAULT_RC_ROOT", None):
                r = ct.download_rc(dest=root / "rc_data", url=rc.RC_DATA_ZIP_URL)
                self.assertTrue((r / "rc_SH95/example.dat").exists())
                dest = ct.download_rc_oii(rc_root=r, url=rc.OII_SSB17_CDS_URL, build_orl_b=False)
                self.assertEqual(dest.read_text(), "raw O II fixture")
            for command, function in [("download-hydrogenic", "download_hydrogenic_data"),
                                      ("download-heliumlike", "download_heliumlike_data"),
                                      ("download-rc", "download_rc"), ("download-rc-oii", "download_rc_oii")]:
                with patch.object(ct, function) as fn:
                    self.assertEqual(cli.main([command, "--dest", "target", "--archive", "archive", "--overwrite"]), 0)
                    fn.assert_called_once_with(dest="target", archive="archive", overwrite=True)

    @unittest.skipUnless(os.environ.get("CHIANTI_TOOLS_ZENODO_ARCHIVES"), "requires four published archives")
    def test_real_archives_default_urls_and_parser(self):
        archives = Path(os.environ["CHIANTI_TOOLS_ZENODO_ARCHIVES"])
        urls = {s.url: s for s in data.DATA_ARCHIVES.values()}
        calls = []
        def fake_download(url, destination, **kwargs):
            spec = urls[url]
            src = archives / spec.filename
            self.assertEqual(hashlib.md5(src.read_bytes()).hexdigest(), spec.md5)
            calls.append(url)
            shutil.copyfile(src, destination)
        with tempfile.TemporaryDirectory() as tmp, \
             patch.object(data.io, "_write_datapath_entry"), \
             patch.object(rc, "_write_datapath_entry"), \
             patch.object(data.io, "_download_with_progress", side_effect=fake_download), \
             patch.object(rc, "_download_with_progress", side_effect=fake_download), \
             patch.dict(data._ROOTS, clear=True), \
             patch.object(rc, "_DEFAULT_RC_ROOT", None):
            root = Path(tmp)
            h = ct.download_hydrogenic_data(dest=root / "hydrogenic_data")
            he = ct.download_heliumlike_data(dest=root / "heliumlike_data")
            self.assertEqual(ct.hydrogenic_data_path("h_iso_recomb.dat"), h / "h_iso_recomb.dat")
            self.assertEqual(ct.heliumlike_data_path("he1_cs.dat"), he / "he1_cs.dat")
            r = root / "rc_data"
            full = ct.download_rc_oii(rc_root=r)
            checksum = data.sha256(full)
            self.assertEqual(ct.download_rc(dest=r), r)
            self.assertEqual(data.sha256(full), checksum)
            cache = full.parent / "OIIlines_ABC_ORL_b"
            cache_checksum = data.sha256(cache)
            self.assertEqual(ct.download_rc_oii(rc_root=r), full)
            self.assertEqual(data.sha256(cache), cache_checksum)
            self.assertEqual(ct.download_rc(dest=r), r)
            self.assertEqual(len(calls), 4)
            # Offline reinstallation with the same pins, reverse install order.
            r2 = root / "rc_offline"
            ct.download_rc(dest=r2, archive=archives / "rc_data.tar.gz")
            full2 = ct.download_rc_oii(rc_root=r2, archive=archives / "rc_oii.tar.gz")
            self.assertEqual(data.sha256(full2), checksum)
            self.assertEqual(data.sha256(full2.parent / cache.name), cache_checksum)
            for key, path in [("hydrogenic_data", h), ("heliumlike_data", he)]:
                getattr(ct, "download_" + key)(dest=path, archive=archives / data.DATA_ARCHIVES[key].filename)
            expected = {}
            header = re.compile(r"Line\s+(\d+)\s+Wavelength\s+\[A\]\s*([\d.]+).*Case\s+([ABC])")
            with full.open() as f:
                for line in f:
                    match = header.search(line)
                    if match:
                        expected[(int(match[1]), match[3])] = float(match[2])
            optical = rc._read_o_ii_ssb17_orl_b_cache(cache)
            self.assertEqual(len(optical["rows"]), 2433)
            for case in "ABC":
                result = rc._parse_o_ii_ssb17_text_source(full, case=case)
                self.assertEqual(len(result["rows"]), 8889)
                for row in result["rows"]:
                    self.assertEqual(row["Aeff"].shape, (25, 16))
                    self.assertEqual(row["Wavelength"], expected[(row["IND"], case)])
                if case == "B":
                    subset = [row for row in result["rows"] if 3500 <= row["Wavelength"] <= 9000]
                    self.assertEqual(len(subset), len(optical["rows"]))
                    for row, saved in zip(subset, optical["rows"]):
                        self.assertEqual(row["IND"], saved["IND"])
                        self.assertEqual(row["Wavelength"], saved["Wavelength"])
                        np.testing.assert_array_equal(row["Aeff"], saved["Aeff"])
            self.assertGreater(max(expected.values()), 1e7)


if __name__ == "__main__":
    unittest.main()
