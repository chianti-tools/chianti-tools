"""Public, offline tests of the C25 downloader; no third-party data payload."""
import hashlib
import io
import os
from pathlib import Path
import tarfile
import tempfile
import unittest
from unittest.mock import patch

import chianti_tools.cloudy_data as cd


def sha(b):
    return hashlib.sha256(b).hexdigest()


class TestCloudyDownload(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.content = {"table.dat": b"small synthetic data\n", "rates.dat": b"synthetic rates\n"}
        self.files = {n: (len(b), sha(b)) for n, b in self.content.items()}
        self.aliases = {"alias.dat": "table.dat"}
        for p in [patch.object(cd, "CLOUDY_C25_FILES", self.files),
                  patch.object(cd, "CLOUDY_C25_ALIASES", self.aliases),
                  patch.object(cd, "_CLOUDY_ROOT", None),
                  patch.object(cd.io, "_read_datapath_entries", return_value={}),
                  patch.object(cd.io, "_write_datapath_entry"),
                  patch.object(cd, "bundled_cloudy_path", return_value=self.root/"cloudy_data"),
                  patch.dict(os.environ, {"CHIANTI_TOOLS_CLOUDY_DATA": "", "CLOUDY_DATA": "",
                                          "CHIANTI_TOOLS_NO_PROMPT": "1"})]:
            p.start()
            self.addCleanup(p.stop)

    def archive(self, *, prefix="c25.00/data/", wrong=False, duplicate=False,
                missing=False, bad_link=False):
        path = self.root/"input.tar.gz"
        with tarfile.open(path, "w:gz") as t:
            def add(name, value):
                m = tarfile.TarInfo(name)
                m.size = len(value)
                t.addfile(m, io.BytesIO(value))
            for name, data in self.content.items():
                if missing and name == "rates.dat":
                    continue
                add(prefix+name, data.replace(b"small", b"wrong") if wrong else data)
            a = tarfile.TarInfo(prefix+"alias.dat")
            a.type = tarfile.SYMTYPE
            a.linkname = "../../escape" if bad_link else "table.dat"
            t.addfile(a)
            add("c25.00/source/unused.cpp", b"not extracted")
            add("../../escape", b"not extracted")
            if duplicate:
                add(prefix+"table.dat", self.content["table.dat"])
        return path

    def metadata(self, archive):
        return {"id": 16946071, "files": [
            {"key": "c25.00.tar.gz", "size": archive.stat().st_size,
             "checksum": "sha256:"+sha(archive.read_bytes())},
            {"key": "unrelated", "size": 1, "checksum": "md5:"+"0"*32}]}

    def test_public_manifest(self):
        from chianti_tools._cloudy_c25_manifest import CLOUDY_C25_FILES, CLOUDY_C25_ALIASES
        self.assertEqual(len(CLOUDY_C25_FILES), 43)
        self.assertEqual(len(CLOUDY_C25_ALIASES), 2)

    def test_local_flat_install_and_reuse(self):
        a = self.archive(prefix="")
        with patch.object(cd, "resolve_cloudy_archive", side_effect=AssertionError("network")):
            p = cd.download_cloudy_data(dest=self.root/"cloudy_data", archive=a)
            self.assertEqual(set(x.name for x in p.iterdir()), set(self.files)|set(self.aliases))
            self.assertFalse((p/"alias.dat").is_symlink())
            self.assertEqual((p/"alias.dat").read_bytes(), self.content["table.dat"])
            self.assertEqual(cd.cloudy_data_path("rates.dat"), p/"rates.dat")
            self.assertEqual(cd.download_cloudy_data(dest=p), p)
        self.assertFalse((self.root/"escape").exists())

    def test_download_metadata_and_checksum(self):
        a = self.archive()
        with patch.object(cd, "_get_json", return_value=self.metadata(a)), \
             patch.object(cd.io, "_download_with_progress",
                          side_effect=lambda url, path, **kw: path.write_bytes(a.read_bytes())):
            m = cd.resolve_cloudy_archive()
            self.assertIn("/16946071/files/c25.00.tar.gz", m.url)
            p = cd.download_cloudy_data(dest=self.root/"data")
        self.assertEqual(cd.verify_cloudy_data(p), p)
        self.assertFalse(list(self.root.glob(".cloudy_download_*")))

    def test_archive_checksum_failure(self):
        a = self.archive()
        m = self.metadata(a)
        m["files"][0]["checksum"] = "sha256:"+"0"*64
        with patch.object(cd, "_get_json", return_value=m), \
             patch.object(cd.io, "_download_with_progress",
                          side_effect=lambda url, path, **kw: path.write_bytes(a.read_bytes())):
            with self.assertRaisesRegex(RuntimeError, "integrity"):
                cd.download_cloudy_data(dest=self.root/"data")
        self.assertFalse((self.root/"data").exists())

    def test_bad_metadata(self):
        a = self.archive()
        for key in ("id", "files"):
            m = self.metadata(a)
            m[key] = 0 if key == "id" else []
            with patch.object(cd, "_get_json", return_value=m):
                with self.assertRaises(RuntimeError):
                    cd.resolve_cloudy_archive()

    def test_partial_corrupt_duplicate_and_link_fail_closed(self):
        for kwargs in ({"missing": True}, {"wrong": True}, {"duplicate": True}, {"bad_link": True}):
            with self.subTest(kwargs=kwargs):
                a = self.archive(**kwargs)
                dest = self.root/"data"
                with self.assertRaises(RuntimeError):
                    cd.download_cloudy_data(dest=dest, archive=a)
                self.assertFalse(dest.exists())
                self.assertFalse(list(self.root.glob(".cloudy_download_*")))

    def test_incompatible_target_preserved(self):
        d = self.root/"data"
        d.mkdir()
        (d/"custom").write_text("keep")
        with self.assertRaises(ValueError):
            cd.download_cloudy_data(dest=d, archive=self.archive())
        self.assertEqual((d/"custom").read_text(), "keep")

    def test_discovery_and_corruption(self):
        p = cd.download_cloudy_data(dest=self.root/"external", archive=self.archive())
        with patch.object(cd, "_CLOUDY_ROOT", None), patch.dict(os.environ, {"CLOUDY_DATA": str(p)}):
            self.assertEqual(cd.get_cloudy_root(), p)
            (p/"table.dat").write_bytes(b"x"*len(self.content["table.dat"]))
            self.assertIsNone(cd.get_cloudy_root())
            with self.assertRaises(FileNotFoundError):
                cd.cloudy_data_path("table.dat")
            with self.assertRaises(ValueError):
                cd.cloudy_data_path("../table.dat")

    def test_prompt_opt_in(self):
        with patch("builtins.input", side_effect=AssertionError("unexpected prompt")):
            self.assertIsNone(cd.prompt_download_cloudy_if_missing())
        with patch("builtins.input", return_value="n"), patch.object(cd, "download_cloudy_data") as dl:
            self.assertIsNone(cd.prompt_download_cloudy_if_missing(enabled=True))
            dl.assert_not_called()
        with patch("builtins.input", return_value="yes"), patch.object(cd, "download_cloudy_data", return_value=self.root):
            self.assertEqual(cd.prompt_download_cloudy_if_missing(enabled=True), self.root)


if __name__ == "__main__":
    unittest.main()
