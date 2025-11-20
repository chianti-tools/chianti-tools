
from pathlib import Path

from chianti_tools.io import clean_chianti_folder


def test_clean_chianti_folder_preserves_only_chianti_ioneq(tmp_path):
    root = tmp_path / "chianti"
    root.mkdir()

    # Top-level files kept by the cleaner.
    (root / "VERSION").write_text("11.0.2\n")
    (root / "README_CHIANTI").write_text("README\n")

    # Standard direct-reader files are kept.
    ion_dir = root / "o" / "o_3"
    ion_dir.mkdir(parents=True)
    for suffix in [".elvlc", ".wgfa", ".scups", ".splups"]:
        (ion_dir / f"o_3{suffix}").write_text("keep\n")
    (ion_dir / "o_3.psplups").write_text("remove\n")

    # ioneq is now special: keep chianti.ioneq only.
    ioneq = root / "ioneq"
    ioneq.mkdir()
    (ioneq / "chianti.ioneq").write_text("keep ion fractions\n")
    (ioneq / "README").write_text("remove\n")
    sub = ioneq / "archive"
    sub.mkdir()
    (sub / "old.ioneq").write_text("remove\n")

    clean_chianti_folder(root, yes=True)

    assert (ioneq / "chianti.ioneq").exists()
    assert ioneq.exists()
    assert not (ioneq / "README").exists()
    assert not sub.exists()

    for suffix in [".elvlc", ".wgfa", ".scups", ".splups"]:
        assert (ion_dir / f"o_3{suffix}").exists()
    assert not (ion_dir / "o_3.psplups").exists()


def test_clean_chianti_folder_removes_empty_ioneq_without_chianti_file(tmp_path):
    root = tmp_path / "chianti"
    root.mkdir()
    ioneq = root / "ioneq"
    ioneq.mkdir()
    (ioneq / "other.ioneq").write_text("remove\n")

    clean_chianti_folder(root, yes=True)

    assert not ioneq.exists()
