from __future__ import annotations

import numpy as np
from pathlib import Path

from chianti_tools import rc


def test_c_ii_reader_from_collection(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_collection"
    folder.mkdir(parents=True)
    (folder / "c_iii_aeff.dat").write_text("6151.43 1 2 3 4 5\n")
    data = rc.read_c_ii_rc_data(root)
    assert np.isclose(data["wavelength"][0], 6151.43)
    assert np.isclose(data["a"][0], 1.0)


def test_n_ii_reader_returns_tuple(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_collection"
    folder.mkdir(parents=True)
    (folder / "n_iii_aeff.dat").write_text("1 2 3\n4 5 6\n")
    # Enough tokens for parser; second numeric token is wavelength, last is BR.
    (folder / "n_iii_br.dat").write_text("1 4442.02 a b c d e f g h i j k l 0.5\n")
    coeff, br = rc.read_n_ii_rc_data(root)
    assert coeff["a"].shape[0] == 2
    assert np.isclose(br["wavelength"][0], 4442.02)


def test_ne_ii_reader_from_collection(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_collection"
    folder.mkdir(parents=True)
    (folder / "ne_iii_aeff.dat").write_text("3777.14 1 2 3 4 5 0.9\n")
    data = rc.read_ne_ii_rc_data(root)
    assert np.isclose(data["BR"][0], 0.9)


def test_new_reader_exports_exist():
    for name in [
        "read_c_ii_rc_data",
        "read_c_iii_rc_data",
        "read_n_ii_rc_data",
        "read_n_iii_rc_data",
        "read_o_ii_rc_data",
        "read_ne_ii_rc_data",
    ]:
        assert hasattr(rc, name)
