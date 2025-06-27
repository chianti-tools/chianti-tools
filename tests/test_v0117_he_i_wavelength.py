from __future__ import annotations

from pathlib import Path
import inspect
import numpy as np

from chianti_tools import rc


def test_he_i_wavelength_to_linenum_from_table(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_he_ii_PFSD12"
    folder.mkdir(parents=True)
    (folder / "he_ii_wavelength.dat").write_text(
        "4121 & 5s & 2p\n"
        "4388 & 5d & 2p\n"
        "4438 & 5s & 2p\n"
        "4471 & 4d & 2p\n"
    )
    assert rc.he_i_wavelength_to_linenum(4471.50, rc_root=root, tolerance=2.0) == 4


def test_real_pfsd12_linenum_mapping_for_4471_when_table_available(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_he_ii_PFSD12"
    folder.mkdir(parents=True)
    waves = [2945,3188,3614,3889,3965,4026,4121,4388,4438,4471,4713]
    (folder / "he_ii_wavelength.dat").write_text("\n".join(f"{w} & u & l" for w in waves))
    assert rc.he_i_wavelength_to_linenum(4471.50, rc_root=root, tolerance=2.0) == 10


def test_he_i_calc_signatures_accept_wavelength_keyword():
    sig = inspect.signature(rc.calc_emiss_he_i_rl)
    assert "wavelength" in sig.parameters
    assert "linenum" in sig.parameters
    sig2 = inspect.signature(rc.calc_abund_he_i_rl)
    assert "wavelength" in sig2.parameters
    assert "linenum" in sig2.parameters
