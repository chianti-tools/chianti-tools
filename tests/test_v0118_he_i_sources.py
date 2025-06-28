from __future__ import annotations

import numpy as np
from pathlib import Path

from chianti_tools import rc


def _make_pfsd_file(path: Path, value: float):
    # 21 temperatures x 14 densities = 294 rows, 46 cols. Put log emissivity in
    # linenum 10 => column 11 (T, ne, then line columns).
    rows = []
    for T in 1000.0 * (np.arange(21) + 5):
        for logne in np.arange(14) + 1:
            row = [T, 10.0 ** logne] + [-30.0] * 44
            row[11] = value
            rows.append(" ".join(str(x) for x in row))
    path.write_text("\n".join(rows) + "\n")


def test_read_he_i_aeff_default_prefers_pfsd13(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_he_ii_PFSD12"
    folder.mkdir(parents=True)
    _make_pfsd_file(folder / "he_ii_aeff_PFSD12.dat", -26.0)
    _make_pfsd_file(folder / "he_ii_aeff_PFSD13.dat", -25.0)
    (folder / "he_ii_wavelength.dat").write_text("4471 & upper & lower\n")
    data = rc.read_he_i_aeff(root)
    assert data["source"] == "PFSD13"
    assert np.isclose(rc.calc_emiss_he_i_rl(10000.0, 5000.0, 4471.5, data["aeff"]), 1e-25)


def test_read_he_i_aeff_can_choose_pfsd12(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_he_ii_PFSD12"
    folder.mkdir(parents=True)
    _make_pfsd_file(folder / "he_ii_aeff_PFSD12.dat", -26.0)
    _make_pfsd_file(folder / "he_ii_aeff_PFSD13.dat", -25.0)
    (folder / "he_ii_wavelength.dat").write_text("4471 & upper & lower\n")
    data = rc.read_he_i_aeff(root, source="PFSD12")
    assert data["source"] == "PFSD12"
    assert np.isclose(rc.calc_emiss_he_i_rl(10000.0, 5000.0, 4471.5, data["aeff"]), 1e-26)


def test_he_i_ppb91_reader(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "he_ii_aeff.dat").write_text("He+ | A | 4471.5000 | 0.429 | -0.530 | 1.505 | 0.779 | 0.790 | A | 0.135\n")
    data = rc.read_he_i_aeff(root, source="PPB91")
    assert data["source"] == "PPB91"
    assert len(data["wavelength"]) == 1


def test_he_i_s96_reader(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_he_ii_S96"
    folder.mkdir(parents=True)
    row = [10000.0, 100.0] + [-25.0] * 44
    (folder / "RHei_smits1996.dat").write_text(" ".join(str(x) for x in row) + "\n")
    data = rc.read_he_i_aeff(root, source="S96")
    assert data["source"] == "S96"
    assert data["aeff"].shape[1] == 46
