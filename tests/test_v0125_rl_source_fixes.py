from __future__ import annotations

import numpy as np
from pathlib import Path
from chianti_tools import rc


def test_ppb91_branch_column_by_ion(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "c_iv_aeff.dat").write_text("C3+ | A | 4647.4200 | 0.429 | -0.501 | 0.624 | 0.681 | 0.522 | C | 1.772\n")
    data = rc.read_c_iii_rc_data(root)
    assert np.isclose(data["br"][0], 0.522)
    assert np.isclose(data["br_final"][0], 1.772)

    (folder / "he_ii_aeff.dat").write_text("He+ | A | 4471.5000 | 0.429 | -0.530 | 1.505 | 0.779 | 0.790 | A | 0.135\n")
    he = rc.read_he_i_aeff(root, source="PPB91")
    assert np.isclose(he["br"][0], 0.135)


def test_ciii_ppb91_benchmark_file(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "c_iv_aeff.dat").write_text("C3+ | A | 4647.4200 | 0.429 | -0.501 | 0.624 | 0.681 | 0.522 | C | 1.772\n")
    old = rc.get_rc_root()
    rc.set_rc_root(root)
    try:
        val = rc.calc_emiss_rl("c_iii", 10000.0, 5000.0, 4647.42)
    finally:
        if old is not None:
            rc.set_rc_root(old)
    assert np.isclose(val, 7.5749632e-25, rtol=2e-6)


def test_niii_ppb91_benchmark_file(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "n_iv_aeff.dat").write_text(
        "N3+ | A | 4640.6400 | 1.434 | -0.707 | 1.683 | 0.667 | 0.005 | B | 0.073\n"
        "N3+ | B | 4640.6400 | 1.449 | -0.700 | 1.683 | 0.667 | 0.768 | B | 11.192\n"
    )
    old = rc.get_rc_root()
    rc.set_rc_root(root)
    try:
        val = rc.calc_emiss_rl("n_iii", 10000.0, 5000.0, 4640.64)
    finally:
        if old is not None:
            rc.set_rc_root(old)
    assert np.isclose(val, 4.7908644e-24, rtol=2e-6)


def test_oii_generic_default_matches_pyequib_benchmark():
    val = rc.calc_emiss_rl("o_ii", 10000.0, 5000.0, 4613.68)
    assert np.isclose(val, 5.9047319e-27, rtol=1e-8)


def test_source_keyword_supported_for_generic_dispatch(monkeypatch):
    monkeypatch.setattr(rc, "calc_emiss_c_iii_rl", lambda *args, **kwargs: kwargs.get("source"))
    assert rc.calc_emiss_rl("c_iii", 1.0, 1.0, 4647.42, source="PPB91") == "PPB91"
