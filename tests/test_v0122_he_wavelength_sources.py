from __future__ import annotations

import numpy as np
from pathlib import Path

from chianti_tools import rc


def test_get_he_i_wavelengths_pfsd_returns_array():
    waves = rc.get_he_i_wavelengths("PFSD13")
    assert isinstance(waves, np.ndarray)
    assert np.any(np.isclose(waves, 4471.0, atol=2.0))


def test_get_he_ii_wavelengths_sh95_has_300_transitions():
    info = rc.get_he_ii_wavelengths("SH95", return_info=True)
    assert len(info["wavelength"]) == 300
    assert len(info["upper"]) == 300
    assert len(info["lower"]) == 300
    u, l = rc.he_ii_wavelength_to_transition(4686.0, source="SH95")
    assert (u, l) == (4, 3)


def test_get_he_ii_wavelengths_ppb91(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "he_iii_aeff.dat").write_text(
        "He2+ | B | 4685.6800 | 1.549 | -0.693 | 2.883 | 0.609 | 1.000 | A | 3.615\n"
        "He2+ | B | 3203.1700 | 0.479 | -0.524 | 2.688 | 0.711 | 1.000 | A | 0.989\n"
    )
    waves = rc.get_he_ii_wavelengths("PPB91", rc_root=root)
    assert np.allclose(waves, [4685.68, 3203.17])


def test_he_ii_source_ppb91_uses_line_data():
    data = {
        "wavelength": np.array([3203.17]),
        "Wavelength": np.array([3203.17]),
        "a": np.array([0.479]),
        "b": np.array([-0.524]),
        "c": np.array([2.688]),
        "d": np.array([0.711]),
        "br": np.array([0.989]),
        "case1": np.array(["B"], dtype=object),
    }
    val = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=3203.17, he_ii_source="PPB91", he_ii_line_data=data)
    assert np.isfinite(val)
    assert val > 0


def test_he_ii_source_sh95_uses_transition_mapping(monkeypatch):
    monkeypatch.setattr(rc, "_calc_emiss_he_ii_sh95", lambda *args, **kwargs: 123.0)
    val = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=3203.17, he_ii_source="SH95")
    assert val == 123.0
