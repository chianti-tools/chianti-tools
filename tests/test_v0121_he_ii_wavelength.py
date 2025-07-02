from __future__ import annotations

import numpy as np
from pathlib import Path
from chianti_tools import rc


def test_read_he_ii_line_data(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "he_iii_aeff.dat").write_text(
        "He2+ | B | 4685.6800 | 1.549 | -0.693 | 2.883 | 0.609 | 1.000 | A | 3.615\n"
        "He2+ | B | 3203.1700 | 0.479 | -0.524 | 2.688 | 0.711 | 1.000 | A | 0.989\n"
    )
    data = rc.read_he_ii_line_data(root)
    assert np.allclose(data["wavelength"], [4685.68, 3203.17])


def test_he_ii_non_4686_uses_line_data():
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
    val = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=3203.17, he_ii_line_data=data)
    assert np.isfinite(val)
    assert val > 0


def test_he_ii_vectorized(monkeypatch):
    monkeypatch.setattr(rc, "_calc_emiss_he_ii_line_ppb91", lambda temperature, wavelength, he_ii_line_data=None: float(wavelength))
    out = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=[3203.17, 6560.09], he_ii_line_data={})
    assert isinstance(out, np.ndarray)
    assert np.allclose(out, [3203.17, 6560.09])


def test_he_ii_abundance_vectorized(monkeypatch):
    monkeypatch.setattr(rc, "calc_emiss_he_ii_rl", lambda *args, **kwargs: float(kwargs.get("wavelength", 4686.0)))
    monkeypatch.setattr(rc, "read_h_i_aeff", lambda *args, **kwargs: {"temperature": np.array([10000.]), "density": np.array([3.]), "aeff": np.ones((1, 300))*1e-25})
    out = rc.calc_abund_he_ii_rl(10000.0, 5000.0, line_flux=[1.0, 2.0], wavelength=[3203.17, 6560.09])
    assert isinstance(out, np.ndarray)
    assert out.shape == (2,)
