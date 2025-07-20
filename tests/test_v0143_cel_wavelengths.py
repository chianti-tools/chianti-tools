from __future__ import annotations

import numpy as np

import chianti_tools as ct
from test_readers import make_scups_tree


def test_get_wavelengths_and_energies_for_cel(tmp_path):
    root = make_scups_tree(tmp_path)

    waves = ct.get_wavelengths("o_iii", level_num=3, root=root)
    assert np.allclose(waves, [883563.94, 326000.00])

    info = ct.get_wavelengths("o_iii", level_num=2, root=root, return_info=True)
    assert np.allclose(info["wavelength"], [883563.94])
    assert info["unit"] == "A"
    assert info["level1"][0] == 1
    assert info["level2"][0] == 2

    assert np.allclose(ct.get_wavelengths("o_iii", level_num=2, root=root, unit="um"), [88.356394])
    assert np.allclose(ct.get_wavelengths("o_iii", level_num=2, root=root, unit="cm"), [883563.94e-8])

    e_ev = ct.get_energies("o_iii", level_num=2, root=root)
    assert np.allclose(e_ev, 12398.419843320026 / np.array([883563.94]))
    assert np.allclose(ct.get_wavelengths("o_iii", level_num=2, root=root, unit="keV"), e_ev / 1000.0)


def test_available_aliases_for_cel(tmp_path):
    root = make_scups_tree(tmp_path)
    assert np.allclose(ct.available_wavelengths("o_iii", level_num=2, root=root), ct.get_wavelengths("o_iii", level_num=2, root=root))
    assert np.allclose(ct.available_energies("o_iii", level_num=2, root=root), ct.get_energies("o_iii", level_num=2, root=root))
