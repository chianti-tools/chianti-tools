from __future__ import annotations

import numpy as np

from chianti_tools.atom import levels_to_pairs
from chianti_tools import xray


def test_levels_to_pairs():
    assert levels_to_pairs("1,2,1,3/") == [(1, 2), (1, 3)]


def test_xray_conversions():
    assert np.isclose(xray.wavelength_to_energy_keV(12.398419843320026), 1.0)
    assert np.isclose(xray.energy_keV_to_wavelength_A(1.0), 12.398419843320026)
