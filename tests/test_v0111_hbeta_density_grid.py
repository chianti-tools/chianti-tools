from __future__ import annotations

import numpy as np

from chianti_tools.diagnostics import hbeta_emissivity_from_sh95


def test_hbeta_density_grid_uses_log_density_coordinate():
    temps = np.array([10000.0, 10000.0, 10000.0])
    dens = np.array([2.0, 3.0, 4.0])  # log10(ne)
    aeff = np.zeros((3, 300))
    aeff[:, 293] = [1.0e-25, 1.2e-25, 1.4e-25]
    data = {"temperature": temps, "density": dens, "aeff": aeff}
    val = hbeta_emissivity_from_sh95(data, 10000.0, 5000.0)
    assert np.isclose(val, 1.4e-25)
