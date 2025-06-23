from __future__ import annotations

import numpy as np

from chianti_tools import rc
from chianti_tools.diagnostics import hbeta_emissivity_from_sh95


def test_read_sh95_orientation_density_temperature(tmp_path):
    p = tmp_path / "h_ii_aeff_b.dat"
    # header: temp_num dens_num -> one grid row
    row = [1.0e3, 1.0e4] + [0.0] * 300
    row[2 + 295] = 1.237e-25
    p.write_text("1 1\n" + " ".join(str(x) for x in row) + "\n")
    data = rc.read_sh95_file(p)
    assert np.isclose(data["density"][0], 1.0e3)
    assert np.isclose(data["temperature"][0], 1.0e4)
    assert np.isclose(hbeta_emissivity_from_sh95(data, 10000.0, 1000.0), 1.237e-25)


def test_read_he_i_aeff_is_exported():
    assert hasattr(rc, "read_he_i_aeff")
