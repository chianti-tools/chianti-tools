from __future__ import annotations

import numpy as np
from pathlib import Path

from chianti_tools import rc


def test_ppb91_he_i_uses_final_numeric_br_column(tmp_path: Path):
    root = tmp_path / "rc_data"
    folder = root / "rc_PPB91"
    folder.mkdir(parents=True)
    (folder / "he_ii_aeff.dat").write_text(
        "He+ | A | 4471.5000 | 0.429 | -0.530 | 1.505 | 0.779 | 0.790 | A | 0.135\n"
    )
    data = rc.read_he_i_aeff(root, source="PPB91")
    assert np.isclose(data["br"][0], 0.135)
    # With br=0.135 the 4471 emissivity is ~7.1e-26, not the old ~4.15e-25.
    # Use explicit data so the test does not depend on bundled rc_data.
    emiss = rc.calc_emiss_he_i_rl(10000.0, 5000.0, 4471.50, data, he_i_source="PPB91")
    assert emiss < 1.0e-25
    assert np.isclose(emiss, 7.098980798e-26, rtol=1e-6)
