#!/usr/bin/env python3
"""Read O III data from a CHIANTI folder using the default root."""

from __future__ import annotations

import os
import numpy as np
import chianti_tools as ct


def main() -> None:
    # ct.set_root(os.environ.get("CHIANTI_ROOT", "../chianti"))  # Optional: uncomment to override saved datapath.
    pass  # use saved datapath; uncomment the line above to override for this run

    elj = ct.read_elj("o_iii", level_num=6)
    print("J values:", elj["j_v"])
    print("Energies [cm^-1]:", elj["ej"])

    aij = ct.read_aij("o_iii", level_num=6)
    print("First Aij row:", aij["aij"][0])

    T = np.array([100.0, 158.5, 251.2, 398.1, 631.0])
    omij = ct.read_omij("o_iii", temperature=T)
    print("First transitions:", list(zip(omij["level1"][:5], omij["level2"][:5])))
    print("First strength row:", omij["strength"][0])


if __name__ == "__main__":
    main()
