#!/usr/bin/env python3
"""Read O III data from a CHIANTI folder."""

from __future__ import annotations

import os
import numpy as np
import chianti_tools as cr


def main() -> None:
    root = os.environ.get("CHIANTI_ROOT", "../chianti11")

    elj = cr.read_elj(root, "o", "iii", level_num=6)
    print("J values:", elj["j_v"])
    print("Energies [cm^-1]:", elj["ej"])

    aij = cr.read_aij(root, "o", "iii", level_num=6)
    print("First Aij row:", aij["aij"][0])

    T = np.array([100.0, 158.5, 251.2, 398.1, 631.0])
    omij = cr.read_omij(root, "o", "iii", temperature=T)
    print("First transitions:", list(zip(omij["level1"][:5], omij["level2"][:5])))
    print("First strength row:", omij["strength"][0])


if __name__ == "__main__":
    main()
