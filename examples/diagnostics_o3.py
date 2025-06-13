#!/usr/bin/env python3
"""Starter diagnostic example using chianti_tools."""

from __future__ import annotations

import os
import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    root = os.environ.get("CHIANTI_ROOT", "../chianti11")
    rc_root = os.environ.get("RC_ROOT", "../rc_data")

    elj = ct.read_elj(root, "o", "iii", level_num=5)
    aij = ct.read_aij(root, "o", "iii", level_num=5)
    omij = ct.read_omij(root, "o", "iii")

    try:
        hi = rc.read_h_i_aeff(rc_root, case="a")
    except Exception:
        hi = None

    ct.print_ionic(10000.0, 1000.0, elj, omij, aij, h_i_aeff_data=hi)


if __name__ == "__main__":
    main()
