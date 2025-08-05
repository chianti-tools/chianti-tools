#!/usr/bin/env python3
"""Starter diagnostic example using chianti_tools."""

from __future__ import annotations

import os
import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    # ct.set_root(os.environ.get("CHIANTI_ROOT", "../chianti"))  # Optional: uncomment to override saved datapath.
    pass  # use saved datapath; uncomment the line above to override for this run
    # rc.set_rc_root(os.environ.get("RC_ROOT", "../rc_data"))  # Optional: uncomment to override saved datapath.

    # New compact call: atomic and H I recombination data are read internally.
    ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)

    # Explicit data style also remains available.
    elj = ct.read_elj("o_iii", level_num=5)
    aij = ct.read_aij("o_iii", level_num=5)
    omij = ct.read_omij("o_iii")
    hi = rc.read_h_i_aeff()  # default case B
    ct.print_ionic(10000.0, 1000.0, elj, omij, aij, h_i_aeff_data=hi)


if __name__ == "__main__":
    main()
