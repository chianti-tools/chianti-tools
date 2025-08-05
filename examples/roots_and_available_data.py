#!/usr/bin/env python3
"""Root configuration and available-ion discovery."""

from __future__ import annotations

import os
import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    chianti_root = os.environ.get("CHIANTI_ROOT")
    rc_root = os.environ.get("RC_ROOT")

    if chianti_root:
        # ct.set_root(chianti_root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run
    if rc_root:
        # rc.set_rc_root(rc_root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run

    print("CHIANTI root:", ct.get_root())
    print("rc_data root:", rc.get_rc_root())

    try:
        ions = ct.available_ions()
        print("Number of CHIANTI ions:", len(ions))
        print("First 20 ions:", ions[:20])
    except Exception as exc:
        print("Could not list CHIANTI ions:", exc)

    try:
        print("He I PFSD13 wavelengths:", rc.get_he_i_wavelengths("PFSD13")[:5])
        print("He II SH95 wavelengths:", rc.get_he_ii_wavelengths("SH95")[:5])
    except Exception as exc:
        print("Could not list recombination wavelengths:", exc)


if __name__ == "__main__":
    main()
