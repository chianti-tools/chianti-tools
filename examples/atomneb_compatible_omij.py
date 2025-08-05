#!/usr/bin/env python3
"""Read collision strengths using AtomNeb-compatible row layout."""

from __future__ import annotations

import os
import chianti_tools as ct


def main() -> None:
    # ct.set_root(os.environ.get("CHIANTI_ROOT", "../chianti"))  # Optional: uncomment to override saved datapath.
    pass  # use saved datapath; uncomment the line above to override for this run

    omij = ct.read_omij_atomneb("o_iii")
    print("level1[:5] =", omij["level1"][:5])
    print("level2[:5] =", omij["level2"][:5])
    print("temperature row =", omij["strength"][0])


if __name__ == "__main__":
    main()
