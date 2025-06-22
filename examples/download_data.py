#!/usr/bin/env python3
"""Download bundled CHIANTI and recombination data for chianti-tools."""

from __future__ import annotations

import chianti_tools as ct
from chianti_tools import rc


def main() -> None:
    # Downloads latest saved CHIANTI 11 release to chianti-tools/chianti.
    # Set clean=False to keep the full database tree.
    ct.download_chianti("11", clean=False)

    # Downloads AtomNeb/rc2atomneb rc_data to chianti-tools/rc_data.
    rc.download_rc()

    print("CHIANTI root:", ct.get_root())
    print("rc_data root:", rc.get_rc_root())


if __name__ == "__main__":
    main()
