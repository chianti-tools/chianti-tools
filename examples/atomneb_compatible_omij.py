#!/usr/bin/env python3
"""Read collision strengths using AtomNeb-compatible row layout."""

from __future__ import annotations

import os
import chianti_tools as ct


def main() -> None:
    root = os.environ.get("CHIANTI_ROOT", "../chianti11")

    omij = ct.read_omij_atomneb(root, "o", "iii")
    print("level1[:5] =", omij["level1"][:5])
    print("level2[:5] =", omij["level2"][:5])
    print("temperature row =", omij["strength"][0])


if __name__ == "__main__":
    main()
