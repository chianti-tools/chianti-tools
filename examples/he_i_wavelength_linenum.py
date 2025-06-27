#!/usr/bin/env python3
"""Show He I PFSD12 wavelength to line-number mapping."""

from __future__ import annotations

from chianti_tools import rc


def main() -> None:
    data = rc.read_he_i_wavelengths()
    for linenum, wave, upper, lower in zip(
        data["linenum"], data["wavelength"], data["upper"], data["lower"]
    ):
        if 4000.0 <= wave <= 7300.0:
            print(f"{linenum:2d}  {wave:9.2f} A  {upper} -> {lower}")

    print("linenum for 4471.50:", rc.he_i_linenum_from_wavelength(4471.50))


if __name__ == "__main__":
    main()
