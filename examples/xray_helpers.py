#!/usr/bin/env python3
"""Small examples for :mod:`chianti_tools.xray` helper functions.

This example is intentionally lightweight.  It shows how to use the CHIANTI
X-ray line helpers, how to convert a CHIANTI coefficient into a volume
emissivity, how to convert AtomDB/PyAtomDB line-list rows into an energy
coefficient without importing PyAtomDB inside ``chianti_tools``, and how to
integrate raw photon spectrum bins into X-ray band coefficients.

Set ``XUVTOP`` or ``CHIANTI_ROOT`` to a CHIANTI database before running the
CHIANTI part of the example.
"""

from __future__ import annotations

import os

import numpy as np

import chianti_tools as ct
from chianti_tools import xray


T = 3.0e6
ne = 1.0
nH = 1.0
oxygen_abundance = 4.9e-4
oxygen_ion_fraction = 0.3605325


def demo_chianti_line_helpers():
    root = os.environ.get("XUVTOP") or os.environ.get("CHIANTI_ROOT")
    if root:
        # ct.set_root(root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run

    # O VIII Ly-alpha components using CHIANTI 1-based lower/upper level pairs.
    pairs = [(1, 3, 18.9725), (1, 4, 18.9671)]
    coeff, pop_coeff, direct_coeff = xray.chianti_coeff_for_pairs_with_coronal_fallback(
        "o_viii",
        T,
        ne,
        pairs,
        level_num=80,
    )
    eps = xray.line_volume_emissivity(
        coeff,
        electron_density=ne,
        hydrogen_density=nH,
        abundance=oxygen_abundance,
        ion_fraction=oxygen_ion_fraction,
    )

    print("--- CHIANTI O VIII Ly-alpha subset ---")
    print(f"n-level population-solver coeff : {pop_coeff:.6e} erg cm^3 s^-1")
    print(f"coronal direct-excitation coeff : {direct_coeff:.6e} erg cm^3 s^-1")
    print(f"selected CHIANTI coeff          : {coeff:.6e} erg cm^3 s^-1")
    print(f"volume emissivity               : {eps:.6e} erg cm^-3 s^-1")
    print()


def demo_atomdb_linelist_helper():
    # Minimal structured array with the common fields returned by
    # PyAtomDB CIESession.return_linelist().  In a real benchmark, pass the
    # actual PyAtomDB line-list array to atomdb_linelist_energy_coeff().
    rows = np.array(
        [
            (18.967110, 2.0e-15, 8, 8, 4, 1),
            (18.972517, 1.5e-15, 8, 8, 3, 1),
            (18.970000, 5.0e-14, 8, 7, 10088, 16),  # lower-ion blend; excluded
        ],
        dtype=[
            ("Lambda", "f8"),
            ("Epsilon", "f8"),
            ("Element", "i4"),
            ("Ion", "i4"),
            ("UpperLev", "i4"),
            ("LowerLev", "i4"),
        ],
    )
    mask = xray.atomdb_linelist_mask(rows, element=8, ion=8, lower_level=1)
    coeff = xray.atomdb_linelist_energy_coeff(rows, mask=mask)
    eps = xray.atomdb_volume_emissivity(coeff, ne, nH)

    print("--- AtomDB/PyAtomDB line-list conversion ---")
    print(f"selected rows       : {xray.summarize_atomdb_linelist(rows, mask=mask)}")
    print(f"energy coefficient  : {coeff:.6e} erg cm^3 s^-1")
    print(f"volume emissivity   : {eps:.6e} erg cm^-3 s^-1")
    print()


def demo_spectrum_band_coefficients():
    energy_keV = np.array([0.45, 0.55, 0.75, 1.50, 2.20])
    photon_bins = np.array([1.0e-6, 2.0e-6, 4.0e-6, 3.0e-6, 1.0e-6])
    bands = ["XRAY_0p5_2p0", "0.6-1.0"]
    coeffs = xray.spectrum_band_coefficients(energy_keV, photon_bins, bands)

    print("--- Raw photon spectrum to X-ray band coefficients ---")
    for band, coeff in coeffs.items():
        print(f"{band:14s}: {coeff:.6e} erg cm^3 s^-1")


def main():
    try:
        demo_chianti_line_helpers()
    except Exception as exc:
        print(f"CHIANTI line-helper demo skipped: {exc}")
        print()
    demo_atomdb_linelist_helper()
    demo_spectrum_band_coefficients()


if __name__ == "__main__":
    main()
