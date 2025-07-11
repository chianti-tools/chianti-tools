#!/usr/bin/env python3
"""Optional CIE X-ray benchmark against AtomDB/APEC via PyAtomDB.

This example keeps AtomDB out of :mod:`chianti_tools` itself.  PyAtomDB is used
only here as an optional external validation/comparison package.

The calculation mirrors the X-ray bookkeeping used in
``atomneb_athena_line_emissivity.py``:

* CHIANTI line coefficient from ``ct.calc_emissivity``:

      eps_line = ne * nH * abundance * ion_fraction * j_line(T, ne)

  where ``j_line`` is in erg cm^3 s^-1 per electron per ion.

* AtomDB/APEC raw spectrum from PyAtomDB:

      coeff_bin = photon_bin * E_keV * keV_to_erg
      eps_band  = ne * nH * sum(coeff_bin)

  where the raw PyAtomDB spectrum is in photon cm^3 s^-1 bin^-1.

Because CHIANTI and AtomDB/APEC are independent atomic databases, broad AtomDB
bands include lines + continuum and should not be expected to equal CHIANTI
line-only band sums exactly.  This script is mainly a CIE units, windowing, and
normalization check.  The AtomDB side intentionally uses ``CIESession`` and
``return_ionbal``; NEI spectra are not used here because this example is meant
to compare against CHIANTI equilibrium line bookkeeping.
"""

from __future__ import annotations

import os
import sys
from dataclasses import dataclass

import numpy as np

import chianti_tools as ct
from chianti_tools import xray


@dataclass(frozen=True)
class BenchmarkLine:
    name: str
    ion: str
    element_Z: int
    charge: int
    wavelength_A: float
    level_num: int = 80
    window_A: float = 0.03


LINES = [
    # One benchmark window for the full O VIII Ly-alpha fine-structure complex.
    # The center is between Ly-alpha1 and Ly-alpha2; the 0.03 A half-width is
    # deliberately broad enough to include the CHIANTI components near
    # 18.967--18.973 A and the corresponding AtomDB/APEC photons.
    BenchmarkLine("OVIII_Lya_complex", "o_viii", 8, 7, 18.9698, 80, 0.03),
]
BANDS = ["XRAY_0p5_2p0", "XRAY_0p6_1p0"]


def require_optional_inputs():
    root = os.environ.get("XUVTOP") or os.environ.get("CHIANTI_ROOT")
    if not root:
        raise RuntimeError("Set XUVTOP or CHIANTI_ROOT to a CHIANTI database before running this example.")
    try:
        import pyatomdb  # type: ignore
    except Exception as exc:  # pragma: no cover - optional dependency example
        raise RuntimeError("Install PyAtomDB and configure $ATOMDB before running this example.") from exc
    return root, pyatomdb


def atomdb_cie_spectrum(pyatomdb, temperature, bands, lines, nbins=2400, elements=(8,)):
    energy_ranges = [xray.parse_band(b) for b in bands]
    energy_ranges += [xray.wavelength_window_to_energy_range(l.wavelength_A, l.window_A) for l in lines]
    emin = 0.98 * min(a for a, _ in energy_ranges)
    emax = 1.02 * max(b for _, b in energy_ranges)
    ebins = np.linspace(emin, emax, int(nbins) + 1)
    emids = 0.5 * (ebins[:-1] + ebins[1:])

    try:
        session = pyatomdb.spectrum.CIESession(elements=list(elements))
    except TypeError:  # older PyAtomDB fallback
        session = pyatomdb.spectrum.CIESession()
    session.set_response(ebins, raw=True)
    try:
        spec_ph = np.asarray(session.return_spectrum(temperature, teunit="K", log_interp=True), dtype=float)
    except TypeError:
        spec_ph = np.asarray(session.return_spectrum(temperature, teunit="K"), dtype=float)
    spec_erg = xray.photon_spectrum_to_energy_spectrum(spec_ph, emids)
    return emids, spec_erg


def atomdb_cie_ion_fraction(pyatomdb, Z, charge, temperature):
    try:
        vals = np.asarray(pyatomdb.apec.return_ionbal(Z, temperature, teunit="K"), dtype=float)
        return float(vals[int(charge)])
    except Exception:
        return np.nan


def chianti_line_coeff(line: BenchmarkLine, temperature, density):
    coeff, pairs, pop_coeff, direct_coeff = xray.chianti_line_coeff_with_coronal_fallback(
        line.ion,
        temperature,
        density,
        line.wavelength_A,
        tolerance_A=line.window_A,
        level_num=line.level_num,
    )
    if not pairs:
        raise RuntimeError(f"No CHIANTI transition found for {line.name} near {line.wavelength_A} A")
    return coeff, pairs, pop_coeff, direct_coeff


def main() -> int:
    root, pyatomdb = require_optional_inputs()
    ct.set_root(root)

    temperature = float(os.environ.get("XRAY_BENCH_T", "3000000.0"))
    ne = float(os.environ.get("XRAY_BENCH_NE", "1.0"))
    nH = float(os.environ.get("XRAY_BENCH_NH", "1.0"))
    # Number abundance relative to H used on the CHIANTI side.  AtomDB uses its
    # own abundance table unless the PyAtomDB session is explicitly rescaled.
    oxygen_abundance = float(os.environ.get("XRAY_BENCH_O_ABUND", "4.9e-4"))

    print("--- AtomDB/APEC benchmark setup ---")
    print(f"CHIANTI root : {root}")
    print(f"T            : {temperature:.6e} K")
    print(f"ne, nH       : {ne:.6e}, {nH:.6e} cm^-3")
    print(f"O/H for CHIANTI volume scaling: {oxygen_abundance:.6e}")
    print("AtomDB mode  : CIE/APEC equilibrium spectrum via PyAtomDB CIESession")
    print("Ion fractions: AtomDB CIE ion balance via pyatomdb.apec.return_ionbal")
    print("NEI note     : NEI/APEC is intentionally not used in this benchmark.")
    print()

    emids, atomdb_spec_erg = atomdb_cie_spectrum(pyatomdb, temperature, BANDS, LINES, elements=(8,))

    print("--- AtomDB/APEC CIE broad-band coefficients ---")
    atomdb_bands = {}
    for band in BANDS:
        coeff = xray.integrate_energy_spectrum(emids, atomdb_spec_erg, band)
        atomdb_bands[band] = coeff
        eps = xray.atomdb_volume_emissivity(coeff, ne, nH)
        lo, hi = xray.parse_band(band)
        print(f"{band:14s} ({lo:g}-{hi:g} keV): coeff={coeff:.6e} erg cm^3 s^-1, eps={eps:.6e} erg cm^-3 s^-1")
    print()

    print("--- O VIII Ly-alpha complex line-window comparison ---")
    print("AtomDB window values include all APEC photons in the wavelength window.")
    print("CHIANTI values are line-only and use AtomDB CIE ion fraction only for volume scaling.")
    print("For high-A H-like resonance lines, the CHIANTI coefficient uses a coronal-limit")
    print("direct-excitation fallback if the n-level population solve returns a smaller value.")
    chianti_line_eps = {}
    line_waves = {}
    for line in LINES:
        coeff_ch, pairs, coeff_pop, coeff_direct = chianti_line_coeff(line, temperature, ne)
        fion = atomdb_cie_ion_fraction(pyatomdb, line.element_Z, line.charge, temperature)
        eps_ch = xray.line_volume_emissivity(coeff_ch, ne, nH, oxygen_abundance, fion)
        m = xray.line_window_mask(emids, line.wavelength_A, line.window_A)
        coeff_adb = xray.integrate_energy_spectrum(emids, atomdb_spec_erg, mask=m)
        eps_adb = xray.atomdb_volume_emissivity(coeff_adb, ne, nH)
        ratio = eps_ch / eps_adb if eps_adb > 0 else np.nan
        chianti_line_eps[line.name] = float(eps_ch)
        line_waves[line.name] = line.wavelength_A
        pair_text = ", ".join([f"{lo}->{up}@{w:.4f}A" for lo, up, w in pairs])
        if line.name == "OVIII_Lya_complex":
            print(f"{line.name:18s} 18.967-18.973 A")
        else:
            print(f"{line.name:18s} {line.wavelength_A:8.4f} A")
        print(f"  CHIANTI pairs: {pair_text}")
        print(f"  AtomDB window coeff : {coeff_adb:.6e} erg cm^3 s^-1")
        print(f"  CHIANTI line coeff  : {coeff_ch:.6e} erg cm^3 s^-1 per ion per electron")
        print(f"    population solver : {coeff_pop:.6e}")
        print(f"    direct fallback   : {coeff_direct:.6e}")
        print(f"  AtomDB CIE f_ion    : {fion:.6e}")
        print(f"  eps_CHIANTI / eps_AtomDB_window = {ratio:.6e}")
    print()

    print("--- CHIANTI line-only band sums ---")
    chianti_band_sums = xray.sum_lines_by_band(chianti_line_eps, line_waves, BANDS)
    for band in BANDS:
        ch = chianti_band_sums[band]
        adb = xray.atomdb_volume_emissivity(atomdb_bands[band], ne, nH)
        ratio = ch / adb if adb > 0 else np.nan
        print(f"{band:14s}: CHIANTI selected-line eps={ch:.6e}; AtomDB total-band eps={adb:.6e}; ratio={ratio:.6e}")

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"benchmark_atomdb.py: {exc}", file=sys.stderr)
        raise SystemExit(1)
