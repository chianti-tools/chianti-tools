#!/usr/bin/env python3
"""Optional CIE X-ray line and band benchmark against AtomDB/APEC via PyAtomDB.

This example keeps AtomDB out of :mod:`chianti_tools` itself.  PyAtomDB is used
only here as an optional external validation/comparison package.

The calculation mirrors the X-ray bookkeeping used in the superwind
post-processing workflow:

* CHIANTI line coefficient from ``ct.calc_emissivity`` or the coronal-limit
  direct-excitation fallback:

      eps_line = ne * nH * abundance * ion_fraction * j_line(T, ne)

  where ``j_line`` is in erg cm^3 s^-1 per electron per ion.

* AtomDB/APEC line list from PyAtomDB:

      coeff_line = sum(Epsilon * E_keV * keV_to_erg)
      eps_line = ne * nH * coeff_line

  where ``Epsilon`` from ``CIESession.return_linelist`` is in
  photon cm^3 s^-1 for each AtomDB line.

The primary comparison uses CIE line-list complexes, not spectrum-window
integrals.  A broad-band CIE/APEC check is printed afterward to show how the
selected CHIANTI line-only emissivities compare with full AtomDB/APEC
line+continuum band emissivities.  The AtomDB side uses ``CIESession`` line
lists, raw CIE spectra, and ``return_ionbal``; NEI spectra are not used because
this example is meant to compare against CHIANTI equilibrium line bookkeeping.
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
    charge_index: int
    atomdb_ion: int
    abundance_env: str
    abundance_default: float
    wavelength_A: float
    level_num: int = 80
    window_A: float = 0.03
    atomdb_lower_level: int = 1
    display_range: str | None = None


LINES = [
    # O VIII Ly-alpha fine-structure complex.  AtomDB/APEC selects two
    # H-like oxygen components in this interval, while CHIANTI finds three
    # wavelength-matched radiative components.
    BenchmarkLine(
        "OVIII_Lya_complex",
        "o_viii",
        element_Z=8,
        charge_index=7,
        atomdb_ion=8,
        abundance_env="XRAY_BENCH_O_ABUND",
        abundance_default=4.9e-4,
        wavelength_A=18.9698,
        level_num=80,
        window_A=0.03,
        atomdb_lower_level=1,
        display_range="18.967-18.973 A",
    ),
    # Ne X Ly-alpha is a second H-like resonance-line check using the same
    # coronal direct-excitation logic but a different element/ion.
    BenchmarkLine(
        "NeX_Lya_complex",
        "ne_x",
        element_Z=10,
        charge_index=9,
        atomdb_ion=10,
        abundance_env="XRAY_BENCH_NE_ABUND",
        abundance_default=8.51e-5,
        wavelength_A=12.1340,
        level_num=80,
        window_A=0.03,
        atomdb_lower_level=1,
        display_range="12.13-12.14 A",
    ),
]

BANDS = ["XRAY_0p5_2p0", "XRAY_0p6_1p0"]


def require_optional_inputs():
    root = os.environ.get("CHIANTI_ROOT")
    if root:
        # ct.set_root(root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run
    else:
        found = ct.get_root()
        root = str(found) if found is not None else None
    if not root:
        raise RuntimeError(
            "CHIANTI data are not available. Run ct.download_chianti('latest') "
            "or set CHIANTI_ROOT before running this example."
        )
    try:
        import pyatomdb  # type: ignore
    except Exception as exc:  # pragma: no cover - optional dependency example
        raise RuntimeError("Install PyAtomDB and configure $ATOMDB before running this example.") from exc
    return root, pyatomdb


def line_abundance(line: BenchmarkLine) -> float:
    return float(os.environ.get(line.abundance_env, str(line.abundance_default)))


def atomdb_cie_spectrum(pyatomdb, temperature, bands, lines, nbins=2400, elements=None):
    """Return AtomDB/APEC CIE energy-bin centers and energy spectrum bins."""

    energy_ranges = [xray.parse_band(b) for b in bands]
    energy_ranges += [xray.wavelength_window_to_energy_range(l.wavelength_A, l.window_A) for l in lines]
    emin = 0.98 * min(a for a, _ in energy_ranges)
    emax = 1.02 * max(b for _, b in energy_ranges)
    ebins = np.linspace(emin, emax, int(nbins) + 1)
    emids = 0.5 * (ebins[:-1] + ebins[1:])

    if elements is None:
        elements = sorted({int(l.element_Z) for l in lines})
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


def atomdb_cie_linelist_for_line(pyatomdb, temperature, line: BenchmarkLine):
    """Return the PyAtomDB CIE line list around the benchmark wavelength."""

    session = pyatomdb.spectrum.CIESession()
    lam_min = line.wavelength_A - line.window_A
    lam_max = line.wavelength_A + line.window_A
    try:
        return session.return_linelist(temperature, [lam_min, lam_max], teunit="K")
    except TypeError:
        return session.return_linelist(temperature, [lam_min, lam_max])


def atomdb_cie_ion_fraction(pyatomdb, Z, charge_index, temperature):
    try:
        vals = np.asarray(pyatomdb.apec.return_ionbal(Z, temperature, teunit="K"), dtype=float)
        return float(vals[int(charge_index)])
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


def atomdb_matched_chianti_pairs(pairs, atomdb_rows):
    """Keep CHIANTI transitions whose upper levels are selected by AtomDB.

    This works for the H-like Ly-alpha examples where the CHIANTI and AtomDB
    upper-level numbers can be compared directly for the selected components.
    """

    atomdb_uppers = {int(row[4]) for row in atomdb_rows}
    return [pair for pair in pairs if int(pair[1]) in atomdb_uppers]


def print_coeff_block(label, coeff, pop_coeff, direct_coeff, eps, ratio_label, ratio):
    print(f"  {label}:")
    print(f"    n-level population-solver coeff : {pop_coeff:.6e}")
    print(f"    coronal direct-excitation coeff : {direct_coeff:.6e}")
    print(f"    selected CHIANTI coeff          : {coeff:.6e} erg cm^3 s^-1 per ion per electron")
    print(f"    CHIANTI line eps                : {eps:.6e} erg cm^-3 s^-1")
    print(f"    {ratio_label} = {ratio:.6e}")


def main() -> int:
    root, pyatomdb = require_optional_inputs()
    # ct.set_root(root)  # Optional: uncomment to override saved datapath.

    temperature = float(os.environ.get("XRAY_BENCH_T", "3000000.0"))
    ne = float(os.environ.get("XRAY_BENCH_NE", "1.0"))
    nH = float(os.environ.get("XRAY_BENCH_NH", "1.0"))

    print("--- AtomDB/APEC benchmark setup ---")
    print(f"CHIANTI root : {root}")
    print(f"T            : {temperature:.6e} K")
    print(f"ne, nH       : {ne:.6e}, {nH:.6e} cm^-3")
    for line in LINES:
        print(f"{line.ion} abundance for CHIANTI scaling: {line_abundance(line):.6e} ({line.abundance_env})")
    print("AtomDB mode  : CIE/APEC equilibrium line list via PyAtomDB CIESession")
    print("Ion fractions: AtomDB CIE ion balance via pyatomdb.apec.return_ionbal")
    print("NEI note     : NEI/APEC is intentionally not used in this benchmark.")
    print("Scope        : H-like Ly-alpha line-list complexes plus a broad-band CIE/APEC check.")
    print()

    emids, atomdb_spec_erg = atomdb_cie_spectrum(pyatomdb, temperature, BANDS, LINES)

    print("--- AtomDB/APEC CIE broad-band coefficients ---")
    atomdb_bands = {}
    for band in BANDS:
        coeff = xray.integrate_energy_spectrum(emids, atomdb_spec_erg, band)
        atomdb_bands[band] = coeff
        eps = xray.atomdb_volume_emissivity(coeff, ne, nH)
        lo, hi = xray.parse_band(band)
        print(f"{band:14s} ({lo:g}-{hi:g} keV): coeff={coeff:.6e} erg cm^3 s^-1, eps={eps:.6e} erg cm^-3 s^-1")
    print()

    print("--- H-like Ly-alpha complex line-list comparisons ---")
    print("AtomDB values are summed from CIE/APEC return_linelist rows for the selected ion/levels.")
    print("CHIANTI values are line-only and use AtomDB CIE ion fractions only for volume scaling.")
    print("For O VIII Ly-alpha, AtomDB has two selected line-list components in this interval.")
    print("CHIANTI finds three wavelength-matched components; the benchmark reports both")
    print("the full CHIANTI complex and the subset matching the AtomDB upper levels.")
    print("For high-A H-like resonance lines, the CHIANTI coefficient uses a coronal-limit")
    print("direct-excitation fallback if the n-level population solve returns a smaller value.")

    chianti_line_eps_full = {}
    chianti_line_eps_atomdb_matched = {}
    line_waves = {}

    for line in LINES:
        coeff_ch, pairs, coeff_pop, coeff_direct = chianti_line_coeff(line, temperature, ne)
        fion = atomdb_cie_ion_fraction(pyatomdb, line.element_Z, line.charge_index, temperature)
        abundance = line_abundance(line)
        eps_ch = xray.line_volume_emissivity(coeff_ch, ne, nH, abundance, fion)

        linelist = atomdb_cie_linelist_for_line(pyatomdb, temperature, line)
        lam_min = line.wavelength_A - line.window_A
        lam_max = line.wavelength_A + line.window_A
        atomdb_mask = xray.atomdb_linelist_mask(
            linelist,
            element=line.element_Z,
            ion=line.atomdb_ion,
            lower_level=line.atomdb_lower_level,
            wavelength_min_A=lam_min,
            wavelength_max_A=lam_max,
        )
        coeff_adb = xray.atomdb_linelist_energy_coeff(linelist, mask=atomdb_mask)
        eps_adb = xray.atomdb_volume_emissivity(coeff_adb, ne, nH)
        adb_rows = xray.summarize_atomdb_linelist(linelist, mask=atomdb_mask)

        matched_pairs = atomdb_matched_chianti_pairs(pairs, adb_rows)
        coeff_match, pop_match, direct_match = xray.chianti_coeff_for_pairs_with_coronal_fallback(
            line.ion,
            temperature,
            ne,
            matched_pairs,
            level_num=line.level_num,
        )
        eps_match = xray.line_volume_emissivity(coeff_match, ne, nH, abundance, fion)
        ratio_full = eps_ch / eps_adb if eps_adb > 0 else np.nan
        ratio_match = eps_match / eps_adb if eps_adb > 0 else np.nan

        chianti_line_eps_full[line.name] = float(eps_ch)
        chianti_line_eps_atomdb_matched[line.name] = float(eps_match)
        line_waves[line.name] = line.wavelength_A

        pair_text = ", ".join([f"{lo}->{up}@{w:.4f}A" for lo, up, w in pairs])
        matched_pair_text = ", ".join([f"{lo}->{up}@{w:.4f}A" for lo, up, w in matched_pairs]) or "none"
        adb_text = ", ".join([f"{up}->{lo}@{lam:.4f}A" for lam, _eps, _Z, _ion, up, lo in adb_rows]) or "none"
        label = line.display_range if line.display_range else f"{line.wavelength_A:.4f} A"

        print(f"{line.name:18s} {label}")
        print(f"  CHIANTI full pairs        : {pair_text}")
        print(f"  AtomDB lines              : {adb_text}")
        print(f"  CHIANTI AtomDB-matched pairs: {matched_pair_text}")
        print(f"  AtomDB line-list coeff    : {coeff_adb:.6e} erg cm^3 s^-1")
        print(f"  AtomDB line-list eps      : {eps_adb:.6e} erg cm^-3 s^-1")
        print_coeff_block(
            "Full CHIANTI complex",
            coeff_ch,
            coeff_pop,
            coeff_direct,
            eps_ch,
            "eps_CHIANTI / eps_AtomDB_line_list",
            ratio_full,
        )
        print_coeff_block(
            "AtomDB-matched CHIANTI subset",
            coeff_match,
            pop_match,
            direct_match,
            eps_match,
            "eps_CHIANTI_matched / eps_AtomDB_line_list",
            ratio_match,
        )
        print(f"  AtomDB CIE f_ion          : {fion:.6e}")
        print(f"  CHIANTI abundance scaling : {abundance:.6e}")
        print()

    print("--- CHIANTI selected-line band sums versus AtomDB/APEC CIE bands ---")
    print("AtomDB bands are full CIE/APEC line+continuum bands; CHIANTI sums include only")
    print("the selected H-like Ly-alpha line complexes used above.")
    sums_full = xray.sum_lines_by_band(chianti_line_eps_full, line_waves, BANDS)
    sums_match = xray.sum_lines_by_band(chianti_line_eps_atomdb_matched, line_waves, BANDS)
    for band in BANDS:
        adb = xray.atomdb_volume_emissivity(atomdb_bands[band], ne, nH)
        full = sums_full[band]
        matched = sums_match[band]
        ratio_full = full / adb if adb > 0 else np.nan
        ratio_match = matched / adb if adb > 0 else np.nan
        print(f"{band:14s}: AtomDB total-band eps={adb:.6e}; ")
        print(f"{'':14s}  CHIANTI full-complex eps={full:.6e}; ratio={ratio_full:.6e}")
        print(f"{'':14s}  CHIANTI AtomDB-matched eps={matched:.6e}; ratio={ratio_match:.6e}")

    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"benchmark_atomdb.py: {exc}", file=sys.stderr)
        raise SystemExit(1)
