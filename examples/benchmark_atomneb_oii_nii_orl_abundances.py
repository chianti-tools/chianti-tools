#!/usr/bin/env python3
"""Optional AtomNeb/proEQUIB benchmark for O II and N II ORL abundances.

This example compares the SSB17 O II and FSL13 N II abundance helpers in
``chianti_tools.rc`` against a small Python translation of the corresponding
proEQUIB IDL routines (``recomb_o_ii_new`` and ``recomb_n_ii_new``).  The
reference calculation reads AtomNeb-py FITS products, while chianti-tools reads
its configured ``rc_data`` products.

AtomNeb-py is an optional external dependency and is not imported by
``chianti_tools`` itself.  Run this script with an AtomNeb-py checkout that
contains ``atomic-data-rc``.  For example::

    python examples/benchmark_atomneb_oii_nii_orl_abundances.py --base-dir /path/to/AtomNeb-py/atomneb

The ``--base-dir`` argument should normally point to the directory containing
``atomic-data-rc``.  If it points to the parent checkout directory instead, the
script will also try ``--base-dir/atomneb``.
"""

from __future__ import annotations

import argparse
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Mapping, Sequence

import numpy as np

from chianti_tools import rc



H_PLANCK = 6.62606957e-27  # erg s
C_LIGHT = 2.99792458e10    # cm s^-1


@dataclass(frozen=True)
class ORLResult:
    """Detailed output for one AtomNeb/proEQUIB-style ORL calculation."""

    abundance: float
    intensity_for_abundance_1: float
    emissivity: float
    hbeta_emissivity: float
    wavelength: float
    matched_index: int


def _available_fields(data: Any) -> list[str]:
    """Return a readable field/key list for diagnostics."""
    if isinstance(data, Mapping):
        return [str(k) for k in data.keys()]
    colnames = getattr(data, "colnames", None)
    if colnames is not None:
        return [str(k) for k in colnames]
    dtype_names = getattr(getattr(data, "dtype", None), "names", None)
    if dtype_names is not None:
        return [str(k) for k in dtype_names]
    return []


def _field(data: Any, names: Sequence[str]) -> np.ndarray:
    """Return a column/field from dict, Astropy Table, recarray, or object."""
    if isinstance(data, Mapping):
        lower = {str(k).lower(): k for k in data.keys()}
        for name in names:
            key = lower.get(name.lower())
            if key is not None:
                return np.asarray(data[key])

    dtype_names = getattr(getattr(data, "dtype", None), "names", None)
    colnames = getattr(data, "colnames", None)
    candidates: Iterable[str] = colnames if colnames is not None else (dtype_names or [])
    lower = {str(k).lower(): k for k in candidates}
    for name in names:
        key = lower.get(name.lower())
        if key is not None:
            return np.asarray(data[key])

    for name in names:
        for attr in {name, name.lower(), name.upper(), name.capitalize()}:
            if hasattr(data, attr):
                return np.asarray(getattr(data, attr))

    fields = _available_fields(data)
    raise KeyError(f"Could not find any of fields {list(names)!r} in data object. Available fields: {fields}")


def _merge_atomneb_coeff_and_wavelength(coeff_data: Any, wave_data: Any) -> dict[str, Any]:
    """Combine AtomNeb coefficient and wavelength-mode outputs.

    AtomNeb-py follows the documented pattern of reading the same FITS product
    twice: once without ``wavelength=True`` to obtain ``aeff``, and once with
    ``wavelength=True`` to obtain line metadata such as ``wavelength``.  This
    benchmark needs both arrays in one object for the embedded proEQUIB-style
    helper, so we merge the two outputs here.
    """
    out: dict[str, Any] = {}
    if isinstance(coeff_data, Mapping):
        out.update(coeff_data)
    else:
        for name in _available_fields(coeff_data):
            out[name] = np.asarray(coeff_data[name])
    if isinstance(wave_data, Mapping):
        out.update(wave_data)
    else:
        for name in _available_fields(wave_data):
            out[name] = np.asarray(wave_data[name])
    # Force the coefficient array from the non-wavelength read to survive even
    # if the wavelength read returns a reduced metadata-only mapping.
    out["aeff"] = _field(coeff_data, ["aeff", "Aeff", "emissivity", "Emissivity"])
    out["wavelength"] = _field(wave_data, ["wavelength", "Wavelength", "wave", "Wave"])
    return out


def _match_wavelength(data: Any, wavelength: float, tol: float = 0.01) -> int:
    """IDL-like wavelength match used by the proEQUIB recombination helpers."""
    waves = np.asarray(_field(data, ["wavelength", "Wavelength", "wave", "Wave"]), dtype=float)
    loc = np.where(np.abs(waves - float(wavelength)) <= tol)[0]
    if loc.size == 0:
        nearest = int(np.argmin(np.abs(waves - float(wavelength))))
        raise ValueError(
            f"No line within {tol:g} A of {wavelength:g}; nearest is "
            f"{waves[nearest]:g} A at index {nearest}"
        )
    if loc.size > 1:
        min_wave = np.min(waves[loc])
        loc = loc[waves[loc] == min_wave]
    return int(loc[0])


def _row_aeff(data: Any, idx: int) -> np.ndarray:
    """Return the Aeff/emissivity grid for one line."""
    aeff = _field(data, ["aeff", "Aeff", "emissivity", "Emissivity"])
    return np.squeeze(np.asarray(aeff[idx], dtype=float))


def _interp2d_linear(z: np.ndarray, x_grid: np.ndarray, y_grid: np.ndarray, x: float, y: float) -> float:
    """Bilinear interpolation on a regular grid, with no SciPy dependency."""
    z = np.asarray(z, dtype=float)
    x_grid = np.asarray(x_grid, dtype=float)
    y_grid = np.asarray(y_grid, dtype=float)

    if z.ndim == 1:
        if z.size != x_grid.size * y_grid.size:
            raise ValueError(f"Flat grid has {z.size} values but expected {x_grid.size * y_grid.size}")
        z = z.reshape((x_grid.size, y_grid.size))
    elif z.shape == (y_grid.size, x_grid.size):
        z = z.T
    elif z.shape != (x_grid.size, y_grid.size):
        raise ValueError(
            f"Unsupported grid shape {z.shape}; expected {(x_grid.size, y_grid.size)} "
            f"or {(y_grid.size, x_grid.size)}"
        )

    x = float(np.clip(x, x_grid.min(), x_grid.max()))
    y = float(np.clip(y, y_grid.min(), y_grid.max()))

    ix = int(np.searchsorted(x_grid, x, side="right") - 1)
    iy = int(np.searchsorted(y_grid, y, side="right") - 1)
    ix = max(0, min(ix, x_grid.size - 2))
    iy = max(0, min(iy, y_grid.size - 2))

    x0, x1 = x_grid[ix], x_grid[ix + 1]
    y0, y1 = y_grid[iy], y_grid[iy + 1]
    tx = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
    ty = 0.0 if y1 == y0 else (y - y0) / (y1 - y0)

    z00 = z[ix, iy]
    z10 = z[ix + 1, iy]
    z01 = z[ix, iy + 1]
    z11 = z[ix + 1, iy + 1]
    return float((1 - tx) * (1 - ty) * z00 + tx * (1 - ty) * z10 + (1 - tx) * ty * z01 + tx * ty * z11)


def _hbeta_emissivity(temperature: float, density: float, h_i_aeff_data: Any = None) -> float:
    """Return Hbeta emissivity from chianti-tools SH95 Case-B data."""
    return float(rc.calc_emiss_h_beta(float(temperature), float(density), h_i_aeff_data=h_i_aeff_data))


def recomb_n_ii_new(
    n_ii_rc_data_br: Any,
    n_ii_rc_data: Any,
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    wavelength: float,
    iobs: float,
    *,
    return_details: bool = False,
) -> float | ORLResult:
    """Embedded Python equivalent of proEQUIB ``recomb_n_ii_new`` for benchmarking."""
    te = float(np.clip(float(temperature), 125.0, 20000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))

    _ = _match_wavelength(n_ii_rc_data_br, wavelength, tol=0.01)
    idx = _match_wavelength(n_ii_rc_data, wavelength, tol=0.01)
    lamb = float(_field(n_ii_rc_data, ["wavelength", "Wavelength", "wave", "Wave"])[idx])
    aeff_grid = _row_aeff(n_ii_rc_data, idx)

    dens_grid = np.log10(np.array([1.0e2, 1.0e3, 1.0e4, 1.0e5], dtype=float))
    temp_grid = np.log10(np.array([125.0, 500.0, 1000.0, 5000.0, 10000.0, 15000.0, 20000.0], dtype=float))

    aeff0 = _interp2d_linear(aeff_grid, temp_grid, dens_grid, np.log10(te), np.log10(ne))
    line_emissivity = aeff0 * 1.0e-15 * (H_PLANCK * C_LIGHT * 1.0e8 / lamb)

    hbeta = _hbeta_emissivity(temperature, density, h_i_aeff_data)
    intensity_for_abundance_1 = 100.0 * line_emissivity / hbeta
    abundance = float(iobs) / intensity_for_abundance_1

    if return_details:
        return ORLResult(float(abundance), float(intensity_for_abundance_1), float(line_emissivity), float(hbeta), lamb, idx)
    return float(abundance)


def recomb_o_ii_new(
    o_ii_rc_data_br: Any,
    o_ii_rc_data: Any,
    h_i_aeff_data: Any,
    temperature: float,
    density: float,
    wavelength: float,
    iobs: float,
    *,
    return_details: bool = False,
) -> float | ORLResult:
    """Embedded Python equivalent of proEQUIB ``recomb_o_ii_new`` for benchmarking."""
    te = float(np.clip(float(temperature), 100.0, 25000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))

    _ = _match_wavelength(o_ii_rc_data_br, wavelength, tol=0.01)
    idx = _match_wavelength(o_ii_rc_data, wavelength, tol=0.01)
    lamb = float(_field(o_ii_rc_data, ["wavelength", "Wavelength", "wave", "Wave"])[idx])
    emiss_grid = _row_aeff(o_ii_rc_data, idx)

    dens_grid = 0.2 * np.arange(16, dtype=float) + 2.0
    temp_grid = 0.1 * np.arange(25, dtype=float) + 2.0

    line_emissivity = _interp2d_linear(emiss_grid, dens_grid, temp_grid, np.log10(ne), np.log10(te))

    hbeta = _hbeta_emissivity(temperature, density, h_i_aeff_data)
    intensity_for_abundance_1 = 100.0 * line_emissivity / hbeta
    abundance = float(iobs) / intensity_for_abundance_1

    if return_details:
        return ORLResult(float(abundance), float(intensity_for_abundance_1), float(line_emissivity), float(hbeta), lamb, idx)
    return float(abundance)

DEFAULT_TEMPERATURE = 10000.0
DEFAULT_DENSITY = 5000.0
DEFAULT_OII_WAVELENGTH = 4649.13
DEFAULT_OII_IOBS = 1.20
DEFAULT_NII_WAVELENGTH = 5679.56
DEFAULT_NII_IOBS = 0.35


def _candidate_rc_dir(base_dir: Path, rc_dir: str = "atomic-data-rc") -> Path:
    """Resolve the recombination-data directory for common AtomNeb layouts."""
    direct = base_dir / rc_dir
    if direct.exists():
        return direct
    nested = base_dir / "atomneb" / rc_dir
    if nested.exists():
        return nested
    return direct


def _existing_default_base_dir() -> Path | None:
    """Return a likely AtomNeb-py base directory if one exists."""
    candidates = [
        os.environ.get("ATOMNEB_BASE_DIR"),
        os.environ.get("ATOMNEB_PY_BASE_DIR"),
        os.environ.get("PYEQUIB_ATOMNEB_BASE_DIR"),
        "../AtomNeb-py/atomneb",
        "../AtomNeb-py",
        "externals/atomneb",
    ]
    for item in candidates:
        if not item:
            continue
        path = Path(item).expanduser()
        if _candidate_rc_dir(path).exists():
            return path
    return None


def parse_args() -> argparse.Namespace:
    default_base = _existing_default_base_dir()
    parser = argparse.ArgumentParser(
        description=(
            "Compare chianti-tools O II SSB17 and N II FSL13 ORL abundance "
            "calculations with AtomNeb-py/proEQUIB-style reference helpers."
        )
    )
    parser.add_argument(
        "--base-dir",
        default=str(default_base) if default_base is not None else None,
        help=(
            "AtomNeb-py/AtomNeb base directory containing atomic-data-rc/. "
            "For AtomNeb-py this is often /path/to/AtomNeb-py/atomneb. "
            "Can also be supplied with ATOMNEB_BASE_DIR, ATOMNEB_PY_BASE_DIR, or PYEQUIB_ATOMNEB_BASE_DIR."
        ),
    )
    parser.add_argument(
        "--rc-dir",
        default="atomic-data-rc",
        help="AtomNeb recombination FITS subdirectory relative to --base-dir.",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=DEFAULT_TEMPERATURE,
        help="Electron temperature in K.",
    )
    parser.add_argument(
        "--density",
        type=float,
        default=DEFAULT_DENSITY,
        help="Electron density in cm^-3.",
    )
    parser.add_argument(
        "--oii-wavelength",
        type=float,
        default=DEFAULT_OII_WAVELENGTH,
        help="O II ORL wavelength in Angstrom.",
    )
    parser.add_argument(
        "--oii-iobs",
        type=float,
        default=DEFAULT_OII_IOBS,
        help="Observed O II intensity relative to Hbeta=100.",
    )
    parser.add_argument(
        "--nii-wavelength",
        type=float,
        default=DEFAULT_NII_WAVELENGTH,
        help="N II ORL wavelength in Angstrom.",
    )
    parser.add_argument(
        "--nii-iobs",
        type=float,
        default=DEFAULT_NII_IOBS,
        help="Observed N II intensity relative to Hbeta=100.",
    )
    parser.add_argument(
        "--line-window",
        type=float,
        default=0.05,
        help=(
            "Half-width in Angstrom used when reading one line from AtomNeb-py. "
            "The proEQUIB-style helper then matches within 0.01 Angstrom."
        ),
    )
    parser.add_argument(
        "--ct-oii-source",
        default="SSB17",
        help="chianti-tools O II source passed to rc.calc_abund_o_ii_rl.",
    )
    parser.add_argument(
        "--ct-nii-source",
        default="FSL13",
        help="chianti-tools N II source passed to rc.calc_abund_n_ii_rl.",
    )
    parser.add_argument(
        "--case",
        default="B",
        help="O II SSB17 case. The compact chianti-tools cache supports Case B.",
    )
    parser.add_argument(
        "--atol",
        type=float,
        default=0.0,
        help="Absolute abundance tolerance for comparison checks.",
    )
    parser.add_argument(
        "--rtol",
        type=float,
        default=5.0e-3,
        help="Relative abundance tolerance for comparison checks.",
    )
    parser.add_argument(
        "--no-check",
        action="store_true",
        help="Print the benchmark output but do not fail if abundances differ.",
    )
    return parser.parse_args()


def require_optional_packages():
    try:
        import atomneb  # type: ignore
    except Exception as exc:  # pragma: no cover - optional dependency example
        raise SystemExit(
            "This example requires AtomNeb-py. Install it or run from an AtomNeb-py "
            "checkout, then pass --base-dir /path/to/AtomNeb-py/atomneb."
        ) from exc
    return atomneb


def require_file(path: Path, label: str) -> Path:
    if not path.exists():
        raise SystemExit(
            f"Missing {label}: {path}\n"
            "Pass --base-dir /path/to/AtomNeb-py/atomneb, or set "
            "ATOMNEB_BASE_DIR, ATOMNEB_PY_BASE_DIR, or PYEQUIB_ATOMNEB_BASE_DIR."
        )
    return path


def _line_range(wavelength: float, half_width: float) -> list[float]:
    return [float(wavelength) - float(half_width), float(wavelength) + float(half_width)]


def _relative_difference(a: float, b: float) -> float:
    denom = max(abs(float(a)), abs(float(b)), np.finfo(float).tiny)
    return abs(float(a) - float(b)) / denom


def _format_abundance(value: float) -> str:
    return f"{float(value):.10e}"


def _print_abundance_block(
    label: str,
    *,
    reference,
    ct_value: float,
    ct_emissivity: float | None = None,
    ct_hbeta_emissivity: float | None = None,
) -> None:
    ref_value = float(reference.abundance if hasattr(reference, "abundance") else reference)

    ref_intensity_abund1 = (
        float(reference.intensity_for_abundance_1)
        if hasattr(reference, "intensity_for_abundance_1")
        else np.nan
    )
    ref_emissivity = float(reference.emissivity) if hasattr(reference, "emissivity") else np.nan
    ref_hbeta = (
        float(reference.hbeta_emissivity)
        if hasattr(reference, "hbeta_emissivity")
        else np.nan
    )
    matched_wavelength = (
        float(reference.wavelength) if hasattr(reference, "wavelength") else np.nan
    )

    ct_intensity_abund1 = np.nan
    if ct_emissivity is not None and ct_hbeta_emissivity is not None:
        if float(ct_hbeta_emissivity) > 0.0:
            ct_intensity_abund1 = 100.0 * float(ct_emissivity) / float(ct_hbeta_emissivity)

    def fmt(value: float, unit: str = "") -> str:
        if not np.isfinite(float(value)):
            return "--"
        suffix = f" {unit}" if unit else ""
        return f"{float(value):.10e}{suffix}"

    print(f"{label} abundance benchmark")
    if np.isfinite(matched_wavelength):
        print(f"  Matched wavelength: {matched_wavelength:.5f} A")
    print("  " + "Quantity".ljust(32) + "AtomNeb/proEQUIB".rjust(24) + "  " + "chianti-tools".rjust(24))
    print("  " + "-" * 82)
    rows = [
        ("abundance", ref_value, float(ct_value), ""),
        ("I(line), abundance=1", ref_intensity_abund1, ct_intensity_abund1, ""),
        ("line emissivity", ref_emissivity, float(ct_emissivity) if ct_emissivity is not None else np.nan, ""),
        ("Hbeta emissivity", ref_hbeta, float(ct_hbeta_emissivity) if ct_hbeta_emissivity is not None else np.nan, ""),
    ]
    for name, ref_col, ct_col, unit in rows:
        print("  " + name.ljust(32) + fmt(ref_col, unit).rjust(24) + "  " + fmt(ct_col, unit).rjust(24))
    print("  " + "-" * 82)
    print(f"  absolute difference: {abs(ref_value - float(ct_value)):.10e}")
    print(f"  relative difference: {_relative_difference(ref_value, ct_value):.10e}")


def main() -> None:
    args = parse_args()
    atomneb = require_optional_packages()

    if args.base_dir is None:
        raise SystemExit(
            "AtomNeb-py base directory was not found. Pass --base-dir "
            "/path/to/AtomNeb-py/atomneb, or set ATOMNEB_BASE_DIR, "
            "ATOMNEB_PY_BASE_DIR, or PYEQUIB_ATOMNEB_BASE_DIR."
        )

    base_dir = Path(args.base_dir).expanduser()
    atom_rc_dir = _candidate_rc_dir(base_dir, args.rc_dir)

    oii_atomneb_file = require_file(
        atom_rc_dir / "rc_o_iii_SSB17_orl_case_b.fits",
        "AtomNeb O II SSB17 Case-B FITS file",
    )
    nii_atomneb_file = require_file(
        atom_rc_dir / "rc_n_iii_FSL13.fits",
        "AtomNeb N II FSL13 FITS file",
    )

    print("--- AtomNeb/proEQUIB / chianti-tools O II and N II ORL abundance benchmark ---")
    print(f"AtomNeb base dir : {base_dir}")
    print(f"AtomNeb RC data  : {atom_rc_dir}")
    print(f"Temperature      : {args.temperature:g} K")
    print(f"Density          : {args.density:g} cm^-3")
    print(f"O II line        : {args.oii_wavelength:.5f} A, Iobs={args.oii_iobs:g} on Hbeta=100")
    print(f"N II line        : {args.nii_wavelength:.5f} A, Iobs={args.nii_iobs:g} on Hbeta=100")
    print()

    # Read narrow AtomNeb-py slices around the target lines.  The proEQUIB-style
    # helper only needs the requested line row, so this avoids loading a large
    # optical subset for every benchmark run.
    oii_atomneb_coeff = atomneb.read_aeff_o_ii_ssb17(
        str(oii_atomneb_file),
        "o",
        "iii",
        str(args.case).upper(),
        _line_range(args.oii_wavelength, args.line_window),
    )
    oii_atomneb_wave = atomneb.read_aeff_o_ii_ssb17(
        str(oii_atomneb_file),
        "o",
        "iii",
        str(args.case).upper(),
        _line_range(args.oii_wavelength, args.line_window),
        wavelength=True,
    )
    nii_atomneb_coeff = atomneb.read_aeff_n_ii_fsl13(
        str(nii_atomneb_file),
        "n",
        "iii",
        _line_range(args.nii_wavelength, args.line_window),
    )
    nii_atomneb_wave = atomneb.read_aeff_n_ii_fsl13(
        str(nii_atomneb_file),
        "n",
        "iii",
        _line_range(args.nii_wavelength, args.line_window),
        wavelength=True,
    )

    oii_atomneb = _merge_atomneb_coeff_and_wavelength(oii_atomneb_coeff, oii_atomneb_wave)
    nii_atomneb = _merge_atomneb_coeff_and_wavelength(nii_atomneb_coeff, nii_atomneb_wave)

    # The attached proEQUIB-compatible helper accepts separate branching-ratio
    # and coefficient objects for IDL signature parity.  The IDL-equivalent
    # expression used here matches the branching-ratio table for wavelength
    # parity but does not multiply by the branching ratio in the final abundance
    # expression, so the same AtomNeb line slice can safely satisfy both inputs.
    abund_o2_ref = recomb_o_ii_new(
        oii_atomneb,
        oii_atomneb,
        None,
        temperature=args.temperature,
        density=args.density,
        wavelength=args.oii_wavelength,
        iobs=args.oii_iobs,
        return_details=True,
    )
    abund_n2_ref = recomb_n_ii_new(
        nii_atomneb,
        nii_atomneb,
        None,
        temperature=args.temperature,
        density=args.density,
        wavelength=args.nii_wavelength,
        iobs=args.nii_iobs,
        return_details=True,
    )

    emiss_o2_ct = rc.calc_emiss_o_ii_rl(
        temperature=args.temperature,
        density=args.density,
        wavelength=args.oii_wavelength,
        o_ii_source=args.ct_oii_source,
        case=args.case,
    )
    emiss_n2_ct = rc.calc_emiss_n_ii_rl(
        temperature=args.temperature,
        density=args.density,
        wavelength=args.nii_wavelength,
        n_ii_source=args.ct_nii_source,
    )
    hbeta_ct = rc.calc_emiss_h_beta(args.temperature, args.density)

    abund_o2_ct = rc.calc_abund_o_ii_rl(
        temperature=args.temperature,
        density=args.density,
        wavelength=args.oii_wavelength,
        line_flux=args.oii_iobs,
        o_ii_source=args.ct_oii_source,
        case=args.case,
    )
    abund_n2_ct = rc.calc_abund_n_ii_rl(
        temperature=args.temperature,
        density=args.density,
        wavelength=args.nii_wavelength,
        line_flux=args.nii_iobs,
        n_ii_source=args.ct_nii_source,
    )

    _print_abundance_block(
        "O II",
        reference=abund_o2_ref,
        ct_value=abund_o2_ct,
        ct_emissivity=emiss_o2_ct,
        ct_hbeta_emissivity=hbeta_ct,
    )
    print()
    _print_abundance_block(
        "N II",
        reference=abund_n2_ref,
        ct_value=abund_n2_ct,
        ct_emissivity=emiss_n2_ct,
        ct_hbeta_emissivity=hbeta_ct,
    )
    print()

    failures: list[str] = []
    if not np.isclose(float(abund_o2_ref.abundance), float(abund_o2_ct), rtol=args.rtol, atol=args.atol):
        failures.append(
            "O II abundance differs beyond tolerance "
            f"(rtol={args.rtol:g}, atol={args.atol:g})"
        )
    if not np.isclose(float(abund_n2_ref.abundance), float(abund_n2_ct), rtol=args.rtol, atol=args.atol):
        failures.append(
            "N II abundance differs beyond tolerance "
            f"(rtol={args.rtol:g}, atol={args.atol:g})"
        )

    if failures:
        print("Benchmark checks: FAILED")
        for item in failures:
            print(f"- {item}")
        if not args.no_check:
            raise SystemExit(1)
    else:
        print("Benchmark checks: PASSED")


if __name__ == "__main__":
    main()
