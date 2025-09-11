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

    python examples/benchmark_atomneb_orl_abundances.py --base-dir /path/to/AtomNeb-py/atomneb

The ``--base-dir`` argument should normally point to the directory containing
``atomic-data-rc``.  If it points to the parent checkout directory instead, the
script will also try ``--base-dir/atomneb``.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np

from chianti_tools import rc
from proequib_orl_helpers import recomb_n_ii_new, recomb_o_ii_new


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


def _print_abundance_block(label: str, *, reference, ct_value: float) -> None:
    ref_value = float(reference.abundance if hasattr(reference, "abundance") else reference)
    print(f"{label} abundance benchmark")
    print(f"  AtomNeb/proEQUIB-like abundance : {_format_abundance(ref_value)}")
    if hasattr(reference, "intensity_for_abundance_1"):
        print(f"  AtomNeb/proEQUIB I(line), abundance=1 : {reference.intensity_for_abundance_1:.10e}")
        print(f"  AtomNeb/proEQUIB line emissivity      : {reference.emissivity:.10e}")
        print(f"  Hbeta emissivity used                 : {reference.hbeta_emissivity:.10e}")
        print(f"  Matched wavelength                    : {reference.wavelength:.5f} A")
    print(f"  chianti-tools abundance              : {_format_abundance(ct_value)}")
    print(f"  absolute difference                  : {abs(ref_value - float(ct_value)):.10e}")
    print(f"  relative difference                  : {_relative_difference(ref_value, ct_value):.10e}")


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
    oii_atomneb = atomneb.read_aeff_o_ii_ssb17(
        str(oii_atomneb_file),
        "o",
        "iii",
        str(args.case).upper(),
        _line_range(args.oii_wavelength, args.line_window),
        wavelength=True,
    )
    nii_atomneb = atomneb.read_aeff_n_ii_fsl13(
        str(nii_atomneb_file),
        "n",
        "iii",
        _line_range(args.nii_wavelength, args.line_window),
        wavelength=True,
    )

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

    _print_abundance_block("O II", reference=abund_o2_ref, ct_value=abund_o2_ct)
    print()
    _print_abundance_block("N II", reference=abund_n2_ref, ct_value=abund_n2_ct)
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
