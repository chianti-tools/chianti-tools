#!/usr/bin/env python3
"""Optional AtomNeb-py benchmark for O II SSB17 and N II FSL13 ORL readers.

This example compares the AtomNeb-compatible recombination-line readers in
``chianti_tools.rc`` with AtomNeb-py's FITS readers for the Storey, Sochi &
Bastin (2017) O II Case-B optical data and the Fang, Storey & Liu (2013) N II
data.

AtomNeb-py is an optional external dependency and is not imported by
``chianti_tools`` itself.  Run this script with an AtomNeb-py checkout that
contains ``atomic-data-rc``.  For example::

    python examples/benchmark_atomneb_oii_nii.py --base-dir /path/to/AtomNeb-py/atomneb

The ``--base-dir`` argument should normally point to the directory containing
``atomic-data-rc``.  If it points to the parent checkout directory instead, the
script will also try ``--base-dir/atomneb``.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path
from typing import Iterable

import numpy as np

from chianti_tools import rc


OII_RANGE = (5320.0, 5330.0)
NII_RANGE = (4400.0, 7100.0)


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


def _candidate_rc_dir(base_dir: Path, rc_dir: str = "atomic-data-rc") -> Path:
    """Resolve the recombination-data directory for common AtomNeb layouts."""
    direct = base_dir / rc_dir
    if direct.exists():
        return direct
    nested = base_dir / "atomneb" / rc_dir
    if nested.exists():
        return nested
    return direct


def parse_args() -> argparse.Namespace:
    default_base = _existing_default_base_dir()
    parser = argparse.ArgumentParser(
        description=(
            "Compare chianti-tools AtomNeb-compatible O II SSB17 and N II FSL13 "
            "readers with AtomNeb-py FITS readers."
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
        "--oii-range",
        type=float,
        nargs=2,
        metavar=("WMIN", "WMAX"),
        default=OII_RANGE,
        help="O II wavelength range in Angstrom for the SSB17 comparison.",
    )
    parser.add_argument(
        "--nii-range",
        type=float,
        nargs=2,
        metavar=("WMIN", "WMAX"),
        default=NII_RANGE,
        help="N II wavelength range in Angstrom for the FSL13 comparison.",
    )
    parser.add_argument(
        "--atol",
        type=float,
        default=5.0e-3,
        help="Absolute wavelength tolerance in Angstrom for comparison checks.",
    )
    parser.add_argument(
        "--rtol",
        type=float,
        default=0.0,
        help="Relative wavelength tolerance for comparison checks.",
    )
    parser.add_argument(
        "--no-check",
        action="store_true",
        help="Print the benchmark output but do not fail if counts/wavelengths differ.",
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
            "Pass --base-dir /path/to/AtomNeb-py/atomneb, or set ATOMNEB_BASE_DIR, ATOMNEB_PY_BASE_DIR, or PYEQUIB_ATOMNEB_BASE_DIR."
        )
    return path


def _as_wavelength_array(data) -> np.ndarray:
    return np.asarray(data["wavelength"], dtype=float)


def _print_dataset(label: str, atomneb_data, ct_data) -> None:
    atom_wave = _as_wavelength_array(atomneb_data)
    ct_wave = _as_wavelength_array(ct_data)

    print(f"AtomNeb {label} wavelengths:")
    print(atom_wave[:10])
    print(f"AtomNeb {label} wavelength number:")
    print(len(atomneb_data))

    print(f"chianti-tools {label} wavelengths:")
    print(ct_wave[:10])
    print(f"chianti-tools {label} wavelength number:")
    print(len(ct_data))


def _check_dataset(label: str, atomneb_data, ct_data, *, atol: float, rtol: float) -> list[str]:
    atom_wave = _as_wavelength_array(atomneb_data)
    ct_wave = _as_wavelength_array(ct_data)
    failures: list[str] = []

    if len(atomneb_data) != len(ct_data):
        failures.append(
            f"{label}: selected-line count differs: AtomNeb={len(atomneb_data)}, "
            f"chianti-tools={len(ct_data)}"
        )
    elif not np.allclose(atom_wave, ct_wave, atol=atol, rtol=rtol):
        max_abs = float(np.max(np.abs(atom_wave - ct_wave))) if atom_wave.size else 0.0
        failures.append(
            f"{label}: wavelength arrays differ beyond tolerance "
            f"(max_abs_diff={max_abs:.6g} Angstrom, atol={atol}, rtol={rtol})"
        )
    return failures


def _range_text(values: Iterable[float]) -> str:
    low, high = values
    return f"[{float(low):.3f}, {float(high):.3f}] Angstrom"


def main() -> None:
    args = parse_args()
    atomneb = require_optional_packages()

    if args.base_dir is None:
        raise SystemExit(
            "AtomNeb-py base directory was not found. Pass --base-dir "
            "/path/to/AtomNeb-py/atomneb, or set ATOMNEB_BASE_DIR, ATOMNEB_PY_BASE_DIR, or PYEQUIB_ATOMNEB_BASE_DIR."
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

    print("--- AtomNeb-py / chianti-tools O II and N II ORL reader benchmark ---")
    print(f"AtomNeb base dir: {base_dir}")
    print(f"AtomNeb RC data : {atom_rc_dir}")
    print(f"O II range      : {_range_text(args.oii_range)}")
    print(f"N II range      : {_range_text(args.nii_range)}")
    print(
        "Note: AtomNeb-py reads FITS products, while chianti-tools reads its "
        "rc_data products and returns AtomNeb-compatible dictionary objects."
    )
    print()

    oii_atomneb = atomneb.read_aeff_o_ii_ssb17(
        str(oii_atomneb_file),
        "o",
        "iii",
        "B",
        list(args.oii_range),
        wavelength=True,
    )
    nii_atomneb = atomneb.read_aeff_n_ii_fsl13(
        str(nii_atomneb_file),
        "n",
        "iii",
        list(args.nii_range),
        wavelength=True,
    )

    oii_ct = rc.read_aeff_o_ii_ssb17(
        None,
        "o",
        "iii",
        "B",
        list(args.oii_range),
        wavelength=True,
    )
    nii_ct = rc.read_aeff_n_ii_fsl13(
        None,
        "n",
        "iii",
        list(args.nii_range),
        wavelength=True,
    )

    _print_dataset("O II", oii_atomneb, oii_ct)
    print()
    _print_dataset("N II", nii_atomneb, nii_ct)
    print()

    failures = []
    failures.extend(_check_dataset("O II", oii_atomneb, oii_ct, atol=args.atol, rtol=args.rtol))
    failures.extend(_check_dataset("N II", nii_atomneb, nii_ct, atol=args.atol, rtol=args.rtol))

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
