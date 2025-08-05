#!/usr/bin/env python3
"""Optional benchmark of chianti-tools ``print_ionic`` against pyEQUIB.

This example compares chianti-tools O III ``print_ionic`` output with
``pyequib.print_ionic`` using AtomNeb FITS files.  pyEQUIB/AtomNeb are optional
external dependencies and are not imported by chianti_tools itself.

The example is intended for a cloned pyEQUIB tree with the recursive AtomNeb
submodule, for example::

    git clone --recursive https://github.com/equib/pyEQUIB
    cd pyEQUIB

Then either run this script from that tree or pass the AtomNeb base directory::

    python /path/to/chianti-tools/examples/benchmark_pyequib.py --base-dir externals/atomneb

By default the script uses AtomNeb FITS data from ``atomic-data/chianti90`` and
H I SH95 recombination data from ``atomic-data-rc``.  chianti-tools uses the
currently selected CHIANTI database, or ``CHIANTI_ROOT`` if provided.
"""

from __future__ import annotations

import argparse
import os
from pathlib import Path

import numpy as np

import chianti_tools as ct


TEMPERATURE = np.float64(10000.0)
DENSITY = np.float64(1000.0)
LEVEL_NUM = 5
ION_NAME = "o_iii"


def _existing_default_base_dir() -> Path | None:
    """Return a likely AtomNeb base directory if one exists."""
    candidates = [
        os.environ.get("ATOMNEB_BASE_DIR"),
        os.environ.get("PYEQUIB_ATOMNEB_BASE_DIR"),
        "externals/atomneb",
        "../pyEQUIB/externals/atomneb",
        "pyEQUIB/externals/atomneb",
    ]
    for item in candidates:
        if not item:
            continue
        path = Path(item).expanduser()
        if path.exists():
            return path
    return None


def parse_args() -> argparse.Namespace:
    default_base = _existing_default_base_dir()
    parser = argparse.ArgumentParser(
        description="Compare chianti-tools print_ionic output with pyEQUIB/AtomNeb FITS data."
    )
    parser.add_argument(
        "--base-dir",
        default=str(default_base) if default_base is not None else None,
        help=(
            "AtomNeb base directory containing atomic-data/ and atomic-data-rc/. "
            "For a recursive pyEQUIB clone this is usually externals/atomneb. "
            "Can also be supplied with ATOMNEB_BASE_DIR or PYEQUIB_ATOMNEB_BASE_DIR."
        ),
    )
    parser.add_argument(
        "--data-dir",
        default="atomic-data/chianti90",
        help="AtomNeb CEL FITS subdirectory relative to --base-dir.",
    )
    parser.add_argument(
        "--rc-dir",
        default="atomic-data-rc",
        help="AtomNeb recombination FITS subdirectory relative to --base-dir.",
    )
    return parser.parse_args()


def require_optional_packages():
    try:
        import atomneb  # type: ignore
        import pyequib  # type: ignore
    except Exception as exc:  # pragma: no cover - optional dependency example
        raise SystemExit(
            "This example requires pyEQUIB and AtomNeb.  Clone pyEQUIB with "
            "submodules, for example: git clone --recursive https://github.com/equib/pyEQUIB"
        ) from exc
    return atomneb, pyequib


def require_file(path: Path, label: str) -> Path:
    if not path.exists():
        raise SystemExit(
            f"Missing {label}: {path}\n"
            "Pass --base-dir /path/to/pyEQUIB/externals/atomneb, or set "
            "ATOMNEB_BASE_DIR/PYEQUIB_ATOMNEB_BASE_DIR."
        )
    return path


def main() -> None:
    args = parse_args()
    atomneb, pyequib = require_optional_packages()

    root = os.environ.get("CHIANTI_ROOT")
    if root:
        # ct.set_root(root)  # Optional: uncomment to override saved datapath.
        pass  # use saved datapath; uncomment the line above to override for this run
    else:
        found = ct.get_root()
        root = str(found) if found is not None else None

    if args.base_dir is None:
        raise SystemExit(
            "AtomNeb base directory was not found. Pass --base-dir "
            "/path/to/pyEQUIB/externals/atomneb, or set ATOMNEB_BASE_DIR."
        )

    base_dir = Path(args.base_dir).expanduser()
    data_dir = Path(args.data_dir)
    rc_dir = Path(args.rc_dir)

    atom_elj_file = require_file(base_dir / data_dir / "AtomElj.fits", "AtomElj FITS file")
    atom_omij_file = require_file(base_dir / data_dir / "AtomOmij.fits", "AtomOmij FITS file")
    atom_aij_file = require_file(base_dir / data_dir / "AtomAij.fits", "AtomAij FITS file")
    atom_rc_sh95_file = require_file(base_dir / rc_dir / "rc_SH95.fits", "SH95 recombination FITS file")

    print("--- pyEQUIB / chianti-tools O III print_ionic benchmark ---")
    print(f"T, ne             : {float(TEMPERATURE):.1f} K, {float(DENSITY):.1f} cm^-3")
    print(f"chianti-tools root: {root if root else 'default/saved CHIANTI root'}")
    print(f"AtomNeb base dir  : {base_dir}")
    print(f"AtomNeb CEL data  : {data_dir}")
    print(f"AtomNeb RC data   : {rc_dir}")
    print(
        "Note: pyEQUIB uses AtomNeb FITS data selected by the user, while "
        "chianti-tools reads the selected CHIANTI folder directly.  Differences "
        "therefore mainly reflect atomic-data version/source choices."
    )
    print(
        "Very weak transitions may be zero in CHIANTI-style data and tiny nonzero "
        "in another package; this reflects atomic-data differences rather than "
        "a numerical failure."
    )
    print()

    hi_rc_data = atomneb.read_aeff_sh95(str(atom_rc_sh95_file), "h", "ii")
    o_iii_elj = atomneb.read_elj(str(atom_elj_file), "o", "iii", level_num=LEVEL_NUM)
    o_iii_omij = atomneb.read_omij(str(atom_omij_file), "o", "iii")
    o_iii_aij = atomneb.read_aij(str(atom_aij_file), "o", "iii")

    print("--- chianti-tools print_ionic output ---")
    ct.print_ionic(ION_NAME, TEMPERATURE, DENSITY, level_num=LEVEL_NUM)
    print()

    print("--- pyEQUIB print_ionic output ---")
    pyequib.print_ionic(
        temperature=TEMPERATURE,
        density=DENSITY,
        elj_data=o_iii_elj,
        omij_data=o_iii_omij,
        aij_data=o_iii_aij,
        h_i_aeff_data=hi_rc_data["aeff"][0],
    )


if __name__ == "__main__":
    main()
