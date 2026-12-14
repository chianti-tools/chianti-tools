#!/usr/bin/env python3
"""Benchmark chianti-tools O III ``print_ionic`` quantities against PyNeb.

This optional example compares the quantities printed by
``ct.print_ionic('o_iii', 10000, 1000, level_num=5)`` against PyNeb's default
``pn.Atom('O', 3)`` data.  The purpose is not to force exact equality, because
PyNeb and CHIANTI may use different default atomic data.

For a typical PyNeb installation, ``pn.Atom('O', 3)`` reports O III atomic data
similar to::

    o_iii_atom_FFT04-SZ00.dat
    o_iii_coll_SSB14.dat

corresponding to transition probabilities from Storey & Zeippen (2000) plus
Froese Fischer et al. (2004), and collision strengths from Storey, Sochi &
Badnell (2014).  chianti-tools reads the selected CHIANTI database, for example
CHIANTI 11 when ``XUVTOP`` points to a CHIANTI 11 installation.

Run with::

    export XUVTOP=/path/to/CHIANTI_11.0.2_database
    python examples/benchmark_pyneb.py

The example uses ``XUVTOP`` for the chianti-tools CHIANTI root, mirroring
the convention used by CHIANTI/ChiantiPy validation examples.
"""

from __future__ import annotations

import contextlib
import io
import os
from typing import Iterable

import numpy as np

try:
    import pyneb as pn
except ImportError as exc:  # pragma: no cover - optional example dependency
    raise SystemExit(
        "This example requires PyNeb. Install PyNeb before running "
        "examples/benchmark_pyneb.py."
    ) from exc

import chianti_tools as ct


TEMPERATURE = 10000.0
DENSITY = 1.0e3
LEVEL_NUM = 5
ION_NAME = "o_iii"

# 1-based upper -> lower transitions shown by print_ionic for level_num=5.
TRANSITIONS: list[tuple[int, int]] = [
    (2, 1),
    (3, 1), (3, 2),
    (4, 1), (4, 2), (4, 3),
    (5, 1), (5, 2), (5, 3), (5, 4),
]


def _as_1d(values: object, n: int | None = None) -> np.ndarray:
    """Return a squeezed one-dimensional float array."""
    arr = np.asarray(values, dtype=float).squeeze()
    if arr.ndim == 0:
        arr = arr.reshape(1)
    if arr.ndim > 1:
        # PyNeb sometimes returns shape (nlevel, ngrid); use the first grid point.
        arr = arr.reshape(arr.shape[0], -1)[:, 0]
    if n is not None:
        arr = arr[:n]
    return arr


def _relative_difference(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Return (chianti-tools - PyNeb) / PyNeb with safe zero handling."""
    out = np.full_like(a, np.nan, dtype=float)
    mask = np.isfinite(a) & np.isfinite(b) & (b != 0.0)
    out[mask] = (a[mask] - b[mask]) / b[mask]
    return out


def _pyneb_emissivity(atom: object, upper: int, lower: int) -> float:
    """Return PyNeb emissivity coefficient for one transition.

    PyNeb's ``getEmissivity`` convention is ``lev_i=upper, lev_j=lower``.
    """
    try:
        value = atom.getEmissivity(
            tem=TEMPERATURE,
            den=DENSITY,
            lev_i=int(upper),
            lev_j=int(lower),
        )
    except Exception:
        return float("nan")
    return float(np.asarray(value, dtype=float).squeeze())


def _ct_emissivity(upper: int, lower: int, root: str) -> float:
    """Return chianti-tools emissivity coefficient for one transition."""
    return float(
        ct.calc_emissivity(
            ION_NAME,
            temperature=TEMPERATURE,
            density=DENSITY,
            atomic_levels=f"{lower},{upper}/",
            level_num=LEVEL_NUM,
            root=root,
        )
    )


def _print_array_comparison(title: str, ct_values: Iterable[float], pn_values: Iterable[float]) -> None:
    ct_arr = np.asarray(list(ct_values), dtype=float)
    pn_arr = np.asarray(list(pn_values), dtype=float)
    rel = _relative_difference(ct_arr, pn_arr)
    print(title)
    print(f"{'level':>5s} {'chianti-tools':>16s} {'PyNeb':>16s} {'rel.diff':>12s}")
    for i, (a, b, r) in enumerate(zip(ct_arr, pn_arr, rel), start=1):
        print(f"{i:5d} {a:16.6e} {b:16.6e} {r:12.4e}")
    print()


def main() -> None:
    root = os.environ.get("XUVTOP")
    if not root:
        raise SystemExit(
            "Set XUVTOP to a CHIANTI database path before running this example, "
            "for example: export XUVTOP=/path/to/CHIANTI_11.0.2_database"
        )

    o3 = pn.Atom("O", 3)

    print("--- PyNeb / chianti-tools O III print_ionic benchmark ---")
    print(f"T, ne       : {TEMPERATURE:.1f} K, {DENSITY:.1f} cm^-3")
    print(f"level_num   : {LEVEL_NUM}")
    print("chianti-tools reads the CHIANTI database selected by XUVTOP.")
    print(f"XUVTOP/CHIANTI root: {root}")
    print()

    print("--- PyNeb default O III atomic data ---")
    # str(o3) prints the atom and collision filenames plus references in PyNeb.
    with contextlib.redirect_stdout(io.StringIO()) as buf:
        print(o3)
    text = buf.getvalue().strip()
    print(text if text else repr(o3))
    print()
    print(
        "Note: differences below mainly reflect different atomic data choices. "
        "PyNeb's default O III data commonly use FFT04/SZ00 A-values and SSB14 "
        "collision strengths, while chianti-tools uses the selected CHIANTI files."
    )
    print(
        "Very weak transitions may be zero in CHIANTI-style data and tiny nonzero "
        "in PyNeb's default dataset; this reflects atomic-data differences rather "
        "than a numerical failure."
    )
    print()

    ct_pop = ct.calc_populations(ION_NAME, temperature=TEMPERATURE, density=DENSITY, level_num=LEVEL_NUM, root=root)
    pn_pop = _as_1d(o3.getPopulations(tem=TEMPERATURE, den=DENSITY), LEVEL_NUM)
    _print_array_comparison("--- Level populations ---", ct_pop, pn_pop)

    ct_crit = ct.calc_crit_density(ION_NAME, temperature=TEMPERATURE, level_num=LEVEL_NUM, root=root)
    pn_crit = _as_1d(o3.getCritDensity(tem=TEMPERATURE), LEVEL_NUM)
    _print_array_comparison("--- Critical densities ---", ct_crit, pn_crit)

    print("--- Transition emissivity coefficients ---")
    print(f"{'transition':>10s} {'chianti-tools':>16s} {'PyNeb':>16s} {'rel.diff':>12s}")
    for upper, lower in TRANSITIONS:
        ct_j = _ct_emissivity(upper, lower, root)
        pn_j = _pyneb_emissivity(o3, upper, lower)
        rel = (ct_j - pn_j) / pn_j if np.isfinite(pn_j) and pn_j != 0.0 else np.nan
        print(f"{upper:1d}->{lower:<7d} {ct_j:16.6e} {pn_j:16.6e} {rel:12.4e}")
    print()

    print("--- chianti-tools print_ionic output ---")
    ct.print_ionic(ION_NAME, TEMPERATURE, DENSITY, level_num=LEVEL_NUM, root=root)
    print()

    print("--- PyNeb printIonic output ---")
    o3.printIonic(tem=TEMPERATURE, den=DENSITY, printA=True, printPop=True, printCrit=True)


if __name__ == "__main__":
    main()
