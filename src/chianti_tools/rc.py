"""ASCII/TEXT recombination-data readers for AtomNeb-style rc_data trees."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np


RC_SUBDIRS = {
    "collection": "rc_collection",
    "ppb91": "rc_PPB91",
    "sh95": "rc_SH95",
    "pfsd12": "rc_he_ii_PFSD12",
    "fsl13": "rc_n_iii_FSL13",
    "ssb17": "rc_o_iii_SSB17",
}


def rc_path(rc_root: str | Path, collection: str, filename: str | None = None) -> Path:
    """Return a path inside an AtomNeb ``rc_data`` source tree."""

    root = Path(rc_root)
    sub = RC_SUBDIRS.get(collection.lower(), collection)
    path = root / sub
    return path / filename if filename else path


def available_rc_files(rc_root: str | Path) -> dict[str, list[Path]]:
    """List available recombination ASCII/TEXT files by collection."""

    out: dict[str, list[Path]] = {}
    for key, sub in RC_SUBDIRS.items():
        folder = Path(rc_root) / sub
        if folder.exists():
            out[key] = sorted([p for p in folder.iterdir() if p.is_file()])
    return out


def _noncomment_lines(path: Path) -> list[str]:
    lines = []
    for raw in path.read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        lines.append(s)
    return lines


def read_numeric_table(path: str | Path, skip_first: int = 0) -> np.ndarray:
    """Read a whitespace-separated numeric table with ragged-row padding."""

    rows = []
    for line in _noncomment_lines(Path(path))[skip_first:]:
        vals = []
        for tok in line.replace(",", " ").split():
            try:
                vals.append(float(tok.replace("D", "E").replace("d", "e")))
            except Exception:
                pass
        if vals:
            rows.append(vals)
    if not rows:
        return np.zeros((0, 0), dtype=float)
    ncol = max(len(r) for r in rows)
    arr = np.full((len(rows), ncol), np.nan, dtype=float)
    for i, row in enumerate(rows):
        arr[i, : len(row)] = row
    return arr


def read_sh95_file(path: str | Path) -> dict[str, Any]:
    """Read one Storey & Hummer 1995 SH95 coefficient file.

    The first row gives ``temp_num dens_num``.  Exactly ``temp_num*dens_num``
    rows are returned, ignoring trailing source-summary rows.
    """

    path = Path(path)
    lines = _noncomment_lines(path)
    if not lines:
        return {"file": str(path), "aeff": np.zeros((0, 0))}
    header = lines[0].split()
    temp_num = int(float(header[0])) if header else 0
    dens_num = int(float(header[1])) if len(header) > 1 else 0
    ngrid = temp_num * dens_num
    arr = read_numeric_table(path, skip_first=1)
    if ngrid > 0:
        arr = arr[:ngrid, :302] if arr.shape[1] >= 302 else arr[:ngrid, :]
    return {
        "file": str(path),
        "temp_num": temp_num,
        "dens_num": dens_num,
        "aeff": arr,
        "temperature": arr[:, 0] if arr.size else np.array([]),
        "density": arr[:, 1] if arr.shape[1] >= 2 else np.array([]),
    }


def read_h_i_aeff(rc_root: str | Path, case: str = "a") -> dict[str, Any]:
    """Read H I effective recombination data from ``rc_SH95``."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(rc_path(rc_root, "sh95", f"h_ii_aeff_{case}.dat"))


def read_he_ii_aeff(rc_root: str | Path, case: str = "a") -> dict[str, Any]:
    """Read He II effective recombination data from ``rc_SH95``."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(rc_path(rc_root, "sh95", f"he_iii_aeff_{case}.dat"))


def read_collection_file(rc_root: str | Path, name: str) -> dict[str, Any]:
    """Read one file from ``rc_collection`` as a numeric table."""

    path = rc_path(rc_root, "collection", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_ppb91_file(rc_root: str | Path, name: str) -> dict[str, Any]:
    """Read one PPB91 source file as a numeric table."""

    path = rc_path(rc_root, "ppb91", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_pfsd12_file(rc_root: str | Path, name: str) -> dict[str, Any]:
    """Read one PFSD12 He I source file as a numeric table."""

    path = rc_path(rc_root, "pfsd12", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_fsl13_file(rc_root: str | Path, name: str) -> dict[str, Any]:
    """Read one FSL13 N III source file as a numeric table."""

    path = rc_path(rc_root, "fsl13", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def find_ssb17_oii_lines(rc_root: str | Path) -> Path:
    """Find ``OIIlines_ABC`` or ``OIIlines_ABC.txt`` for SSB17."""

    folder = rc_path(rc_root, "ssb17")
    for name in ["OIIlines_ABC.txt", "OIIlines_ABC"]:
        path = folder / name
        if path.exists():
            return path
    raise FileNotFoundError(
        "SSB17 O II data not found. Download OIIlines_ABC from "
        "https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC "
        "or https://cdsarc.cds.unistra.fr/viz-bin/cat/VI/150 and place it in "
        f"{folder}/OIIlines_ABC or {folder}/OIIlines_ABC.txt"
    )


def read_ssb17_oii_lines(rc_root: str | Path) -> dict[str, Any]:
    """Read the SSB17 O II line table as raw text rows."""

    path = find_ssb17_oii_lines(rc_root)
    lines = _noncomment_lines(path)
    return {"file": str(path), "lines": lines, "n_lines": len(lines)}
