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


_DEFAULT_RC_ROOT: Path | None = None


def set_rc_root(rc_root: str | Path) -> Path:
    """Set the default AtomNeb ``rc_data`` root used by recombination readers."""

    global _DEFAULT_RC_ROOT
    _DEFAULT_RC_ROOT = Path(rc_root).expanduser()
    return _DEFAULT_RC_ROOT


def get_rc_root() -> Path | None:
    """Return the configured default ``rc_data`` root, if any."""

    return _DEFAULT_RC_ROOT


def _require_rc_root(rc_root: str | Path | None = None) -> Path:
    if rc_root is not None:
        return Path(rc_root).expanduser()
    if _DEFAULT_RC_ROOT is not None:
        return _DEFAULT_RC_ROOT
    raise ValueError("rc_data root is not set. Pass rc_root=... or call chianti_tools.rc.set_rc_root(...).")


def _trim_info(data: dict, keep: set[str], all_info: bool) -> dict:
    if all_info:
        return data
    return {k: v for k, v in data.items() if k in keep}


def rc_path(rc_root: str | Path | None, collection: str, filename: str | None = None) -> Path:
    """Return a path inside an AtomNeb ``rc_data`` source tree."""

    root = _require_rc_root(rc_root)
    sub = RC_SUBDIRS.get(collection.lower(), collection)
    path = root / sub
    return path / filename if filename else path


def available_rc_files(rc_root: str | Path | None = None) -> dict[str, list[Path]]:
    """List available recombination ASCII/TEXT files by collection."""

    out: dict[str, list[Path]] = {}
    root = _require_rc_root(rc_root)
    for key, sub in RC_SUBDIRS.items():
        folder = root / sub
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


def read_sh95_file(
    path: str | Path,
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read one Storey & Hummer 1995 SH95 coefficient file.

    By default, ``aeff`` excludes the first two temperature/density columns
    because these are returned separately as ``temperature`` and ``density``.
    Set ``atomneb_compatible=True`` to keep the first two columns in ``aeff``.
    Set ``all_info=True`` to include file path and grid-size metadata.
    """

    path = Path(path)
    lines = _noncomment_lines(path)
    if not lines:
        data = {"file": str(path), "temp_num": 0, "dens_num": 0, "aeff": np.zeros((0, 0)), "temperature": np.array([]), "density": np.array([]), "atomneb_compatible": atomneb_compatible}
        return _trim_info(data, {"aeff", "temperature", "density"}, all_info)
    header = lines[0].split()
    temp_num = int(float(header[0])) if header else 0
    dens_num = int(float(header[1])) if len(header) > 1 else 0
    ngrid = temp_num * dens_num
    arr = read_numeric_table(path, skip_first=1)
    if ngrid > 0:
        arr = arr[:ngrid, :302] if arr.shape[1] >= 302 else arr[:ngrid, :]
    temperature = arr[:, 0] if arr.size else np.array([])
    density = arr[:, 1] if arr.shape[1] >= 2 else np.array([])
    aeff = arr if atomneb_compatible else (arr[:, 2:] if arr.shape[1] >= 3 else np.zeros((arr.shape[0], 0)))
    data = {
        "file": str(path),
        "temp_num": temp_num,
        "dens_num": dens_num,
        "aeff": aeff,
        "temperature": temperature,
        "density": density,
        "atomneb_compatible": atomneb_compatible,
    }
    return _trim_info(data, {"aeff", "temperature", "density"}, all_info)


def read_h_i_aeff(
    rc_root: str | Path | None = None,
    case: str = "b",
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read H I effective recombination data from ``rc_SH95``. Default is case B."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(
        rc_path(rc_root, "sh95", f"h_ii_aeff_{case}.dat"),
        atomneb_compatible=atomneb_compatible,
        all_info=all_info,
    )


def read_he_ii_aeff(
    rc_root: str | Path | None = None,
    case: str = "a",
    atomneb_compatible: bool = False,
    all_info: bool = False,
) -> dict[str, Any]:
    """Read He II effective recombination data from ``rc_SH95``."""

    case = case.lower().strip()
    if case not in {"a", "b"}:
        raise ValueError("case must be 'a' or 'b'")
    return read_sh95_file(
        rc_path(rc_root, "sh95", f"he_iii_aeff_{case}.dat"),
        atomneb_compatible=atomneb_compatible,
        all_info=all_info,
    )


def read_collection_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one file from ``rc_collection`` as a numeric table."""

    path = rc_path(rc_root, "collection", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_ppb91_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one PPB91 source file as a numeric table."""

    path = rc_path(rc_root, "ppb91", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_pfsd12_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one PFSD12 He I source file as a numeric table."""

    path = rc_path(rc_root, "pfsd12", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def read_fsl13_file(rc_root: str | Path | None, name: str) -> dict[str, Any]:
    """Read one FSL13 N III source file as a numeric table."""

    path = rc_path(rc_root, "fsl13", name)
    return {"file": str(path), "data": read_numeric_table(path)}


def find_ssb17_oii_lines(rc_root: str | Path | None = None) -> Path:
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


def read_ssb17_oii_lines(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read the SSB17 O II line table as raw text rows."""

    path = find_ssb17_oii_lines(rc_root)
    lines = _noncomment_lines(path)
    return {"file": str(path), "lines": lines, "n_lines": len(lines)}
