"""ASCII/TEXT recombination-data readers for AtomNeb-style rc_data trees."""

from __future__ import annotations

from pathlib import Path
from typing import Any
import shutil
import urllib.request
import zipfile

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


RC_DATA_REPOSITORY = "https://github.com/atomneb/rc2atomneb"
RC_DATA_ZIP_URL = "https://github.com/atomneb/rc2atomneb/archive/refs/heads/main.zip"


def _package_root() -> Path:
    """Return the installed/source package root directory."""

    here = Path(__file__).resolve()
    if here.parent.parent.name == "src":
        return here.parent.parent.parent
    return here.parent.parent


def bundled_rc_path() -> Path:
    """Return the conventional bundled rc_data path ``<package>/rc_data``."""

    return _package_root() / "rc_data"


def _is_rc_data_root(path: str | Path) -> bool:
    """Return True if a directory looks like AtomNeb/rc2atomneb rc_data."""

    p = Path(path)
    if not p.exists() or not p.is_dir():
        return False
    required_any = [
        p / "rc_SH95",
        p / "rc_collection",
        p / "rc_PPB91",
        p / "rc_he_ii_PFSD12",
        p / "rc_n_iii_FSL13",
        p / "rc_o_iii_SSB17",
    ]
    return any(x.exists() and x.is_dir() for x in required_any)


def _announce_rc_root(root: str | Path) -> None:
    """Print a short user-facing recombination-data root message."""

    print(f"chianti-tools: using recombination line data at {Path(root).expanduser().resolve()}")


def _find_default_rc_root() -> Path | None:
    """Return configured root or bundled rc_data when available."""

    if _DEFAULT_RC_ROOT is not None:
        return _DEFAULT_RC_ROOT
    bundled = bundled_rc_path()
    if _is_rc_data_root(bundled):
        return bundled
    return None


def _find_extracted_rc_data(parent: Path) -> Path:
    """Find rc_data after extracting the rc2atomneb repository ZIP."""

    parent = Path(parent)
    direct = parent / "rc_data"
    if _is_rc_data_root(direct):
        return direct
    if _is_rc_data_root(parent):
        return parent

    candidates = []
    for p in parent.rglob("rc_data"):
        if _is_rc_data_root(p):
            candidates.append(p)
    if candidates:
        candidates.sort(key=lambda p: (len(p.relative_to(parent).parts), str(p)))
        return candidates[0]

    listing = []
    for p in sorted(parent.iterdir()):
        kind = "dir" if p.is_dir() else "file"
        listing.append(f"{kind}: {p.name}")
    raise RuntimeError(
        "Could not identify rc_data in downloaded rc2atomneb archive.\n"
        f"Extraction directory: {parent}\n"
        "Top-level extracted entries:\n  "
        + "\n  ".join(listing[:80])
        + "\n\nManual workaround: clone https://github.com/atomneb/rc2atomneb and call "
          "chianti_tools.rc.set_rc_root('/path/to/rc2atomneb/rc_data')."
    )


def download_rc(
    *,
    dest: str | Path | None = None,
    overwrite: bool = False,
    url: str = RC_DATA_ZIP_URL,
) -> Path:
    """Download AtomNeb/rc2atomneb ``rc_data`` into ``<package>/rc_data``.

    The source repository is ``https://github.com/atomneb/rc2atomneb``.  The
    function downloads the repository ZIP archive, extracts its ``rc_data``
    directory, moves it to the destination, sets it as the active rc root, and
    returns the destination path.

    Parameters
    ----------
    dest:
        Destination directory. Defaults to ``<package>/rc_data``.
    overwrite:
        Replace an existing destination when ``True``. When ``False`` and the
        destination already exists, no download is performed.
    url:
        ZIP archive URL. Defaults to the main branch of atomneb/rc2atomneb.
    """

    dest = Path(dest).expanduser() if dest is not None else bundled_rc_path()

    if _is_rc_data_root(dest) and not overwrite:
        print(f"chianti-tools: recombination line data already exists at {dest}; not downloading again.")
        set_rc_root(dest)
        return dest

    dest.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = dest.parent / ".rc_data_download"
    if tmpdir.exists():
        shutil.rmtree(tmpdir)
    tmpdir.mkdir(parents=True)

    archive = tmpdir / "rc2atomneb-main.zip"
    print(f"chianti-tools: downloading recombination line data from {url}")
    urllib.request.urlretrieve(url, archive)

    print(f"chianti-tools: unpacking {archive}")
    with zipfile.ZipFile(archive, "r") as z:
        z.extractall(tmpdir)

    extracted = _find_extracted_rc_data(tmpdir)
    if dest.exists():
        shutil.rmtree(dest)
    shutil.copytree(extracted, dest)

    shutil.rmtree(tmpdir, ignore_errors=True)
    set_rc_root(dest)
    return dest



def set_rc_root(rc_root: str | Path) -> Path:
    """Set the default AtomNeb ``rc_data`` root used by recombination readers."""

    global _DEFAULT_RC_ROOT
    _DEFAULT_RC_ROOT = Path(rc_root).expanduser()
    _announce_rc_root(_DEFAULT_RC_ROOT)
    return _DEFAULT_RC_ROOT


def get_rc_root() -> Path | None:
    """Return the configured default ``rc_data`` root or bundled data if present."""

    return _find_default_rc_root()


def _require_rc_root(rc_root: str | Path | None = None) -> Path:
    if rc_root is not None:
        out = Path(rc_root).expanduser()
        _announce_rc_root(out)
        return out
    found = _find_default_rc_root()
    if found is not None:
        return found
    raise ValueError(
        "rc_data root is not set and bundled rc_data were not found. "
        "Pass rc_root=..., call chianti_tools.rc.set_rc_root(...), or download "
        "the AtomNeb/rc2atomneb recombination data with chianti_tools.download_rc()."
    )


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


# Announce bundled recombination data when available and no explicit root was set.
try:
    _bundled_rc = bundled_rc_path()
    if _is_rc_data_root(_bundled_rc) and get_rc_root() == _bundled_rc:
        _announce_rc_root(_bundled_rc)
except Exception:
    pass
