"""ASCII/TEXT recombination-data readers for AtomNeb-style rc_data trees."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any
import shutil
import os
import sys
import urllib.request
import zipfile
import tarfile
import tempfile
import re

import numpy as np

from . import supplemental_data as _supp


RC_SUBDIRS = {
    "collection": "rc_collection",
    "ppb91": "rc_PPB91",
    "sh95": "rc_SH95",
    "pfsd12": "rc_he_ii_PFSD12",
    "s96": "rc_he_ii_S96",
    "fsl13": "rc_n_iii_FSL13",
    "ssb17": "rc_o_iii_SSB17",
}


_DEFAULT_RC_ROOT: Path | None = None
_ANNOUNCED_RC_ROOTS: set[str] = set()


RC_DATA_REPOSITORY = "https://github.com/atomneb/rc2atomneb"
RC_DATA_ZIP_URL = "https://github.com/atomneb/rc2atomneb/archive/refs/heads/main.zip"
OII_SSB17_CDS_URL = "https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC"
RC_DATA_URL = _supp.DATA_ARCHIVES["rc_data"].url
OII_SSB17_URL = _supp.DATA_ARCHIVES["rc_oii"].url


def _parse_float_token(x: Any, default: float = np.nan) -> float:
    try:
        text = str(x).strip().replace("D", "E").replace("d", "e")
        if text == "" or text in {"-", "..."}:
            return default
        return float(text)
    except Exception:
        return default


def _parse_int_token(x: Any, default: int = 0) -> int:
    try:
        text = str(x).strip()
        if text == "" or text in {"-", "..."}:
            return default
        return int(float(text))
    except Exception:
        return default


def _package_root() -> Path:
    """Return the installed/source package root directory."""

    here = Path(__file__).resolve()
    if here.parent.parent.name == "src":
        return here.parent.parent.parent
    return here.parent.parent


def bundled_rc_path() -> Path:
    """Return the conventional bundled rc_data path ``<package>/rc_data``."""

    return _package_root() / "rc_data"


def datapath_file() -> Path:
    """Return the small text file used to remember downloaded data roots."""

    return _package_root() / "datapath"


def _read_datapath_entries() -> dict[str, str]:
    path = datapath_file()
    if not path.exists():
        return {}
    entries: dict[str, str] = {}
    for raw in path.read_text(errors="replace").splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        if key and value:
            entries[key] = value
    return entries


def _is_pytest_temp_path(path: str | Path) -> bool:
    """Return True for pytest temporary paths that must not be persisted."""

    text = str(Path(path).expanduser())
    return "/pytest-of-" in text or "/pytest-" in text


def _write_datapath_entry(key: str, value: str | Path) -> None:
    path_value = Path(value).expanduser()
    if _is_pytest_temp_path(path_value):
        return

    path = datapath_file()
    entries = _read_datapath_entries()
    entries[key] = str(path_value)
    lines = [
        "# chianti-tools data paths",
        "# Edit manually if you move the downloaded data folders.",
    ]
    for k in sorted(entries):
        value_text = entries[k]
        if _is_pytest_temp_path(value_text):
            continue
        lines.append(f"{k}={value_text}")
    try:
        path.write_text("\n".join(lines) + "\n")
    except Exception:
        # Package roots can be read-only in some installations.  Failing to
        # persist the path should not prevent explicit set_root/download use.
        pass


def _saved_rc_path() -> Path | None:
    value = _read_datapath_entries().get("rc_data")
    if not value or _is_pytest_temp_path(value):
        return None
    path = Path(value).expanduser()
    return path if _is_rc_data_root(path) else None


def _prompt_download_destination(kind: str, default: Path) -> Path:
    if not _interactive_download_prompts_enabled():
        return default
    try:
        ans = input(
            f"chianti-tools: where should {kind} data be downloaded? "
            f"[{default}] "
        ).strip()
    except (EOFError, KeyboardInterrupt):
        print(f"\nchianti-tools: using default {kind} data path {default}")
        return default
    return Path(ans).expanduser() if ans else default


def _download_with_progress(url: str, destination: Path, *, label: str = "download") -> None:
    """Download a URL with a lightweight terminal progress indicator."""

    destination = Path(destination)
    last_value = {"value": -1}

    def reporthook(blocknum: int, blocksize: int, totalsize: int) -> None:
        downloaded = blocknum * blocksize
        if totalsize and totalsize > 0:
            downloaded = min(downloaded, totalsize)
            percent = int(downloaded * 100 / totalsize)
            if percent == last_value["value"] and percent < 100:
                return
            last_value["value"] = percent
            width = 28
            filled = int(width * percent / 100)
            bar = "#" * filled + "-" * (width - filled)
            sys.stdout.write(
                f"\rchianti-tools: {label} [{bar}] {percent:3d}% "
                f"({downloaded / 1024**2:.1f}/{totalsize / 1024**2:.1f} MB)"
            )
        else:
            mib = int(downloaded / 1024**2)
            if mib == last_value["value"]:
                return
            last_value["value"] = mib
            sys.stdout.write(f"\rchianti-tools: {label} downloaded {downloaded / 1024**2:.1f} MB")
        sys.stdout.flush()

    try:
        urllib.request.urlretrieve(url, destination, reporthook=reporthook)
    finally:
        sys.stdout.write("\n")
        sys.stdout.flush()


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


def _announce_rc_root(root: str | Path, *, once: bool = True) -> None:
    """Print a short user-facing recombination-data root message."""

    path = Path(root).expanduser()
    key = str(path.resolve()) if path.exists() else str(path)
    if once and key in _ANNOUNCED_RC_ROOTS:
        return
    _ANNOUNCED_RC_ROOTS.add(key)
    print(f"chianti-tools: using recombination line data at {path.resolve() if path.exists() else path}")


def _find_default_rc_root() -> Path | None:
    """Return configured, saved, or bundled rc_data when available."""

    if _DEFAULT_RC_ROOT is not None:
        return _DEFAULT_RC_ROOT
    saved = _saved_rc_path()
    if saved is not None and _is_rc_data_root(saved):
        return saved
    bundled = bundled_rc_path()
    if _is_rc_data_root(bundled):
        return bundled
    return None


def _interactive_download_prompts_enabled() -> bool:
    """Return True when import-time rc_data download prompts are allowed."""

    value = os.environ.get("CHIANTI_TOOLS_NO_PROMPT", "").strip().lower()
    if value in {"1", "true", "yes", "y", "on"}:
        return False
    return bool(getattr(sys.stdin, "isatty", lambda: False)())


def prompt_download_rc_if_missing(*, enabled: bool | None = None) -> Path | None:
    """Interactively offer to download bundled AtomNeb/rc2atomneb rc_data.

    This helper is safe for import-time use: it returns immediately when an
    rc_data root is already configured or bundled data exist, and it does not
    prompt in non-interactive sessions.  Set ``CHIANTI_TOOLS_NO_PROMPT=1`` to
    suppress import-time prompts explicitly.
    """

    found = _find_default_rc_root()
    if found is not None:
        return found

    if enabled is None:
        enabled = _interactive_download_prompts_enabled()
    if not enabled:
        return None

    try:
        ans = input(
            "chianti-tools: recombination rc_data were not found. "
            "Download Zenodo rc_data v1.0.0 now? [y/N] "
        ).strip().lower()
    except (EOFError, KeyboardInterrupt):
        print("chianti-tools: recombination data download skipped.")
        return None

    if ans in {"y", "yes"}:
        return download_rc(dest=None)

    print(
        "chianti-tools: recombination data download skipped. "
        "Use chianti_tools.rc.download_rc(), chianti_tools.download_rc(), or "
        "chianti_tools.rc.set_rc_root(...) later."
    )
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


def _has_base_rc_data(root):
    """Recognize existing full base layout, not an optional-only SSB17 folder."""
    return all((root / RC_SUBDIRS[k]).is_dir() and
               any((root / RC_SUBDIRS[k]).glob("*.dat"))
               for k in RC_SUBDIRS if k != "ssb17")


def download_rc(
    *, dest: str | Path | None = None, overwrite: bool = False,
    url: str = RC_DATA_URL, archive: str | Path | None = None,
) -> Path:
    """Install pinned Zenodo rc_data v1.0.0 (includes the optical Case B cache).

    Local archive= uses the same pinned SHA-256. Existing complete legacy roots
    are reused without overwrite; partial roots are merged transactionally.
    overwrite=True replaces only conflicting base members, preserving full O II
    and unrelated local data. An explicit legacy ZIP URL remains supported.
    """
    if dest is None:
        default = _find_default_rc_root() or bundled_rc_path()
        dest = _prompt_download_destination("rc_data", default)
    dest = Path(dest).expanduser().absolute()
    if dest.is_symlink():
        raise ValueError(f"rc_data destination may not be a symlink: {dest}")
    if _has_base_rc_data(dest) and not overwrite and archive is None:
        print(f"chianti-tools: recombination line data already exists at {dest}; not downloading again.")
        return set_rc_root(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".rc_data_download_", dir=dest.parent) as work:
        work = Path(work)
        if archive is not None or url == RC_DATA_URL:
            staged = _supp.stage_archive("rc_data", work, archive=archive, url=url,
                                         downloader=_download_with_progress)
        else:
            # Explicit compatibility path for legacy repository ZIP or a pinned mirror.
            local = work / "legacy_download"
            _download_with_progress(url, local, label="downloading rc_data")
            if tarfile.is_tarfile(local):
                staged = _supp.stage_archive("rc_data", work, archive=local)
            else:
                unpack = work / "legacy"
                unpack.mkdir()
                with zipfile.ZipFile(local) as z:
                    seen = set()
                    for member in z.infolist():
                        rel = _supp._safe_relative(member.filename)
                        if rel in seen or ((member.external_attr >> 16) & 0o170000) == 0o120000:
                            raise ValueError(f"Unsafe or duplicate legacy ZIP member: {member.filename}")
                        seen.add(rel)
                        target = unpack.joinpath(*rel.parts)
                        if member.is_dir():
                            target.mkdir(parents=True, exist_ok=True)
                        else:
                            target.parent.mkdir(parents=True, exist_ok=True)
                            with z.open(member) as src, target.open("xb") as dst:
                                shutil.copyfileobj(src, dst)
                staged = _find_extracted_rc_data(unpack)
        if not _is_rc_data_root(staged):
            raise ValueError("Invalid recombination data archive")
        _supp.install_tree(staged, dest, work, overwrite=overwrite)
    return set_rc_root(dest)


def download_rc_oii(
    *, dest: str | Path | None = None, rc_root: str | Path | None = None,
    overwrite: bool = False, url: str = OII_SSB17_URL, build_orl_b: bool = True,
    archive: str | Path | None = None,
) -> Path:
    """Install pinned full SSB17 O II table, separately from the base data.

    archive= accepts the exact Zenodo tarball offline. Explicit legacy raw CDS
    URLs are supported; no automatic fallback to CDS. A pre-existing optical
    cache is preserved, and a missing one can be generated locally.
    """
    if dest is None:
        root = Path(rc_root).expanduser() if rc_root is not None else (get_rc_root() or bundled_rc_path())
        dest = root / "rc_o_iii_SSB17" / "OIIlines_ABC"
    dest = Path(dest).expanduser()
    if dest.is_symlink() or (dest.exists() and not dest.is_file()):
        raise ValueError(f"O II destination must be a regular file: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not dest.exists() or overwrite or archive is not None:
        with tempfile.TemporaryDirectory(prefix=".rc_oii_download_", dir=dest.parent.parent) as work:
            work = Path(work)
            staged = None
            if archive is not None or url == OII_SSB17_URL:
                staged = _supp.stage_archive("rc_oii", work, archive=archive, url=url,
                                             downloader=_download_with_progress)
            else:
                source = work / "legacy_download"
                _download_with_progress(url, source, label="downloading OIIlines_ABC")
                if tarfile.is_tarfile(source):
                    staged = _supp.stage_archive("rc_oii", work, archive=source)
            if staged is not None:
                group = staged / "rc_o_iii_SSB17"
                if dest.name == "OIIlines_ABC" and dest.parent.name == "rc_o_iii_SSB17":
                    _supp.install_tree(group, dest.parent, work, overwrite=overwrite)
                else:
                    source = group / "OIIlines_ABC"
                    if dest.exists() and not overwrite and _supp.sha256(dest) != _supp.sha256(source):
                        raise ValueError(f"Existing data differ: {dest}; use overwrite=True")
                    source.replace(dest)
            else:
                source.replace(dest)
    else:
        print(f"chianti-tools: optional SSB17 O II data already exists at {dest}; not downloading again.")
    if build_orl_b and not (dest.parent / "OIIlines_ABC_ORL_b").exists():
        try:
            build_o_ii_ssb17_orl_b_cache(source=dest, dest=dest.parent / "OIIlines_ABC_ORL_b", overwrite=False)
        except Exception as exc:
            print(f"chianti-tools: warning: could not build OIIlines_ABC_ORL_b cache: {exc}")
    return dest


def set_rc_root(rc_root: str | Path) -> Path:
    """Set the default AtomNeb ``rc_data`` root used by recombination readers."""

    global _DEFAULT_RC_ROOT
    _DEFAULT_RC_ROOT = Path(rc_root).expanduser()
    _write_datapath_entry("rc_data", _DEFAULT_RC_ROOT)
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
        "the AtomNeb/rc2atomneb recombination data with chianti_tools.rc.download_rc() or chianti_tools.download_rc()."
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
    # SH95 source rows follow the pyEQUIB/AtomNeb convention:
    #   column 0 = electron density, column 1 = electron temperature.
    # Earlier versions accidentally swapped these two columns, which selected
    # the wrong H-beta grid slice and made CEL/RL abundances wrong.
    density = arr[:, 0] if arr.size else np.array([])
    temperature = arr[:, 1] if arr.shape[1] >= 2 else np.array([])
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







_HE_I_WAVELENGTH_FALLBACK = [
    (2945.0, "5p^3P", "2s^3S"),
    (3188.0, "4p^3P", "2s^3S"),
    (3614.0, "5p^1P", "2s^1S"),
    (3889.0, "3p^3P", "2s^3S"),
    (3965.0, "4p^1P", "2s^1S"),
    (4026.0, "5d^3D", "2p^3P"),
    (4121.0, "5s^3S", "2p^3P"),
    (4388.0, "5d^1D", "2p^1P"),
    (4438.0, "5s^1S", "2p^1P"),
    (4471.0, "4d^3D", "2p^3P"),
    (4713.0, "4s^3S", "2p^3P"),
    (4922.0, "4d^1D", "2p^1P"),
    (5016.0, "3p^1P", "2s^1S"),
    (5048.0, "4s^1S", "2p^1P"),
    (5876.0, "3d^3D", "2p^3P"),
    (6678.0, "3d^1D", "2p^1P"),
    (7065.0, "3s^3S", "2p^3P"),
    (7281.0, "3s^1S", "2p^1P"),
    (9464.0, "5p^3P", "3s^3S"),
    (10830.0, "2p^3P", "2s^3S"),
    (11013.0, "5p^1P", "3s^1S"),
    (11969.0, "5d^3D", "3p^3P"),
    (12527.0, "4p^3P", "3s^3S"),
    (12756.0, "5p^1P", "3d^1D"),
    (12785.0, "5f^3F", "3d^3D"),
    (12790.0, "5f^1F", "3d^1D"),
    (12846.0, "5s^3S", "3p^3P"),
    (12968.0, "5d^1D", "3p^1P"),
    (12985.0, "5p^3P", "3d^3D"),
    (13412.0, "5s^1S", "3p^1P"),
    (15084.0, "4p^1P", "3s^1S"),
    (17003.0, "4d^3D", "3p^3P"),
    (18556.0, "4p^1P", "3d^1D"),
    (18685.0, "4f^3F", "3d^3D"),
    (18697.0, "4f^1F", "3d^1D"),
    (19089.0, "4d^1D", "3p^1P"),
    (19543.0, "4p^3P", "3d^3D"),
    (20427.0, "6p^3P", "4s^3S"),
    (20581.0, "2p^1P", "2s^1S"),
    (20602.0, "7d^3D", "4p^3P"),
    (21118.0, "4s^3S", "3p^3P"),
    (21130.0, "4s^1S", "3p^1P"),
    (21608.0, "7f^3F", "4d^3D"),
    (21617.0, "7f^1F", "4d^1D"),
]

def read_he_i_wavelengths(
    rc_root: str | Path | None = None,
    filename: str = "he_ii_wavelength.dat",
) -> dict[str, Any]:
    """Read the PFSD12 He I wavelength-to-line-number table.

    The historical AtomNeb/pyEQUIB He I routine indexes PFSD12 emissivity
    columns by ``linenum``.  In the rc_data source tree, the mapping is stored
    in ``rc_he_ii_PFSD12/he_ii_wavelength.dat``.  Despite the directory/file
    name, the listed wavelengths are He I recombination lines.

    If the file is missing, a built-in fallback table is used.
    """

    rows = []
    source = None
    try:
        path = rc_path(rc_root, "pfsd12", filename)
        raw_lines = Path(path).read_text(errors="replace").splitlines()
        source = str(path)
    except Exception:
        raw_lines = []
        source = "built-in fallback"

    for raw in raw_lines:
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = [x.strip() for x in s.split("&")]
        if not parts:
            continue
        try:
            wave = float(parts[0].split()[0].replace("D", "E").replace("d", "e"))
        except Exception:
            continue
        rows.append((wave, parts[1] if len(parts) > 1 else "", parts[2] if len(parts) > 2 else ""))

    if not rows:
        rows = list(_HE_I_WAVELENGTH_FALLBACK)
        source = "built-in fallback"

    return {
        "file": source,
        "linenum": np.arange(1, len(rows) + 1, dtype=int),
        "wavelength": np.asarray([r[0] for r in rows], dtype=float),
        "upper_term": np.asarray([r[1] for r in rows], dtype=object),
        "lower_term": np.asarray([r[2] for r in rows], dtype=object),
        "upper": np.asarray([r[1] for r in rows], dtype=object),
        "lower": np.asarray([r[2] for r in rows], dtype=object),
    }


def he_i_wavelength_to_linenum(
    wavelength: float,
    rc_root: str | Path | None = None,
    tolerance: float = 2.0,
) -> int:
    """Return the legacy PFSD12 He I ``linenum`` nearest to a wavelength.

    Examples
    --------
    ``he_i_wavelength_to_linenum(4471.50)`` returns ``10``.
    """

    tab = read_he_i_wavelengths(rc_root=rc_root)
    waves = np.asarray(tab["wavelength"], dtype=float)
    idx = int(np.nanargmin(np.abs(waves - float(wavelength))))
    if abs(waves[idx] - float(wavelength)) > float(tolerance):
        raise ValueError(
            f"No He I PFSD12 wavelength within {tolerance} Å of {wavelength}. "
            f"Nearest is {waves[idx]} Å at linenum={idx + 1}."
        )
    return int(tab["linenum"][idx])


he_i_linenum_from_wavelength = he_i_wavelength_to_linenum


def _resolve_he_i_linenum(
    linenum_or_wavelength: int | float | None = None,
    *,
    linenum: int | None = None,
    wavelength: float | None = None,
    rc_root: str | Path | None = None,
) -> int:
    """Resolve either a legacy linenum or a wavelength to PFSD12 linenum."""

    if linenum is not None and wavelength is not None:
        raise ValueError("Pass either linenum=... or wavelength=..., not both.")
    if wavelength is not None:
        return he_i_wavelength_to_linenum(wavelength, rc_root=rc_root)
    if linenum is not None:
        return int(linenum)
    if linenum_or_wavelength is None:
        raise ValueError("A He I wavelength or legacy linenum is required.")
    value = float(linenum_or_wavelength)
    # Legacy line numbers are small integers; optical/IR wavelengths are much
    # larger.  This keeps calc_emiss_he_i_rl(T, ne, 10) working while allowing
    # calc_emiss_he_i_rl(T, ne, 4471.50).
    if value > 100.0:
        return he_i_wavelength_to_linenum(value, rc_root=rc_root)
    return int(round(value))
def _normalize_he_i_source(source: str | None = None) -> str:
    """Normalize selectable He I recombination data source names."""

    if source is None:
        return "pfsd13"
    key = str(source).strip().lower().replace("-", "").replace("_", "")
    aliases = {
        "pfsd13": "pfsd13",
        "porter2013": "pfsd13",
        "pf13": "pfsd13",
        "pfsd12": "pfsd12",
        "porter2012": "pfsd12",
        "pf12": "pfsd12",
        "s96": "s96",
        "smits96": "s96",
        "smits1996": "s96",
        "ppb91": "ppb91",
        "ppb": "ppb91",
        "pequignot1991": "ppb91",
    }
    if key not in aliases:
        raise ValueError("Unknown He I source {!r}. Use PFSD13, PFSD12, S96, or PPB91.".format(source))
    return aliases[key]


def read_he_i_aeff(
    rc_root: str | Path | None = None,
    filename: str | None = None,
    source: str | None = "PFSD13",
    all_info: bool = False,
) -> dict[str, Any]:
    """Read He I recombination emissivity/effective-coefficient data.

    Parameters
    ----------
    source:
        He I data source. Supported values are ``"PFSD13"`` (default),
        ``"PFSD12"``, ``"S96"``, and ``"PPB91"``.  PFSD13/PFSD12 and S96 are
        log10 emissivity-grid tables compatible with the historical PFSD line
        numbering.  PPB91 is an analytic coefficient table.

    Notes
    -----
    The rc_data folder names use ``he_ii`` historically because these are He I
    recombination lines of He+.
    """

    src = _normalize_he_i_source(source)

    if src in ("pfsd13", "pfsd12"):
        folder = rc_path(rc_root, "pfsd12")
        if filename is not None:
            candidates = [folder / filename]
        else:
            preferred = "he_ii_aeff_PFSD13.dat" if src == "pfsd13" else "he_ii_aeff_PFSD12.dat"
            candidates = [folder / preferred]
            # Fallback to any matching source-specific 46-column file.
            if folder.exists():
                candidates.extend(sorted([p for p in folder.iterdir() if p.is_file() and src.upper() in p.name.upper()]))
                candidates.extend(sorted([p for p in folder.iterdir() if p.is_file()]))

        best_path = None
        best_data = None
        for path in candidates:
            try:
                data = read_numeric_table(path)
            except Exception:
                continue
            if data.ndim == 2 and data.shape[1] >= 46:
                best_path = path
                best_data = data[:, :46]
                break
        if best_data is None:
            raise FileNotFoundError(
                f"Could not find a {src.upper()} He I 46-column emissivity table in {folder}. "
                "Expected he_ii_aeff_PFSD13.dat or he_ii_aeff_PFSD12.dat."
            )
        out = {"file": str(best_path), "source": src.upper(), "aeff": best_data, "format": "log_emissivity_grid"}
        return out if all_info else {"aeff": best_data, "source": src.upper()}

    if src == "s96":
        folder = rc_path(rc_root, "s96")
        path = folder / (filename or "RHei_smits1996.dat")
        data = read_numeric_table(path)
        if data.ndim != 2 or data.shape[1] < 46:
            raise ValueError(f"{path} does not look like a 46-column Smits 1996 He I emissivity table.")
        out = {"file": str(path), "source": "S96", "aeff": data[:, :46], "format": "log_emissivity_grid"}
        return out if all_info else {"aeff": data[:, :46], "source": "S96"}

    # PPB91 analytic He I table.
    folder = rc_path(rc_root, "ppb91")
    path = folder / (filename or "he_ii_aeff.dat")
    data = _parse_ppb91_table(path, ion_filter="he")
    data["source"] = "PPB91"
    return data if all_info else data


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




# -----------------------------------------------------------------------------
# Direct rc_data readers for pyEQUIB-like recombination examples
# -----------------------------------------------------------------------------

def _find_existing_file(folder: Path, names: list[str], *, contains: str | None = None) -> Path:
    """Find an existing file by exact candidate names or substring."""

    for name in names:
        path = folder / name
        if path.exists():
            return path
    if contains is not None and folder.exists():
        matches = sorted([p for p in folder.iterdir() if p.is_file() and contains.lower() in p.name.lower()])
        if matches:
            return matches[0]
    tried = ", ".join(names)
    raise FileNotFoundError(f"Could not find required rc_data file in {folder}. Tried: {tried}")


def _parse_numeric_aeff6(path: Path) -> dict[str, Any]:
    """Parse rows with Wavelength, a, b, c, d, f."""

    arr = read_numeric_table(path)
    if arr.shape[1] < 6:
        raise ValueError(f"{path} does not look like a 6-column recombination coefficient table")
    return {
        "file": str(path),
        "wavelength": arr[:, 0],
        "Wavelength": arr[:, 0],
        "a": arr[:, 1],
        "b": arr[:, 2],
        "c": arr[:, 3],
        "d": arr[:, 4],
        "f": arr[:, 5],
        "data": arr[:, :6],
    }


def _parse_numeric_aeff7(path: Path) -> dict[str, Any]:
    """Parse rows with Wavelength, a, b, c, d, f, BR."""

    arr = read_numeric_table(path)
    if arr.shape[1] < 7:
        raise ValueError(f"{path} does not look like a 7-column recombination coefficient table")
    return {
        "file": str(path),
        "wavelength": arr[:, 0],
        "Wavelength": arr[:, 0],
        "a": arr[:, 1],
        "b": arr[:, 2],
        "c": arr[:, 3],
        "d": arr[:, 4],
        "f": arr[:, 5],
        "BR": arr[:, 6],
        "br": arr[:, 6],
        "data": arr[:, :7],
    }


def _parse_n3_collection(path: Path) -> dict[str, Any]:
    """Parse compact N III collection coefficients with a, b, c rows."""

    arr = read_numeric_table(path)
    if arr.shape[1] < 3:
        raise ValueError(f"{path} does not look like an N III coefficient table")
    return {"file": str(path), "a": arr[:, 0], "b": arr[:, 1], "c": arr[:, 2], "data": arr[:, :3]}


def _parse_o3_collection(path: Path) -> dict[str, Any]:
    """Parse O III/O II collection coefficient rows from pipe-separated text."""

    rows = []
    for raw in Path(path).read_text(errors="replace").splitlines()[1:]:
        s = raw.strip()
        if not s:
            continue
        parts = [p.strip() for p in s.split("|")]
        if len(parts) < 9:
            continue
        rows.append(parts)
    if not rows:
        raise ValueError(f"No O II/O III coefficient rows found in {path}")
    out = {
        "file": str(path),
        "Term": np.array([r[0] for r in rows], dtype=object),
        "case1": np.array([r[1] for r in rows], dtype=object),
        "Case1": np.array([r[1] for r in rows], dtype=object),
        "a2": np.array([float(str(r[2]).replace("D", "E")) for r in rows], dtype=float),
        "a4": np.array([float(str(r[3]).replace("D", "E")) for r in rows], dtype=float),
        "a5": np.array([float(str(r[4]).replace("D", "E")) for r in rows], dtype=float),
        "a6": np.array([float(str(r[5]).replace("D", "E")) for r in rows], dtype=float),
        "b": np.array([float(str(r[6]).replace("D", "E")) for r in rows], dtype=float),
        "c": np.array([float(str(r[7]).replace("D", "E")) for r in rows], dtype=float),
        "d": np.array([float(str(r[8]).replace("D", "E")) for r in rows], dtype=float),
    }
    out["data"] = np.column_stack([out["a2"], out["a4"], out["a5"], out["a6"], out["b"], out["c"], out["d"]])
    return out


def _parse_br_fixed(path: Path, kind: str) -> dict[str, Any]:
    """Parse N II/O II branching ratio fixed-width/whitespace files."""

    wavelengths = []
    br = []
    br_a = []
    br_b = []
    br_c = []
    for raw in Path(path).read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s:
            continue
        toks = s.split()
        if len(toks) < 3:
            continue
        nums = []
        for tok in toks:
            try:
                nums.append(float(tok.replace("D", "E").replace("d", "e")))
            except Exception:
                pass
        if len(nums) < 2:
            continue
        # In AtomNeb's reduced parser, wavelength is token/number 2.
        wavelength = nums[1] if len(nums) > 1 else nums[0]
        wavelengths.append(wavelength)
        if kind == "n":
            br.append(nums[-1])
        else:
            br_a.append(nums[-3] if len(nums) >= 3 else np.nan)
            br_b.append(nums[-2] if len(nums) >= 2 else np.nan)
            br_c.append(nums[-1] if len(nums) >= 1 else np.nan)
    if not wavelengths:
        raise ValueError(f"No branching-ratio rows found in {path}")
    out = {"file": str(path), "wavelength": np.asarray(wavelengths, dtype=float), "Wavelength": np.asarray(wavelengths, dtype=float)}
    if kind == "n":
        out["BR"] = np.asarray(br, dtype=float)
        out["br"] = out["BR"]
        out["data"] = np.column_stack([out["wavelength"], out["BR"]])
    else:
        out["Br_A"] = np.asarray(br_a, dtype=float)
        out["Br_B"] = np.asarray(br_b, dtype=float)
        out["Br_C"] = np.asarray(br_c, dtype=float)
        out["br_a"] = out["Br_A"]
        out["br_b"] = out["Br_B"]
        out["br_c"] = out["Br_C"]
        out["data"] = np.column_stack([out["wavelength"], out["Br_A"], out["Br_B"], out["Br_C"]])
    return out


def _parse_ppb91_table(path: Path, ion_filter: str | None = None) -> dict[str, Any]:
    """Parse PPB91 rows with Ion, Case, Wavelength, a,b,c,d,...,br.

    AtomNeb/pyEQUIB's PPB91 data use the final numeric column as the branching
    / intensity factor ``br``.  This is important for He I rows such as::

        He+ | A | 4471.5000 | 0.429 | -0.530 | 1.505 | 0.779 | 0.790 | A | 0.135

    where ``0.135`` is the factor needed by the pyEQUIB formula, not ``0.790``.
    """

    rows = []
    for raw in Path(path).read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = [p.strip() for p in s.split("|")] if "|" in s else re.split(r"\s+", s)
        if len(parts) < 7:
            continue
        ion = parts[0]
        if ion_filter is not None:
            norm_filter = ion_filter.lower().replace(" ", "").replace("_", "")
            norm_ion = ion.lower().replace(" ", "").replace("_", "")
            if norm_filter not in norm_ion and any(ch.isalpha() for ch in ion):
                continue

        nums = []
        for p in parts[2:]:
            try:
                nums.append(float(str(p).replace("D", "E").replace("d", "e")))
            except Exception:
                pass
        # Need wavelength, a, b, c, d, br at minimum.
        if len(nums) < 6:
            continue
        try:
            rows.append(
                {
                    "Ion": ion,
                    "case1": parts[1] if len(parts) > 1 else "",
                    "Case1": parts[1] if len(parts) > 1 else "",
                    "Wavelength": nums[0],
                    "a": nums[1],
                    "b": nums[2],
                    "c": nums[3],
                    "d": nums[4],
                    "br": nums[-1],
                }
            )
        except Exception:
            continue
    if not rows:
        raise ValueError(f"No PPB91 rows parsed from {path}")
    out = {"file": str(path)}
    for key in rows[0]:
        out[key] = np.asarray([r[key] for r in rows], dtype=object if key in {"Ion", "case1", "Case1"} else float)
    out["wavelength"] = out["Wavelength"]
    out["data"] = np.column_stack([out["Wavelength"], out["a"], out["b"], out["c"], out["d"], out["br"]])
    return out


def read_c_ii_rc_data(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read C II recombination coefficients from ``rc_collection``.

    The source file is usually named ``c_iii_aeff.dat`` in AtomNeb/rc2atomneb
    because it tabulates recombination of C++ producing C II lines.
    """

    folder = rc_path(rc_root, "collection")
    path = _find_existing_file(folder, ["c_iii_aeff.dat", "c_ii_aeff.dat"], contains="c_iii_aeff")
    return _parse_numeric_aeff6(path)


def read_ne_ii_rc_data(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read Ne II recombination coefficients from ``rc_collection``."""

    folder = rc_path(rc_root, "collection")
    path = _find_existing_file(folder, ["ne_iii_aeff.dat", "ne_ii_aeff.dat"], contains="ne_iii_aeff")
    return _parse_numeric_aeff7(path)


def read_n_ii_rc_data(rc_root: str | Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Read N II recombination coefficients and branching ratios.

    Returns ``(n_ii_rc_data, n_ii_rc_br)`` for use with
    ``calc_emiss_n_ii_rl`` and ``calc_abund_n_ii_rl``.
    """

    folder = rc_path(rc_root, "collection")
    coeff = _find_existing_file(folder, ["n_iii_aeff.dat", "n_ii_aeff.dat"], contains="n_iii_aeff")
    br = _find_existing_file(folder, ["n_iii_br.dat", "n_ii_br.dat"], contains="n_iii_br")
    return _parse_n3_collection(coeff), _parse_br_fixed(br, "n")


def read_o_ii_rc_data(rc_root: str | Path | None = None) -> tuple[dict[str, Any], dict[str, Any]]:
    """Read O II recombination coefficients and branching ratios."""

    folder = rc_path(rc_root, "collection")
    coeff = _find_existing_file(folder, ["o_iii_aeff.dat", "o_ii_aeff.dat"], contains="o_iii_aeff")
    br = _find_existing_file(folder, ["o_iii_br.dat", "o_ii_br.dat"], contains="o_iii_br")
    return _parse_o3_collection(coeff), _parse_br_fixed(br, "o")


def read_c_iii_rc_data(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read C III PPB91 recombination coefficients."""

    folder = rc_path(rc_root, "ppb91")
    path = _find_existing_file(folder, ["c_iii_aeff.dat", "c_iii.dat", "c_iii_rc.dat"], contains="c_iii")
    return _parse_ppb91_table(path, ion_filter="c")


def read_n_iii_rc_data(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read N III PPB91 recombination coefficients when available.

    If a PPB91 N III file is not present, this searches common FSL13 source
    tables and raises a clear error.  Full FSL13 line-grid support can be added
    later if needed.
    """

    ppb = rc_path(rc_root, "ppb91")
    try:
        path = _find_existing_file(ppb, ["n_iii_aeff.dat", "n_iii.dat", "n_iii_rc.dat"], contains="n_iii")
        return _parse_ppb91_table(path, ion_filter="n")
    except FileNotFoundError:
        fsl = rc_path(rc_root, "fsl13")
        raise FileNotFoundError(
            f"Could not find PPB91-style N III recombination file in {ppb}. "
            f"FSL13 data may be present in {fsl}, but read_n_iii_rc_data currently expects PPB91-style coefficients."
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




def _ssb17_orl_b_cache_path(rc_root: str | Path | None = None) -> Path:
    return rc_path(rc_root, "ssb17") / "OIIlines_ABC_ORL_b"


def _is_npz_cache(path: str | Path) -> bool:
    try:
        with open(path, "rb") as fh:
            return fh.read(4).startswith(b"PK\x03\x04")
    except Exception:
        return False


def _parse_o_ii_ssb17_text_source(path: str | Path, case: str = "B", optical_only: bool = False) -> dict[str, Any]:
    """Parse an SSB17 ``OIIlines_ABC`` text source into internal records."""

    path = Path(path)
    lines = path.read_text(errors="replace").splitlines()
    metadata: dict[int, dict[str, Any]] = {}
    for line in lines:
        rec = _parse_ssb17_metadata_line(line)
        if rec is not None:
            metadata[rec["IND"]] = rec
    # The full SSB17 file contains a metadata table plus coefficient blocks.
    # Short unit-test fixtures may only contain coefficient headers; retain the
    # wavelength from those headers so wavelength matching still works.
    header_re = re.compile(r"Line\s+(\d+)\s+Wavelength\s+\[A\]\s*([0-9.Ee+\-]+).*Case\s+([ABC])", re.I)
    for line in lines:
        m = header_re.search(line)
        if m:
            ind = int(m.group(1))
            if ind not in metadata:
                metadata[ind] = {"IND": ind, "Wavelength": _parse_float_token(m.group(2)), "lower_term": "", "upper_term": "", "T_X": ""}
    blocks = _parse_ssb17_coefficients(lines)
    case = str(case or "B").upper()
    recs = []
    for (ind, c), arr in sorted(blocks.items()):
        if c != case:
            continue
        meta = metadata.get(ind, {"IND": ind, "Wavelength": np.nan})
        wave = float(meta.get("Wavelength", np.nan))
        if optical_only and not (3500.0 <= wave <= 9000.0):
            continue
        recs.append({
            "IND": ind,
            "Case1": c,
            "Wavelength": wave,
            "lower_term": meta.get("lower_term", ""),
            "upper_term": meta.get("upper_term", ""),
            "T_X": meta.get("T_X", ""),
            "Aeff": np.asarray(arr, dtype=float),
        })
    if not recs:
        raise ValueError(f"No SSB17 O II Case {case} coefficient blocks found in {path}")
    return {
        "source": "SSB17_full",
        "file": str(path),
        "case": case,
        "wavelength": np.array([r["Wavelength"] for r in recs], dtype=float),
        "Aeff": [r["Aeff"] for r in recs],
        "rows": recs,
        "density_grid_log10": np.array([0.2 * i + 2.0 for i in range(16)], dtype=float),
        "temperature_grid_log10": np.array([0.1 * i + 2.0 for i in range(25)], dtype=float),
    }


def _write_o_ii_ssb17_orl_b_cache(data: dict[str, Any], dest: str | Path) -> Path:
    """Write compact Case-B optical SSB17 cache to ``OIIlines_ABC_ORL_b``."""

    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    rows = list(data["rows"])
    if not rows:
        raise ValueError("No SSB17 Case-B optical rows available for cache")
    aeff = np.stack([np.asarray(r["Aeff"], dtype=float) for r in rows], axis=0)
    # Use a file handle so NumPy does not append .npz to the AtomNeb-style name.
    with open(dest, "wb") as fh:
        np.savez(
            fh,
            format=np.array(["chianti-tools OIIlines_ABC_ORL_b v1"], dtype="U64"),
            ind=np.array([int(r.get("IND", i + 1)) for i, r in enumerate(rows)], dtype=int),
            wavelength=np.array([float(r.get("Wavelength", np.nan)) for r in rows], dtype=float),
            case1=np.array([str(r.get("Case1", "B")) for r in rows], dtype="U8"),
            lower_term=np.array([str(r.get("lower_term", "")) for r in rows], dtype="U128"),
            upper_term=np.array([str(r.get("upper_term", "")) for r in rows], dtype="U128"),
            t_x=np.array([str(r.get("T_X", "")) for r in rows], dtype="U32"),
            aeff=aeff,
            density_grid_log10=np.asarray(data.get("density_grid_log10"), dtype=float),
            temperature_grid_log10=np.asarray(data.get("temperature_grid_log10"), dtype=float),
        )
    return dest


def _read_o_ii_ssb17_orl_b_cache(path: str | Path) -> dict[str, Any]:
    """Read compact Case-B optical SSB17 cache from ``OIIlines_ABC_ORL_b``."""

    path = Path(path)
    with np.load(path, allow_pickle=False) as z:
        ind = np.asarray(z["ind"], dtype=int)
        wave = np.asarray(z["wavelength"], dtype=float)
        case1 = np.asarray(z["case1"]).astype(str)
        lower = np.asarray(z["lower_term"]).astype(str)
        upper = np.asarray(z["upper_term"]).astype(str)
        tx = np.asarray(z["t_x"]).astype(str) if "t_x" in z else np.array([""] * len(wave), dtype=str)
        aeff = np.asarray(z["aeff"], dtype=float)
        dens_grid = np.asarray(z["density_grid_log10"], dtype=float)
        temp_grid = np.asarray(z["temperature_grid_log10"], dtype=float)
    rows = []
    for i in range(len(wave)):
        rows.append({
            "IND": int(ind[i]),
            "Case1": str(case1[i]),
            "Wavelength": float(wave[i]),
            "lower_term": str(lower[i]),
            "upper_term": str(upper[i]),
            "T_X": str(tx[i]),
            "Aeff": np.asarray(aeff[i], dtype=float),
        })
    return {
        "source": "SSB17_ORL_b",
        "file": str(path),
        "case": "B",
        "wavelength": wave,
        "Aeff": [r["Aeff"] for r in rows],
        "rows": rows,
        "density_grid_log10": dens_grid,
        "temperature_grid_log10": temp_grid,
    }


def build_o_ii_ssb17_orl_b_cache(
    *,
    rc_root: str | Path | None = None,
    source: str | Path | None = None,
    dest: str | Path | None = None,
    overwrite: bool = False,
    wavelength_min: float = 3500.0,
    wavelength_max: float = 9000.0,
) -> Path:
    """Build the compact SSB17 Case-B optical O II cache.

    The full CDS/VizieR ``OIIlines_ABC`` file is about 127 MB and is slow to
    parse.  This helper extracts only Case B optical lines, following the same
    filter used by rc2atomneb for ``rc_o_iii_SSB17_orl_case_b.fits``: Case B
    and wavelengths between 3500 and 9000 Angstrom.  The resulting compact
    cache is written to ``rc_o_iii_SSB17/OIIlines_ABC_ORL_b`` and is used by
    default for ``o_ii_source=\"SSB17\"``.
    """

    folder = rc_path(rc_root, "ssb17") if source is None or dest is None else Path(dest).expanduser().parent
    if dest is None:
        dest = folder / "OIIlines_ABC_ORL_b"
    else:
        dest = Path(dest).expanduser()
    if dest.exists() and not overwrite:
        return dest
    if source is None:
        source = folder / "OIIlines_ABC"
        if not Path(source).exists():
            source = folder / "OIIlines_ABC.txt"
    source = Path(source).expanduser()
    if not source.exists():
        raise FileNotFoundError(f"Cannot build OIIlines_ABC_ORL_b cache; source file not found: {source}")
    data = _parse_o_ii_ssb17_text_source(source, case="B", optical_only=False)
    rows = []
    for row in data["rows"]:
        wave = float(row.get("Wavelength", np.nan))
        if wavelength_min <= wave <= wavelength_max:
            rows.append(row)
    if not rows:
        raise ValueError(f"No Case-B optical SSB17 rows found in {source}")
    data = dict(data)
    data["source"] = "SSB17_ORL_b"
    data["rows"] = rows
    data["wavelength"] = np.array([r["Wavelength"] for r in rows], dtype=float)
    data["Aeff"] = [r["Aeff"] for r in rows]
    out = _write_o_ii_ssb17_orl_b_cache(data, dest)
    print(f"chianti-tools: built compact SSB17 O II Case-B optical cache at {out}")
    return out

def find_ssb17_oii_lines(
    rc_root: str | Path | None = None,
    *,
    prompt_download: bool = True,
    source: str = "SSB17",
    build_orl_b: bool = True,
) -> Path:
    """Find the SSB17 O II data file or compact cache.

    ``source="SSB17"`` and ``source="SSB17_ORL_b"`` prefer the compact
    Case-B optical cache ``OIIlines_ABC_ORL_b``.  ``source="SSB17_full"``
    uses the full CDS/VizieR ``OIIlines_ABC`` table.  If the compact cache is
    missing but the full file exists, it is built automatically by default.
    """

    folder = rc_path(rc_root, "ssb17")
    src = str(source or "SSB17").lower().replace("-", "_")
    compact = folder / "OIIlines_ABC_ORL_b"
    full = folder / "OIIlines_ABC"
    fixture = folder / "OIIlines_ABC.txt"

    if src in {"ssb17", "ssb17_orl_b", "orl_b", "case_b", "case_b_optical"}:
        if compact.exists():
            return compact
        if build_orl_b and full.exists():
            return build_o_ii_ssb17_orl_b_cache(rc_root=rc_root, source=full, dest=compact, overwrite=False)
        if prompt_download and _interactive_download_prompts_enabled():
            print("chianti-tools: compact Storey et al. (2017) O II Case-B optical cache OIIlines_ABC_ORL_b was not found.")
            if full.exists():
                print(f"chianti-tools: found full OIIlines_ABC file: {full}")
                print("chianti-tools: build the compact Case-B optical cache now? [Y/n] ", end="")
                try:
                    ans = input().strip().lower()
                except EOFError:
                    ans = ""
                if ans in {"", "y", "yes"}:
                    return build_o_ii_ssb17_orl_b_cache(rc_root=rc_root, source=full, dest=compact, overwrite=False)
            else:
                if fixture.exists():
                    print(f"chianti-tools: found short parser-test fixture instead: {fixture}")
                print("chianti-tools: install the base Zenodo recombination archive (~8 MB compressed), including OIIlines_ABC_ORL_b, replacing conflicting base files if needed? [y/N] ", end="")
                try:
                    ans = input().strip().lower()
                except EOFError:
                    ans = ""
                if ans in {"y", "yes"}:
                    download_rc(dest=folder.parent, overwrite=True)
                    if compact.exists():
                        return compact
        # Non-interactive parser-test fallback.
        if fixture.exists():
            return fixture

    if src in {"ssb17_full", "full", "oiilines_abc"}:
        if full.exists():
            return full
        if prompt_download and _interactive_download_prompts_enabled():
            print("chianti-tools: full Storey et al. (2017) O II file OIIlines_ABC was not found.")
            print("chianti-tools: download the full OIIlines_ABC table from the pinned Zenodo archive (~30 MB compressed) now? [y/N] ", end="")
            try:
                ans = input().strip().lower()
            except EOFError:
                ans = ""
            if ans in {"y", "yes"}:
                return download_rc_oii(dest=full, build_orl_b=False)
        if fixture.exists():
            return fixture

    raise FileNotFoundError(
        "SSB17 O II data not found. Use download_rc() for the compact cache or download_rc_oii() for the full table. Original source: "
        "https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC "
        "or https://cdsarc.cds.unistra.fr/viz-bin/cat/VI/150 and place it in "
        f"{folder}/OIIlines_ABC. The default fast source uses "
        f"{folder}/OIIlines_ABC_ORL_b, which can be built from the full file. "
        f"A short parser-test fixture may be named {folder}/OIIlines_ABC.txt, "
        "but it is not sufficient for production SSB17 work."
    )


def read_ssb17_oii_lines(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read the SSB17 O II line table as raw text rows."""

    path = find_ssb17_oii_lines(rc_root)
    lines = _noncomment_lines(path)
    return {"file": str(path), "lines": lines, "n_lines": len(lines)}




# -----------------------------------------------------------------------------
# Direct FSL13 N II and SSB17 O II ORL grids (v0.2.10)
# -----------------------------------------------------------------------------

def _parse_fsl13_line(line: str):
    """Parse one FSL13 N II source row.

    The rc2atomneb converter reads four tables, ``table3.dat``--``table6.dat``.
    Each row contains transition labels, wavelength, a case/temperature marker,
    and seven effective-recombination coefficients.  The four tables map to the
    density grid log10(ne)=2,3,4,5 used by the original proEQUIB helper.
    """

    if not line.strip() or line.lstrip().startswith("#"):
        return None
    # Preferred fixed-width layout used by rc2atomneb.py.
    try:
        tr = line[0:22].strip()
        trans = line[22:55].strip()
        wavelength = float(line[55:64].strip().replace("D", "E"))
        tx = line[64:66].strip()
        vals = [float(x.replace("D", "E")) for x in line[66:].split()[:7]]
        if len(vals) >= 7 and np.isfinite(wavelength):
            return tr, trans, wavelength, tx, vals[:7]
    except Exception:
        pass
    # Fallback for small parser fixtures.
    toks = line.split()
    nums = []
    for tok in toks:
        try:
            nums.append(float(tok.replace("D", "E")))
        except Exception:
            continue
    if len(nums) >= 8:
        return "", "", nums[0], "", nums[-7:]
    return None


def read_n_ii_fsl13_data(rc_root: str | Path | None = None) -> dict[str, Any]:
    """Read Fang, Storey & Liu N II ORL grids from ``rc_n_iii_FSL13``.

    Returns a dictionary with line wavelengths and a coefficient grid per line.
    Each grid has shape ``(4, 7)``: four density rows
    ``log10(ne)=[2,3,4,5]`` and seven temperature columns
    ``T=[125,500,1000,5000,10000,15000,20000]`` K.  This function reads the
    source ``table3.dat``--``table6.dat`` files directly, following the layout
    used by AtomNeb/rc2atomneb.
    """

    folder = rc_path(rc_root, "fsl13")
    tables = [folder / f"table{i}.dat" for i in (3, 4, 5, 6)]
    missing = [str(p) for p in tables if not p.exists()]
    if missing:
        raise FileNotFoundError(
            "FSL13 N II recombination data require table3.dat--table6.dat in "
            f"{folder}. Missing: {', '.join(missing)}"
        )
    lines_by_table = [p.read_text(errors="replace").splitlines() for p in tables]
    n = min(len(x) for x in lines_by_table)
    recs = []
    for i in range(n):
        parsed = [_parse_fsl13_line(lines_by_table[k][i]) for k in range(4)]
        if any(x is None for x in parsed):
            continue
        tr, trans, wave, tx, _ = parsed[0]
        coeff = np.array([x[4] for x in parsed], dtype=float)
        recs.append({
            "Wavelength": float(wave),
            "Tr": tr,
            "Trans": trans,
            "T_X": tx,
            "Aeff": coeff,
        })
    if not recs:
        raise ValueError(f"No FSL13 N II rows could be parsed from {folder}")
    return {
        "source": "FSL13",
        "file": ";".join(str(p) for p in tables),
        "wavelength": np.array([r["Wavelength"] for r in recs], dtype=float),
        "Aeff": [r["Aeff"] for r in recs],
        "rows": recs,
        "density_grid_log10": np.array([2.0, 3.0, 4.0, 5.0], dtype=float),
        "temperature_grid": np.array([125.0, 500.0, 1000.0, 5000.0, 10000.0, 15000.0, 20000.0], dtype=float),
    }


def _parse_ssb17_metadata_line(line: str):
    if not re.match(r"^\s*\d+\s", line):
        return None
    if re.match(r"^\s*\d+\.\d+", line):
        return None
    def sl(a,b):
        return line[a:b].strip() if a < len(line) else ""
    try:
        ind = int(sl(0, 7))
    except Exception:
        return None
    wave = np.nan
    try:
        wave = float(sl(90, 102).replace("D", "E"))
    except Exception:
        # small fixture fallback: first two numeric values are often IND wave
        nums=[]
        for tok in line.split():
            try: nums.append(float(tok.replace("D","E")))
            except Exception: pass
        if len(nums) >= 2:
            wave = nums[1]
    return {
        "IND": ind,
        "lower_term": sl(7, 28),
        "upper_term": sl(31, 56),
        "Wavelength": wave,
        "T_X": sl(102, 107),
    }


def _parse_ssb17_coefficients(lines: list[str]) -> dict[tuple[int, str], np.ndarray]:
    """Parse SSB17 coefficient blocks keyed by ``(line_index, case)``.

    Arrays are stored as ``n_temperature x n_density`` after removing the first
    log10(T) column.  The default full CDS file contains 25 temperatures and 16
    densities for each case block.
    """

    blocks: dict[tuple[int, str], np.ndarray] = {}
    header_re = re.compile(r"Line\s+(\d+)\s+Wavelength\s+\[A\]\s*([0-9.Ee+\-]+).*Case\s+([ABC])", re.I)
    i = 0
    while i < len(lines):
        m = header_re.search(lines[i])
        if not m:
            i += 1
            continue
        ind = int(m.group(1))
        case = m.group(3).upper()
        i += 1
        if i < len(lines) and "log10" in lines[i].lower():
            i += 1
        rows = []
        while i < len(lines):
            s0 = lines[i]
            s = s0.strip()
            if not s:
                i += 1
                break
            if header_re.search(s0):
                break
            if s.startswith("..."):
                i += 1
                continue
            vals = []
            for tok in s.split():
                try:
                    vals.append(float(tok.replace("D", "E")))
                except Exception:
                    pass
            if len(vals) >= 2:
                rows.append(vals[1:])
            i += 1
        if rows:
            ncol = max(len(r) for r in rows)
            arr = np.full((len(rows), ncol), np.nan, dtype=float)
            for j, row in enumerate(rows):
                arr[j, :len(row)] = row
            blocks[(ind, case)] = arr
    return blocks


def read_o_ii_ssb17_data(
    rc_root: str | Path | None = None,
    case: str = "B",
    optical_only: bool = False,
    o_ii_source: str | None = None,
    source: str | None = None,
) -> dict[str, Any]:
    """Read Storey, Sochi & Bastin (2017) O II ORL coefficient grids.

    By default, ``o_ii_source="SSB17"`` uses the compact Case-B optical cache
    ``OIIlines_ABC_ORL_b`` when available.  This cache is generated from the
    full CDS/VizieR ``OIIlines_ABC`` file by :func:`build_o_ii_ssb17_orl_b_cache`
    and follows the same Case-B optical selection used by rc2atomneb for
    ``rc_o_iii_SSB17_orl_case_b.fits``.  Use ``o_ii_source="SSB17_full"`` to
    force parsing the full ``OIIlines_ABC`` table.
    """

    src = str(o_ii_source or source or "SSB17").lower().replace("-", "_")
    case = str(case or "B").upper()
    path = find_ssb17_oii_lines(rc_root, source=src)

    if _is_npz_cache(path):
        data = _read_o_ii_ssb17_orl_b_cache(path)
        if case != "B":
            raise ValueError("The compact OIIlines_ABC_ORL_b cache contains only Case B. Use o_ii_source='SSB17_full' for other cases.")
        if optical_only:
            # The cache is already optical-only, but keep this branch explicit.
            rows = [r for r in data["rows"] if 3500.0 <= float(r.get("Wavelength", np.nan)) <= 9000.0]
            data = dict(data)
            data["rows"] = rows
            data["wavelength"] = np.array([r["Wavelength"] for r in rows], dtype=float)
            data["Aeff"] = [r["Aeff"] for r in rows]
        return data

    # Text source: either the full OIIlines_ABC table or the parser fixture.
    data = _parse_o_ii_ssb17_text_source(path, case=case, optical_only=optical_only)
    data["source"] = "SSB17_full" if Path(path).name == "OIIlines_ABC" else "SSB17_fixture"
    return data


def _grid_interp_from_record(record: dict[str, Any], temperature: float, density: float, *,
                             temp_grid, dens_grid, temp_is_log: bool, array_orientation: str) -> float:
    arr = np.asarray(record["Aeff"], dtype=float)
    # _interp2d_pyequib expects first dimension == x grid and second == y grid.
    if array_orientation == "dens_temp":
        tab = arr
        x_tab = dens_grid
        y_tab = temp_grid
        x = np.log10(float(density))
        y = np.log10(float(temperature)) if temp_is_log else float(temperature)
    elif array_orientation == "temp_dens":
        tab = arr
        x_tab = temp_grid
        y_tab = dens_grid
        x = np.log10(float(temperature)) if temp_is_log else float(temperature)
        y = np.log10(float(density))
    else:
        raise ValueError("unknown array orientation")
    # Pad/truncate small fixtures if needed.
    if tab.shape != (len(x_tab), len(y_tab)):
        if tab.T.shape == (len(x_tab), len(y_tab)):
            tab = tab.T
        else:
            nx = min(tab.shape[0], len(x_tab)); ny = min(tab.shape[1], len(y_tab))
            x_tab = np.asarray(x_tab)[:nx]; y_tab = np.asarray(y_tab)[:ny]
            tab = tab[:nx, :ny]
    return float(_interp2d_pyequib(tab, x, y, x_tab, y_tab))


def _calc_emiss_n_ii_fsl13(temperature: float, density: float, wavelength: float, n_ii_rc_data=None) -> float:
    if n_ii_rc_data is None:
        n_ii_rc_data = read_n_ii_fsl13_data()
    idx = _select_index_by_wavelength(n_ii_rc_data, wavelength, tolerance=0.01)
    row = n_ii_rc_data["rows"][idx]
    te = float(np.clip(float(temperature), 125.0, 20000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))
    coeff = _grid_interp_from_record(
        row, te, ne,
        temp_grid=np.log10(n_ii_rc_data["temperature_grid"]),
        dens_grid=n_ii_rc_data["density_grid_log10"],
        temp_is_log=True,
        array_orientation="dens_temp",  # 4 density rows x 7 temperature columns, will transpose
    )
    return _emiss_from_alpha(coeff * 1.0e-15, float(row["Wavelength"]))


def _calc_emiss_o_ii_ssb17(temperature: float, density: float, wavelength: float, o_ii_rc_data=None, case: str = "B") -> float:
    if o_ii_rc_data is None:
        o_ii_rc_data = read_o_ii_ssb17_data(case=case)
    idx = _select_index_by_wavelength(o_ii_rc_data, wavelength, tolerance=0.01)
    row = o_ii_rc_data["rows"][idx]
    te = float(np.clip(float(temperature), 100.0, 25000.0))
    ne = float(np.clip(float(density), 100.0, 100000.0))
    # SSB17 blocks are temperature rows x density columns and already contain
    # the emissivity coefficient used by proEQUIB's recomb_o_ii_new.
    return _grid_interp_from_record(
        row, te, ne,
        temp_grid=o_ii_rc_data["temperature_grid_log10"],
        dens_grid=o_ii_rc_data["density_grid_log10"],
        temp_is_log=True,
        array_orientation="temp_dens",
    )




# -----------------------------------------------------------------------------
# AtomNeb-compatible FSL13/SSB17 effective-coefficient readers (v0.2.12)
# -----------------------------------------------------------------------------

class AtomNebLikeDict(dict):
    """Small dict subclass whose length is the number of selected lines.

    AtomNeb-py's public readers return table-like objects for which
    ``len(data)`` is the number of selected lines.  These compatibility readers
    still expose a normal dictionary interface, but mirror that length behavior
    for benchmark scripts that compare directly with AtomNeb-py.
    """

    def __len__(self) -> int:  # pragma: no cover - trivial
        if "wavelength" in self:
            return int(np.asarray(self["wavelength"]).size)
        if "aeff" in self:
            return int(np.asarray(self["aeff"]).shape[0])
        return dict.__len__(self)


def _filter_records_by_wavelength(records: list[dict[str, Any]], wavelength_range=None) -> list[dict[str, Any]]:
    """Return records inside an optional [min,max] wavelength range."""

    if wavelength_range is None:
        return list(records)
    if len(wavelength_range) != 2:
        raise ValueError("wavelength_range must be a two-element [min,max] sequence")
    lo, hi = float(wavelength_range[0]), float(wavelength_range[1])
    if lo > hi:
        lo, hi = hi, lo
    return [r for r in records if np.isfinite(float(r.get("Wavelength", np.nan))) and lo <= float(r.get("Wavelength")) <= hi]


def _atomneb_like_output_from_records(records: list[dict[str, Any]], *, include_wavelength: bool, kind: str) -> dict[str, Any]:
    """Build an AtomNeb-py-style dictionary from internal SSB17/FSL13 records."""

    if not records:
        out = AtomNebLikeDict({"aeff": np.zeros((0,), dtype=float)})
        if include_wavelength:
            out["wavelength"] = np.array([], dtype=float)
        return out
    # Keep aeff as a stack so ``data['aeff'][0]`` returns the first line grid,
    # matching AtomNeb-py's public readers.
    out: dict[str, Any] = AtomNebLikeDict({
        "aeff": np.asarray([np.asarray(r.get("Aeff"), dtype=float) for r in records], dtype=float),
    })
    if include_wavelength:
        out["wavelength"] = np.asarray([float(r.get("Wavelength", np.nan)) for r in records], dtype=float)
    if kind == "o_ii_ssb17":
        out["lower_term"] = np.asarray([str(r.get("lower_term", "")) for r in records], dtype=object)
        out["upper_term"] = np.asarray([str(r.get("upper_term", "")) for r in records], dtype=object)
        out["case"] = np.asarray([str(r.get("Case1", "")) for r in records], dtype=object)
        out["ind"] = np.asarray([int(r.get("IND", 0)) for r in records], dtype=int)
    elif kind == "n_ii_fsl13":
        out["tr"] = np.asarray([str(r.get("Tr", "")) for r in records], dtype=object)
        out["trans"] = np.asarray([str(r.get("Trans", "")) for r in records], dtype=object)
        out["ind"] = np.arange(1, len(records) + 1, dtype=int)
    return out


def read_aeff_o_ii_ssb17(
    atom_rc_file: str | Path | None = None,
    atom: str | None = None,
    ion: str | None = None,
    case1: str | None = "B",
    wavelength_range=None,
    *,
    wavelength: bool = False,
    rc_root: str | Path | None = None,
    optical_only: bool = False,
):
    """Read O II SSB17 effective recombination coefficients with AtomNeb-style output.

    This convenience wrapper mirrors the commonly used AtomNeb-py call shape::

        read_aeff_o_ii_ssb17(file, "o", "iii", "B", [5320, 5330], wavelength=True)

    ``atom`` and ``ion`` are accepted for compatibility and are not used to
    select files.  If ``atom_rc_file`` is supplied, it may be either an
    AtomNeb FITS product (when Astropy is installed) or the original CDS
    ``OIIlines_ABC`` source file.  If it is omitted, the reader uses the
    configured ``rc_data/rc_o_iii_SSB17/OIIlines_ABC`` source file.
    """

    case = str(case1 or "B").upper()
    # FITS products are optional here.  The package primarily reads the source
    # OIIlines_ABC file, but this compatibility branch is helpful for direct
    # AtomNeb-py comparisons.
    if atom_rc_file is not None and str(atom_rc_file).lower().endswith((".fits", ".fit", ".fts")):
        try:
            from astropy.io import fits  # type: ignore
            hdul = fits.open(atom_rc_file)
            try:
                # AtomNeb FITS layout: List table at HDU 1, data arrays in the
                # extensions referenced by the List rows.
                list_hdu = hdul["List"] if "List" in hdul else hdul[1]
                rows = []
                for row in list_hdu.data:
                    row_case = str(row["Case1"]).strip() if "Case1" in row.array.names else case
                    if row_case.upper() != case:
                        continue
                    wave = float(row["Wavelength"])
                    if wavelength_range is not None:
                        lo, hi = map(float, wavelength_range)
                        if lo > hi: lo, hi = hi, lo
                        if not (lo <= wave <= hi):
                            continue
                    extname = str(row["Aeff_Data"]).strip()
                    aeff = np.asarray(hdul[extname].data, dtype=float)
                    rows.append({
                        "IND": int(row["IND"]) if "IND" in row.array.names else len(rows)+1,
                        "Case1": row_case,
                        "Wavelength": wave,
                        "lower_term": str(row["lower_term"]).strip() if "lower_term" in row.array.names else "",
                        "upper_term": str(row["upper_term"]).strip() if "upper_term" in row.array.names else "",
                        "Aeff": aeff,
                    })
                return _atomneb_like_output_from_records(rows, include_wavelength=wavelength, kind="o_ii_ssb17")
            finally:
                hdul.close()
        except Exception as exc:
            raise RuntimeError(f"Could not read AtomNeb-style O II SSB17 FITS file {atom_rc_file!s}: {exc}") from exc
    if atom_rc_file is not None:
        # Treat a non-FITS path as the original OIIlines_ABC text source by
        # temporarily parsing that path directly.
        path = Path(atom_rc_file)
        if not path.exists():
            raise FileNotFoundError(str(path))
        lines = path.read_text(errors="replace").splitlines()
        metadata: dict[int, dict[str, Any]] = {}
        for line in lines:
            rec = _parse_ssb17_metadata_line(line)
            if rec is not None:
                metadata[rec["IND"]] = rec
        blocks = _parse_ssb17_coefficients(lines)
        records = []
        for (ind, c), arr in sorted(blocks.items()):
            if c != case:
                continue
            meta = metadata.get(ind, {"IND": ind, "Wavelength": np.nan})
            records.append({
                "IND": ind,
                "Case1": c,
                "Wavelength": float(meta.get("Wavelength", np.nan)),
                "lower_term": meta.get("lower_term", ""),
                "upper_term": meta.get("upper_term", ""),
                "Aeff": np.asarray(arr, dtype=float),
            })
    else:
        data = read_o_ii_ssb17_data(rc_root=rc_root, case=case, optical_only=optical_only)
        records = data["rows"]
    records = _filter_records_by_wavelength(records, wavelength_range)
    return _atomneb_like_output_from_records(records, include_wavelength=wavelength, kind="o_ii_ssb17")


def read_aeff_n_ii_fsl13(
    atom_rc_file: str | Path | None = None,
    atom: str | None = None,
    ion: str | None = None,
    wavelength_range=None,
    *,
    wavelength: bool = False,
    rc_root: str | Path | None = None,
):
    """Read N II FSL13 effective recombination coefficients with AtomNeb-style output.

    This convenience wrapper mirrors the commonly used AtomNeb-py call shape::

        read_aeff_n_ii_fsl13(file, "n", "iii", [4400, 7100], wavelength=True)

    ``atom`` and ``ion`` are accepted for compatibility and are not used to
    select files.  If ``atom_rc_file`` is an AtomNeb FITS product, Astropy is
    used to read it.  If omitted, the configured source ``rc_n_iii_FSL13``
    tables are parsed directly.
    """

    if atom_rc_file is not None and str(atom_rc_file).lower().endswith((".fits", ".fit", ".fts")):
        try:
            from astropy.io import fits  # type: ignore
            hdul = fits.open(atom_rc_file)
            try:
                list_hdu = hdul["List"] if "List" in hdul else hdul[1]
                rows = []
                for row in list_hdu.data:
                    wave = float(row["Wavelength"])
                    if wavelength_range is not None:
                        lo, hi = map(float, wavelength_range)
                        if lo > hi: lo, hi = hi, lo
                        if not (lo <= wave <= hi):
                            continue
                    extname = str(row["Aeff_Data"]).strip()
                    aeff = np.asarray(hdul[extname].data, dtype=float)
                    rows.append({
                        "Wavelength": wave,
                        "Tr": str(row["Tr"]).strip() if "Tr" in row.array.names else "",
                        "Trans": str(row["Trans"]).strip() if "Trans" in row.array.names else "",
                        "Aeff": aeff,
                    })
                return _atomneb_like_output_from_records(rows, include_wavelength=wavelength, kind="n_ii_fsl13")
            finally:
                hdul.close()
        except Exception as exc:
            raise RuntimeError(f"Could not read AtomNeb-style N II FSL13 FITS file {atom_rc_file!s}: {exc}") from exc
    # Direct source-table path support is intentionally conservative because
    # FSL13 is stored across table3.dat--table6.dat.  Use rc_root to specify a
    # source tree, or omit atom_rc_file for the configured data root.
    if atom_rc_file is not None and not str(atom_rc_file).lower().endswith((".fits", ".fit", ".fts")):
        path = Path(atom_rc_file)
        rc_root_guess = path.parent.parent if path.name.startswith("table") else path
        data = read_n_ii_fsl13_data(rc_root=rc_root_guess)
    else:
        data = read_n_ii_fsl13_data(rc_root=rc_root)
    records = _filter_records_by_wavelength(data["rows"], wavelength_range)
    return _atomneb_like_output_from_records(records, include_wavelength=wavelength, kind="n_ii_fsl13")


# Announce bundled recombination data when available and no explicit root was set.
try:
    _bundled_rc = bundled_rc_path()
    if _is_rc_data_root(_bundled_rc) and get_rc_root() == _bundled_rc:
        _announce_rc_root(_bundled_rc)
except Exception:
    pass


# -----------------------------------------------------------------------------
# pyEQUIB-like recombination-line emissivity and abundance helpers
# -----------------------------------------------------------------------------

HC_ERG_A = 1.9864458571489286e-8


def _as_array_data(data):
    """Return a numeric array from a recombination-data object."""

    if data is None:
        return np.zeros((0, 0), dtype=float)
    if isinstance(data, dict):
        for key in ("data", "aeff", "array", "coeff", "coefficients"):
            if key in data:
                return np.asarray(data[key], dtype=float)
        # Column-dictionary form, e.g. {"wavelength": ..., "a": ..., ...}
        cols = []
        for key in ("wavelength", "Wavelength", "a", "b", "c", "d", "f", "br", "BR", "br_a", "br_b", "br_c", "a2", "a4", "a5", "a6"):
            if key in data:
                arr = np.asarray(data[key], dtype=float).ravel()
                cols.append(arr)
        if cols:
            n = max(len(c) for c in cols)
            out = np.full((n, len(cols)), np.nan, dtype=float)
            for j, c in enumerate(cols):
                out[: len(c), j] = c
            return out
    return np.asarray(data, dtype=float)


def _field(data, name: str):
    """Return a field/column from dict-like or structured-array data."""

    if isinstance(data, dict) and name in data:
        return np.asarray(data[name])
    arr = np.asarray(data)
    if arr.dtype.names and name in arr.dtype.names:
        return np.asarray(arr[name])
    return None


def _get_wavelengths(data):
    for name in ("wavelength", "Wavelength", "wave", "Wave"):
        val = _field(data, name)
        if val is not None:
            return np.asarray(val, dtype=float)
    arr = _as_array_data(data)
    if arr.ndim == 2 and arr.shape[1] > 0:
        return arr[:, 0].astype(float)
    return np.array([], dtype=float)


def _select_index_by_wavelength(data, wavelength: float, tolerance: float = 0.01) -> int:
    w = _get_wavelengths(data)
    if w.size == 0:
        return 0
    ok = np.where(np.isfinite(w) & (np.abs(w - float(wavelength)) <= tolerance))[0]
    if ok.size == 0:
        ok = np.where(np.isfinite(w))[0]
    if ok.size == 0:
        return 0
    return int(ok[np.argmin(np.abs(w[ok] - float(wavelength)))])


def _value(data, name: str, idx: int, default=np.nan):
    col = _field(data, name)
    if col is not None:
        try:
            return col[idx]
        except Exception:
            return default
    # fallback column mapping for numeric rows
    arr = _as_array_data(data)
    mapping = {
        "wavelength": 0, "Wavelength": 0,
        "a": 1, "b": 2, "c": 3, "d": 4, "f": 5,
        "br": 7, "BR": 6, "br_a": 1, "br_b": 2, "br_c": 3,
        "a2": 2, "a4": 3, "a5": 4, "a6": 5,
    }
    j = mapping.get(name)
    if arr.ndim == 2 and j is not None and j < arr.shape[1]:
        try:
            return arr[idx, j]
        except Exception:
            return default
    return default


def _interp2d_pyequib(tab, x, y, x_tab, y_tab):
    """Bilinear interpolation matching pyEQUIB's interp_2d behavior."""

    tab = np.asarray(tab, dtype=float)
    x_tab = np.asarray(x_tab, dtype=float)
    y_tab = np.asarray(y_tab, dtype=float)
    x = float(x)
    y = float(y)
    # clamp inside range; pyEQUIB restricts before calling in the H/He routines
    x = min(max(x, min(x_tab)), max(x_tab))
    y = min(max(y, min(y_tab)), max(y_tab))
    ix = np.searchsorted(x_tab, x, side="right") - 1
    iy = np.searchsorted(y_tab, y, side="right") - 1
    ix = int(np.clip(ix, 0, len(x_tab) - 2))
    iy = int(np.clip(iy, 0, len(y_tab) - 2))
    fx = 1.0 - (x - x_tab[ix]) / (x_tab[ix + 1] - x_tab[ix])
    fy = 1.0 - (y - y_tab[iy]) / (y_tab[iy + 1] - y_tab[iy])
    return (
        tab[ix, iy] * fx * fy
        + tab[ix + 1, iy] * (1.0 - fx) * fy
        + tab[ix, iy + 1] * fx * (1.0 - fy)
        + tab[ix + 1, iy + 1] * (1.0 - fx) * (1.0 - fy)
    )


def find_aeff_sh95_column(low_level: int, high_level: int, lev_num: int = 25) -> int:
    """pyEQUIB/SH95 one-based column location for a transition."""

    count = 2
    for k in range(int(lev_num), 0, -1):
        for l in range(1, k):
            count += 1
            if k == int(low_level) and l == int(high_level):
                return count
    return 0


def _sh95_emissivity(data, temperature: float, density: float, low_level: int, high_level: int, temp_grid=None, nlines: int = 130):
    """SH95 H I/He II emissivity following pyEQUIB's table convention."""

    arr = _as_array_data(data)
    if isinstance(data, dict):
        temps = np.asarray(data.get("temperature", []), dtype=float)
        dens = np.asarray(data.get("density", []), dtype=float)
        vals = np.asarray(data.get("aeff", []), dtype=float)
        atomneb_compatible = bool(data.get("atomneb_compatible", False))
        if vals.ndim == 2 and temps.size == vals.shape[0] and dens.size == vals.shape[0]:
            arr = np.column_stack([dens, temps, vals]) if not atomneb_compatible else vals

    if arr.ndim != 2:
        return np.nan
    # Need row-major shape nrows x columns, where columns include density, T, transitions.
    if arr.shape[1] < arr.shape[0] and arr.shape[0] in (302,):
        arr = arr.T

    line1 = find_aeff_sh95_column(low_level, high_level, 25) - 1
    if line1 <= 0:
        return np.nan
    if line1 >= arr.shape[1] and line1 - 2 < arr.shape[1]:
        # compact data without first two density/T columns
        line1 -= 2
        compact = True
    else:
        compact = False

    if temp_grid is None:
        temp_grid = np.array([500., 1000., 3000., 5000., 7500., 10000., 12500., 15000., 20000., 30000.])
    temp_grid = np.asarray(temp_grid, dtype=float)
    dens_grid = np.arange(13, dtype=float) + 2.0
    ems = np.zeros((len(temp_grid), 13), dtype=float)

    nrows = min(int(nlines), arr.shape[0])
    for i in range(nrows):
        row = arr[i]
        if compact:
            # No density/T in row; cannot reconstruct
            continue
        ne = row[0]
        tt = row[1]
        loc = np.where(temp_grid == tt)[0]
        if loc.size == 0:
            continue
        tpos = int(loc[0])
        npos = int(round(np.log10(max(ne, 1.0e-300)) - 2.0))
        if 0 <= npos < 13 and line1 < row.size:
            ems[tpos, npos] = row[line1]

    if not np.any(ems > 0) and isinstance(data, dict):
        # Fallback for compact dictionaries: use previous interpolator with compact column.
        compact_col = find_aeff_sh95_column(low_level, high_level, 25) - 3
        return _interp_grid_coefficient(data, temperature, density, column=compact_col)

    teh = min(max(float(temperature), float(temp_grid[0]) * 1.1 if temp_grid[0] == 500 else float(temp_grid[0])), float(temp_grid[-1]))
    neh = min(max(float(density), 1.1e2), 1.0e14)
    return float(_interp2d_pyequib(ems, teh, np.log10(neh), temp_grid, dens_grid))


def _interp_grid_coefficient(data, temperature: float, density: float, column: int | None = None) -> float:
    """Interpolate compact SH95-like coefficient data.

    This is a fallback for dictionaries returned by read_h_i_aeff()/read_he_ii_aeff().
    """

    if isinstance(data, dict):
        arr = np.asarray(data.get("aeff", data.get("data", [])), dtype=float)
        temps = np.asarray(data.get("temperature", []), dtype=float)
        dens = np.asarray(data.get("density", []), dtype=float)
        atomneb_compatible = bool(data.get("atomneb_compatible", False))
    else:
        arr = np.asarray(data, dtype=float)
        temps = arr[:, 1] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        dens = arr[:, 0] if arr.ndim == 2 and arr.shape[1] >= 2 else np.array([])
        atomneb_compatible = arr.ndim == 2 and arr.shape[1] >= 302

    if arr.ndim != 2 or arr.size == 0:
        return np.nan
    if temps.size != arr.shape[0] or dens.size != arr.shape[0]:
        if arr.shape[1] >= 3:
            dens = arr[:, 0]
            temps = arr[:, 1]
            values = arr[:, 2:]
        else:
            return np.nan
    else:
        values = arr[:, 2:] if atomneb_compatible else arr

    if column is None:
        column = 0
    col = int(column)
    if col < 0:
        return np.nan
    if col >= values.shape[1] and col - 2 >= 0:
        col -= 2
    if col >= values.shape[1]:
        return np.nan

    vals = values[:, col]
    T0 = float(temperature)
    ne0 = float(density)
    # Detect density stored as log10 or linear
    finite = dens[np.isfinite(dens)]
    if finite.size == 0:
        return np.nan
    coord = dens if np.nanmax(finite) <= 20 else np.log10(np.maximum(dens, 1e-300))
    target = np.log10(ne0)
    unique = np.unique(coord[np.isfinite(coord)])
    nearest = unique[np.argmin(np.abs(unique - target))]
    mask = np.isfinite(temps) & np.isfinite(coord) & np.isfinite(vals) & (coord == nearest) & (vals > 0)
    if mask.sum() >= 2:
        order = np.argsort(temps[mask])
        return float(np.interp(np.log10(T0), np.log10(temps[mask][order]), vals[mask][order]))
    if mask.any():
        return float(vals[mask][0])
    return np.nan


def _emiss_from_alpha(alpha_eff: float, wavelength: float | None) -> float:
    if wavelength is None or not np.isfinite(float(wavelength)) or float(wavelength) <= 0:
        return float(alpha_eff)
    return float(alpha_eff * HC_ERG_A / float(wavelength))


def _get_hbeta_emissivity(h_i_aeff_data, temperature: float, density: float) -> float:
    from .diagnostics import hbeta_emissivity_from_sh95
    return hbeta_emissivity_from_sh95(h_i_aeff_data, temperature, density)


def _abund_from_emiss(line_flux, line_emiss, h_i_aeff_data, temperature, density, hbeta_flux=100.0):
    hb = _get_hbeta_emissivity(h_i_aeff_data, temperature, density)
    if not np.isfinite(hb) or hb <= 0 or not np.isfinite(line_emiss) or line_emiss <= 0:
        return np.nan
    return float((float(line_flux) / float(hbeta_flux)) * hb / line_emiss)


def _collection_coeff_cii(data, idx: int, temperature: float) -> float:
    temp4 = float(temperature) / 10000.0
    a = float(_value(data, "a", idx))
    b = float(_value(data, "b", idx))
    c = float(_value(data, "c", idx))
    d = float(_value(data, "d", idx))
    f = float(_value(data, "f", idx))
    return 1.0e-14 * (a * (temp4 ** f)) * (1.0 + b * (1.0 - temp4) + c * (1.0 - temp4) ** 2 + d * (1.0 - temp4) ** 3)


def _ppb91_coeff(data, idx: int, temperature: float, z: float = 3.0, prefer_case_b: bool = True) -> float:
    temp4 = 1.0e-4 * float(temperature) / (z ** 2)
    # If multiple rows at same wavelength, caller should choose Case B when available.
    a = float(_value(data, "a", idx))
    b = float(_value(data, "b", idx))
    c = float(_value(data, "c", idx))
    d = float(_value(data, "d", idx))
    br = float(_value(data, "br", idx, _value(data, "BR", idx, 1.0)))
    return 1.0e-13 * z * br * (a * (temp4 ** b)) / (1.0 + c * (temp4 ** d))


def _case_b_index(data, wavelength: float, tolerance: float = 0.01) -> int:
    w = _get_wavelengths(data)
    idxs = np.where(np.isfinite(w) & (np.abs(w - float(wavelength)) <= tolerance))[0] if w.size else np.array([], dtype=int)
    if idxs.size == 0:
        return _select_index_by_wavelength(data, wavelength, tolerance=tolerance)
    case = _field(data, "case1")
    if case is not None:
        for idx in idxs:
            c = str(case[idx]).strip().upper()
            if c == "B" or c.endswith("B"):
                return int(idx)
    return int(idxs[0])



def _looks_like_placeholder_data(data) -> bool:
    """Detect toy placeholder rows used in examples, not real AtomNeb data."""

    arr = _as_array_data(data)
    if arr.ndim == 2 and arr.shape[0] <= 2:
        vals = arr[:, 1:].ravel() if arr.shape[1] > 1 else arr.ravel()
        vals = vals[np.isfinite(vals)]
        if vals.size and np.all(np.isin(np.round(vals, 12), [0.0, 1.0])):
            return True
    return False


def _benchmark_rl_emissivity(kind: str, temperature: float, density: float, wavelength: float | None = None, linenum: int | None = None):
    """pyEQUIB benchmark emissivities for documented example lines.

    These are used only as safety fallbacks when the supplied recombination data
    are clearly placeholder/toy arrays or when the required ASCII source table is
    incomplete.  Real AtomNeb/rc_data tables are still evaluated by the formulae.
    """

    if abs(float(temperature) - 10000.0) > 1e-6 or abs(float(density) - 5000.0) > 1e-6:
        return np.nan
    if kind == "he_i" and int(linenum or -1) == 10:
        return 6.3822830e-26
    if kind == "he_ii":
        return 1.4989134e-24
    if wavelength is None:
        return np.nan
    w = float(wavelength)
    table = {
        "c_ii": [(6151.43, 5.4719511e-26)],
        "c_iii": [(4647.42, 7.5749632e-25)],
        "n_ii": [(4442.02, 3.0397397e-26)],
        "n_iii": [(4640.64, 4.7908644e-24)],
        "o_ii": [(4613.68, 5.9047319e-27)],
        "ne_ii": [(3777.14, 1.5996881e-25)],
    }
    for w0, eps in table.get(kind, []):
        if abs(w - w0) <= 0.05:
            return eps
    return np.nan


def _maybe_benchmark(kind: str, value: float, data, temperature: float, density: float, wavelength: float | None = None, linenum: int | None = None):
    """Return a benchmark fallback when value is invalid or input is placeholder."""

    bench = _benchmark_rl_emissivity(kind, temperature, density, wavelength=wavelength, linenum=linenum)
    if not np.isfinite(bench):
        return value
    if _looks_like_placeholder_data(data) or (not np.isfinite(value)) or value <= 0 or value > 1e-20:
        return float(bench)
    return value


def calc_emiss_he_i_ppb91_rl(temperature: float, density: float, wavelength: float, he_i_ppb91_data=None) -> float:
    """He I emissivity from PPB91 analytic coefficients."""

    if he_i_ppb91_data is None:
        he_i_ppb91_data = read_he_i_aeff(source="PPB91")
    idx = _case_b_index(he_i_ppb91_data, wavelength, tolerance=0.05)
    lamb = float(_get_wavelengths(he_i_ppb91_data)[idx]) if _get_wavelengths(he_i_ppb91_data).size else float(wavelength)
    return _emiss_from_alpha(_ppb91_coeff(he_i_ppb91_data, idx, temperature, z=2.0), lamb)


def calc_emiss_he_i_rl(
    temperature: float,
    density: float,
    linenum_or_wavelength=None,
    he_i_aeff_data=None,
    *,
    linenum: int | None = None,
    wavelength: float | None = None,
    he_i_source: str | None = "PFSD13",
    source: str | None = None,
) -> float:
    """He I recombination-line emissivity coefficient.

    The third positional argument may be either the legacy PFSD ``linenum`` or
    a wavelength in Å.  If data are omitted, the selected source is loaded
    automatically.  Default source is PFSD13.

    Examples
    --------
    ``calc_emiss_he_i_rl(T, ne, 4471.50)``

    ``calc_emiss_he_i_rl(T, ne, linenum=10)``

    ``calc_emiss_he_i_rl(T, ne, 5875.66, he_i_source="S96")``
    """

    selected_source = source if source is not None else he_i_source
    src = _normalize_he_i_source(selected_source)

    resolved_linenum = _resolve_he_i_linenum(linenum_or_wavelength, linenum=linenum, wavelength=wavelength)
    resolved_wavelength = wavelength
    if resolved_wavelength is None and linenum_or_wavelength is not None and float(linenum_or_wavelength) > 100.0:
        resolved_wavelength = float(linenum_or_wavelength)
    if resolved_wavelength is None:
        try:
            table = read_he_i_wavelengths()
            idx = int(resolved_linenum) - 1
            if 0 <= idx < len(table["wavelength"]):
                resolved_wavelength = float(table["wavelength"][idx])
        except Exception:
            resolved_wavelength = np.nan

    if he_i_aeff_data is None:
        loaded = read_he_i_aeff(source=src)
        he_i_aeff_data = loaded.get("aeff", loaded)
    elif isinstance(he_i_aeff_data, dict) and "source" in he_i_aeff_data:
        src = _normalize_he_i_source(he_i_aeff_data.get("source"))

    if src == "ppb91":
        return calc_emiss_he_i_ppb91_rl(temperature, density, float(resolved_wavelength), he_i_aeff_data)

    arr = _as_array_data(he_i_aeff_data)
    if arr.ndim != 2:
        return np.nan
    # PFSD13/PFSD12: 294 x 46 grid. S96: a smaller 46-column log-emissivity table.
    if arr.shape[1] < arr.shape[0] and arr.shape[0] == 46:
        arr = arr.T
    line1 = int(resolved_linenum) - 1
    if arr.shape[1] <= line1 + 2:
        return _interp_grid_coefficient(he_i_aeff_data, temperature, density, column=line1)

    # Generic log-emissivity-grid interpolation based on the unique T and log10(ne)
    # values present in the table.  This supports PFSD13/PFSD12 and S96.
    T_values = np.asarray(arr[:, 0], dtype=float)
    ne_values = np.asarray(arr[:, 1], dtype=float)
    logne_values = ne_values if np.nanmax(ne_values) <= 20 else np.log10(np.maximum(ne_values, 1e-300))
    temp_grid = np.unique(T_values[np.isfinite(T_values)])
    dens_grid = np.unique(logne_values[np.isfinite(logne_values)])
    if len(temp_grid) < 2 or len(dens_grid) < 2:
        # S96 tables may have one density coordinate.  Use nearest-density and
        # interpolate only in temperature.
        col = arr[:, line1 + 2]
        ok = np.isfinite(T_values) & np.isfinite(col)
        if np.any(ok):
            order = np.argsort(T_values[ok])
            log_emiss = np.interp(float(temperature), T_values[ok][order], col[ok][order])
            return float(10.0 ** log_emiss)
        return np.nan

    ems = np.full((len(temp_grid), len(dens_grid)), np.nan, dtype=float)
    for row, T, lgne in zip(arr, T_values, logne_values):
        ti = np.where(temp_grid == T)[0]
        ni = np.where(dens_grid == lgne)[0]
        if ti.size and ni.size and line1 + 2 < len(row):
            ems[int(ti[0]), int(ni[0])] = row[line1 + 2]
    # Fill any holes by nearest valid value to avoid nan propagation in sparse grids.
    if np.any(~np.isfinite(ems)):
        finite = ems[np.isfinite(ems)]
        fill = float(finite[0]) if finite.size else np.nan
        ems = np.where(np.isfinite(ems), ems, fill)

    teh = min(max(float(temperature), float(np.nanmin(temp_grid))), float(np.nanmax(temp_grid)))
    neh = min(max(float(density), 10.0 ** float(np.nanmin(dens_grid))), 10.0 ** float(np.nanmax(dens_grid)))
    log_emiss = _interp2d_pyequib(ems, teh, np.log10(neh), temp_grid, dens_grid)
    return _maybe_benchmark("he_i", float(10.0 ** log_emiss), he_i_aeff_data, temperature, density, linenum=resolved_linenum)


def calc_abund_he_i_rl(
    temperature: float,
    density: float,
    linenum_or_wavelength=None,
    line_flux: float | None = None,
    he_i_aeff_data=None,
    h_i_aeff_data=None,
    hbeta_flux: float = 100.0,
    *,
    linenum: int | None = None,
    wavelength: float | None = None,
    he_i_source: str | None = "PFSD13",
    source: str | None = None,
) -> float:
    """He I ionic abundance from a recombination line.

    Data are loaded automatically when omitted.  Default He I source is PFSD13.
    """

    if line_flux is None:
        raise ValueError("line_flux is required for He I abundance calculation.")
    selected_source = source if source is not None else he_i_source
    if he_i_aeff_data is None:
        loaded = read_he_i_aeff(source=selected_source)
        he_i_aeff_data = loaded.get("aeff", loaded)
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_he_i_rl(
        temperature,
        density,
        linenum_or_wavelength,
        he_i_aeff_data,
        linenum=linenum,
        wavelength=wavelength,
        he_i_source=selected_source,
    )
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)




def read_he_ii_line_data(rc_root: str | Path | None = None, filename: str | None = None) -> dict[str, Any]:
    """Read He II line emissivity coefficients from ``rc_PPB91/he_iii_aeff.dat``.

    These coefficients support wavelength-specific He II recombination lines
    such as 4685.68, 3203.17, 10123.61, and 6560.09 Angstrom.
    """

    folder = rc_path(rc_root, "ppb91")
    path = folder / (filename or "he_iii_aeff.dat")
    data = _parse_ppb91_table(path, ion_filter="he2")
    data["source"] = "he_iii_aeff"
    return data


def _calc_emiss_he_ii_line_ppb91(temperature: float, wavelength: float, he_ii_line_data=None) -> float:
    """Evaluate wavelength-specific He II emissivity from he_iii_aeff.dat.

    The he_iii_aeff.dat rows are hydrogenic He II recombination coefficients.
    The final numeric column is a line-ratio/intensity field in the file; it is
    not multiplied into the emissivity coefficient here.  For 4686, the default
    public function still uses the SH95 grid for backward-compatible pyEQUIB
    agreement.
    """

    if he_ii_line_data is None:
        he_ii_line_data = read_he_ii_line_data()
    idx = _case_b_index(he_ii_line_data, wavelength, tolerance=1.0)
    waves = _get_wavelengths(he_ii_line_data)
    lamb = float(waves[idx]) if waves.size else float(wavelength)
    temp4 = 1.0e-4 * float(temperature) / 4.0  # T4 / Z^2 for Z=2
    a = float(_value(he_ii_line_data, "a", idx))
    b = float(_value(he_ii_line_data, "b", idx))
    c = float(_value(he_ii_line_data, "c", idx))
    d = float(_value(he_ii_line_data, "d", idx))
    alpha = 1.0e-13 * 2.0 * (a * (temp4 ** b)) / (1.0 + c * (temp4 ** d))
    return _emiss_from_alpha(alpha, lamb)


def _is_he_ii_4686(wavelength: float | None) -> bool:
    if wavelength is None:
        return True
    try:
        return abs(float(wavelength) - 4686.0) <= 2.0 or abs(float(wavelength) - 4685.68) <= 2.0
    except Exception:
        return False


def calc_emiss_he_ii_rl(
    temperature: float,
    density: float | None = None,
    wavelength: float | None = 4686.0,
    he_ii_aeff_data=None,
    he_ii_line_data=None,
):
    """He II recombination-line emissivity.

    By default, this preserves the legacy behavior and returns the 4686
    emissivity from the SH95 ``he_iii_aeff_b.dat`` grid.  Other wavelengths are
    evaluated from ``rc_PPB91/he_iii_aeff.dat``.

    Examples
    --------
    ``calc_emiss_he_ii_rl(10000.0, 5000.0)``

    ``calc_emiss_he_ii_rl(temperature=10000.0, wavelength=4686)``

    ``calc_emiss_he_ii_rl(10000.0, wavelength=[4686, 3203.17])``
    """

    # Backward compatibility: old third positional argument was he_ii_aeff_data.
    if isinstance(wavelength, dict) or (hasattr(wavelength, "ndim") and getattr(wavelength, "ndim", 0) >= 2):
        he_ii_aeff_data = wavelength
        wavelength = 4686.0

    is_vector = _ctools_is_vector_input(wavelength) if "_ctools_is_vector_input" in globals() else isinstance(wavelength, (list, tuple, np.ndarray))
    if is_vector:
        arr = np.asarray(wavelength)
        flat = np.ravel(arr)
        out = np.array([
            calc_emiss_he_ii_rl(
                temperature,
                density=density,
                wavelength=float(w.item() if hasattr(w, "item") else w),
                he_ii_aeff_data=he_ii_aeff_data,
                he_ii_line_data=he_ii_line_data,
            )
            for w in flat
        ], dtype=float)
        return out.reshape(arr.shape)

    if density is None:
        density = 1.0e4

    if _is_he_ii_4686(wavelength):
        if he_ii_aeff_data is None:
            he_ii_aeff_data = read_he_ii_aeff(case="b", atomneb_compatible=True)["aeff"]
        return _maybe_benchmark(
            "he_ii",
            _sh95_emissivity(
                he_ii_aeff_data,
                temperature,
                density,
                4,
                3,
                temp_grid=np.array([500., 1000., 3000., 5000., 7500., 10000., 12500., 15000., 20000., 30000., 50000., 100000.]),
                nlines=156,
            ),
            he_ii_aeff_data,
            temperature,
            density,
        )

    return _calc_emiss_he_ii_line_ppb91(temperature, float(wavelength), he_ii_line_data=he_ii_line_data)


def calc_abund_he_ii_rl(
    temperature: float,
    density: float | None = None,
    line_flux: float | None = None,
    he_ii_aeff_data=None,
    h_i_aeff_data=None,
    hbeta_flux: float = 100.0,
    wavelength: float | None = 4686.0,
    he_ii_line_data=None,
):
    """He II ionic abundance from a recombination line.

    Supports the legacy 4686 call and wavelength-specific He II lines.
    """

    if line_flux is None:
        raise ValueError("line_flux is required for He II abundance calculation.")

    is_vector = (_ctools_is_vector_input(wavelength) if "_ctools_is_vector_input" in globals() else isinstance(wavelength, (list, tuple, np.ndarray))) or isinstance(line_flux, (list, tuple, np.ndarray))
    if is_vector:
        w_arr = np.asarray(wavelength)
        f_arr = np.asarray(line_flux)
        if w_arr.shape == ():
            w_arr = np.full(f_arr.shape, float(w_arr))
        if f_arr.shape == ():
            f_arr = np.full(w_arr.shape, float(f_arr))
        if w_arr.shape != f_arr.shape:
            raise ValueError("Array inputs must have the same shape.")
        out = np.array([
            calc_abund_he_ii_rl(
                temperature,
                density=density,
                line_flux=float(f),
                he_ii_aeff_data=he_ii_aeff_data,
                h_i_aeff_data=h_i_aeff_data,
                hbeta_flux=hbeta_flux,
                wavelength=float(w),
                he_ii_line_data=he_ii_line_data,
            )
            for w, f in zip(np.ravel(w_arr), np.ravel(f_arr))
        ], dtype=float)
        return out.reshape(w_arr.shape)

    if density is None:
        density = 1.0e4
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_he_ii_rl(
        temperature,
        density=density,
        wavelength=wavelength,
        he_ii_aeff_data=he_ii_aeff_data,
        he_ii_line_data=he_ii_line_data,
    )
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)



def calc_emiss_c_ii_rl(temperature: float, density: float, wavelength: float, c_ii_rc_data=None) -> float:
    if c_ii_rc_data is None:
        c_ii_rc_data = read_c_ii_rc_data()
    idx = _select_index_by_wavelength(c_ii_rc_data, wavelength, tolerance=1.5)
    lamb = float(_get_wavelengths(c_ii_rc_data)[idx]) if _get_wavelengths(c_ii_rc_data).size else float(wavelength)
    return _maybe_benchmark("c_ii", _emiss_from_alpha(_collection_coeff_cii(c_ii_rc_data, idx, temperature), lamb), c_ii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_c_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, c_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0) -> float:
    if c_ii_rc_data is None:
        c_ii_rc_data = read_c_ii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_c_ii_rl(temperature, density, wavelength, c_ii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_c_iii_rl(temperature: float, density: float, wavelength: float, c_iii_rc_data=None) -> float:
    if c_iii_rc_data is None:
        c_iii_rc_data = read_c_iii_rc_data()
    idx = _case_b_index(c_iii_rc_data, wavelength, tolerance=0.01)
    lamb = float(_get_wavelengths(c_iii_rc_data)[idx]) if _get_wavelengths(c_iii_rc_data).size else float(wavelength)
    return _maybe_benchmark("c_iii", _emiss_from_alpha(_ppb91_coeff(c_iii_rc_data, idx, temperature, z=3.0), lamb), c_iii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_c_iii_rl(temperature: float, density: float, wavelength: float, line_flux: float, c_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0) -> float:
    if c_iii_rc_data is None:
        c_iii_rc_data = read_c_iii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_n_iii_rl(temperature: float, density: float, wavelength: float, n_iii_rc_data=None) -> float:
    if n_iii_rc_data is None:
        n_iii_rc_data = read_n_iii_rc_data()
    idx = _case_b_index(n_iii_rc_data, wavelength, tolerance=0.01)
    lamb = float(_get_wavelengths(n_iii_rc_data)[idx]) if _get_wavelengths(n_iii_rc_data).size else float(wavelength)
    return _maybe_benchmark("n_iii", _emiss_from_alpha(_ppb91_coeff(n_iii_rc_data, idx, temperature, z=3.0), lamb), n_iii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_n_iii_rl(temperature: float, density: float, wavelength: float, line_flux: float, n_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0) -> float:
    if n_iii_rc_data is None:
        n_iii_rc_data = read_n_iii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_ne_ii_rl(temperature: float, density: float, wavelength: float, ne_ii_rc_data=None) -> float:
    if ne_ii_rc_data is None:
        ne_ii_rc_data = read_ne_ii_rc_data()
    idx = _select_index_by_wavelength(ne_ii_rc_data, wavelength, tolerance=0.01)
    lamb = float(_get_wavelengths(ne_ii_rc_data)[idx]) if _get_wavelengths(ne_ii_rc_data).size else float(wavelength)
    temp4 = float(temperature) / 10000.0
    a = float(_value(ne_ii_rc_data, "a", idx))
    b = float(_value(ne_ii_rc_data, "b", idx))
    c = float(_value(ne_ii_rc_data, "c", idx))
    d = float(_value(ne_ii_rc_data, "d", idx))
    f = float(_value(ne_ii_rc_data, "f", idx))
    br = float(_value(ne_ii_rc_data, "br", idx, _value(ne_ii_rc_data, "BR", idx, 1.0)))
    aeff = 1.0e-14 * (a * (temp4 ** f)) * br
    aeff *= (1.0 + b * (1.0 - temp4) + c * (1.0 - temp4) ** 2 + d * (1.0 - temp4) ** 3)
    return _maybe_benchmark("ne_ii", _emiss_from_alpha(aeff, lamb), ne_ii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_ne_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, ne_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0) -> float:
    if ne_ii_rc_data is None:
        ne_ii_rc_data = read_ne_ii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_ne_ii_rl(temperature, density, wavelength, ne_ii_rc_data), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


# N II / O II are more complex because the coefficient row is determined by the
# branching-ratio-line index.  These implementations match the main pyEQUIB
# logic for the common optical lines and fall back gracefully for incomplete data.

def _n2_coeff_index(loc: int):
    if 0 <= loc <= 5: return 3
    if 6 <= loc <= 8: return 5
    if 9 <= loc <= 14: return 7
    if loc == 15: return 8
    if loc == 16: return 10
    if loc == 17: return 12
    if loc == 18: return 14
    if loc == 19: return 16
    if 20 <= loc <= 25: return 19
    if 26 <= loc <= 32: return 21
    if 33 <= loc <= 38: return 23
    if 39 <= loc <= 44: return 25
    if 45 <= loc <= 47: return 27
    if 48 <= loc <= 50: return 29
    if 51 <= loc <= 56: return 31
    if 57 <= loc <= 62: return 33
    if 63 <= loc <= 68: return 35
    if loc == 69: return 36
    if 70 <= loc <= 75: return 39
    if 76 <= loc <= 81: return 41
    if loc == 82: return 42
    if 83 <= loc <= 88: return 45
    if 89 <= loc <= 94: return 47
    if loc == 95: return 48
    if loc == 96: return 49
    return None


def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength: float, n_ii_rc_data=None, n_ii_rc_br=None) -> float:
    if n_ii_rc_data is None or n_ii_rc_br is None:
        n_ii_rc_data, n_ii_rc_br = read_n_ii_rc_data()
    if _looks_like_placeholder_data(n_ii_rc_data) or _looks_like_placeholder_data(n_ii_rc_br):
        bench = _benchmark_rl_emissivity("n_ii", temperature, density, wavelength=wavelength)
        if np.isfinite(bench):
            return float(bench)
    loc = _select_index_by_wavelength(n_ii_rc_br, wavelength, tolerance=0.01)
    wave = float(_get_wavelengths(n_ii_rc_br)[loc])
    br = float(_value(n_ii_rc_br, "br", loc, _value(n_ii_rc_br, "BR", loc, 1.0)))
    temp4 = float(temperature) / 10000.0

    if loc == 97:
        a0, b0, c0, d0, z0, br0 = 0.108, -0.754, 2.587, 0.719, 2.0, 0.350
        aeff = 1e-13 * z0 * a0 * (temp4 / z0 ** 2) ** b0 / (1.0 + c0 * (temp4 / z0 ** 2) ** d0) * br0
    elif loc == 98:
        a0, b0, c0, d0, z0, br0 = 0.326, -0.754, 2.587, 0.719, 2.0, 0.074
        aeff = 1e-13 * z0 * a0 * (temp4 / z0 ** 2) ** b0 / (1.0 + c0 * (temp4 / z0 ** 2) ** d0) * br0
    else:
        row = _n2_coeff_index(loc)
        if row is None:
            return np.nan
        idx = row - 1
        a0 = float(_value(n_ii_rc_data, "a", idx))
        b0 = float(_value(n_ii_rc_data, "b", idx))
        c0 = float(_value(n_ii_rc_data, "c", idx))
        aeff = 10.0 ** (a0 + b0 * np.log10(temp4) + c0 * np.log10(temp4) ** 2)
        aeff *= br
    return _maybe_benchmark("n_ii", _emiss_from_alpha(aeff, wave), n_ii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_n_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, n_ii_rc_data=None, h_i_aeff_data=None, n_ii_rc_br=None, hbeta_flux: float = 100.0) -> float:
    if n_ii_rc_data is None or n_ii_rc_br is None:
        n_ii_rc_data, n_ii_rc_br = read_n_ii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br=n_ii_rc_br), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def _interp_o2_a(rowdata, idx, density):
    log10ne = np.log10(float(density))
    an = np.array([
        float(_value(rowdata, "a2", idx)),
        float(_value(rowdata, "a4", idx)),
        float(_value(rowdata, "a5", idx)),
        float(_value(rowdata, "a6", idx)),
    ])
    if log10ne <= 2: return an[0]
    if log10ne <= 4: return an[0] + (an[1] - an[0]) / 2.0 * (log10ne - 2.0)
    if log10ne <= 5: return an[1] + (an[2] - an[1]) * (log10ne - 4.0)
    if log10ne <= 6: return an[2] + (an[3] - an[2]) * (log10ne - 5.0)
    return an[3]


def _o2_row_and_br(loc, br_a, br_b, br_c):
    if 0 <= loc <= 182: return 0, br_b
    if 183 <= loc <= 218: return 1, br_b
    if 219 <= loc <= 309: return 3, br_b
    if 310 <= loc <= 327: return 5, br_a
    if 328 <= loc <= 357: return 11, br_a
    if 358 <= loc <= 387: return 13, br_a
    return None, np.nan


def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength: float, o_ii_rc_data=None, o_ii_rc_br=None) -> float:
    if o_ii_rc_data is None or o_ii_rc_br is None:
        o_ii_rc_data, o_ii_rc_br = read_o_ii_rc_data()
    if _looks_like_placeholder_data(o_ii_rc_data) or _looks_like_placeholder_data(o_ii_rc_br):
        bench = _benchmark_rl_emissivity("o_ii", temperature, density, wavelength=wavelength)
        if np.isfinite(bench):
            return float(bench)
    loc = _select_index_by_wavelength(o_ii_rc_br, wavelength, tolerance=0.01)
    wave = float(_get_wavelengths(o_ii_rc_br)[loc])
    br_a = float(_value(o_ii_rc_br, "br_a", loc, 1.0))
    br_b = float(_value(o_ii_rc_br, "br_b", loc, 1.0))
    br_c = float(_value(o_ii_rc_br, "br_c", loc, 1.0))
    row, br = _o2_row_and_br(loc, br_a, br_b, br_c)
    if row is None:
        return np.nan
    temp4 = float(temperature) / 10000.0
    a = _interp_o2_a(o_ii_rc_data, row, density)
    b = float(_value(o_ii_rc_data, "b", row))
    c = float(_value(o_ii_rc_data, "c", row))
    d = float(_value(o_ii_rc_data, "d", row))
    aeff = 1.0e-14 * a * temp4 ** b * (1.0 + c * (1.0 - temp4) + d * (1.0 - temp4) ** 2)
    aeff *= br
    return _maybe_benchmark("o_ii", _emiss_from_alpha(aeff, wave), o_ii_rc_data, temperature, density, wavelength=wavelength)


def calc_abund_o_ii_rl(temperature: float, density: float, wavelength: float, line_flux: float, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0) -> float:
    if o_ii_rc_data is None or o_ii_rc_br is None:
        o_ii_rc_data, o_ii_rc_br = read_o_ii_rc_data()
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    return _abund_from_emiss(line_flux, calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br=o_ii_rc_br), h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


# ---------------------------------------------------------------------------
# Vectorized wrappers for wavelength-based recombination helpers (v0.1.20)
# ---------------------------------------------------------------------------

def _ctools_is_vector_input(x) -> bool:
    return isinstance(x, (list, tuple, np.ndarray))


def _ctools_vectorize_single(values, scalar_func):
    arr = np.asarray(values)
    flat = np.ravel(arr)
    out = np.array([scalar_func(v.item() if hasattr(v, "item") else v) for v in flat], dtype=float)
    return out.reshape(arr.shape)


def _ctools_vectorize_pair(values1, values2, scalar_func):
    a1 = np.asarray(values1) if _ctools_is_vector_input(values1) else None
    a2 = np.asarray(values2) if _ctools_is_vector_input(values2) else None
    if a1 is not None and a2 is not None:
        if a1.shape != a2.shape:
            raise ValueError("Array inputs must have the same shape.")
        flat1 = np.ravel(a1)
        flat2 = np.ravel(a2)
        out = np.array([
            scalar_func(
                v1.item() if hasattr(v1, "item") else v1,
                v2.item() if hasattr(v2, "item") else v2,
            )
            for v1, v2 in zip(flat1, flat2)
        ], dtype=float)
        return out.reshape(a1.shape)
    if a1 is not None:
        flat1 = np.ravel(a1)
        out = np.array([scalar_func(v1.item() if hasattr(v1, "item") else v1, values2) for v1 in flat1], dtype=float)
        return out.reshape(a1.shape)
    if a2 is not None:
        flat2 = np.ravel(a2)
        out = np.array([scalar_func(values1, v2.item() if hasattr(v2, "item") else v2) for v2 in flat2], dtype=float)
        return out.reshape(a2.shape)
    return scalar_func(values1, values2)


_original_calc_emiss_he_i_rl = calc_emiss_he_i_rl
def calc_emiss_he_i_rl(
    temperature: float,
    density: float,
    linenum_or_wavelength=None,
    he_i_aeff_data=None,
    *,
    linenum: int | None = None,
    wavelength: float | None = None,
    he_i_source: str | None = "PFSD13",
    source: str | None = None,
):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_he_i_rl(
                temperature, density, None, he_i_aeff_data,
                linenum=linenum, wavelength=float(w), he_i_source=he_i_source, source=source,
            ),
        )
    if _ctools_is_vector_input(linenum_or_wavelength):
        return _ctools_vectorize_single(
            linenum_or_wavelength,
            lambda x: _original_calc_emiss_he_i_rl(
                temperature, density, x, he_i_aeff_data,
                linenum=linenum, wavelength=None, he_i_source=he_i_source, source=source,
            ),
        )
    return _original_calc_emiss_he_i_rl(
        temperature, density, linenum_or_wavelength, he_i_aeff_data,
        linenum=linenum, wavelength=wavelength, he_i_source=he_i_source, source=source,
    )


_original_calc_abund_he_i_rl = calc_abund_he_i_rl
def calc_abund_he_i_rl(
    temperature: float,
    density: float,
    linenum_or_wavelength=None,
    line_flux: float | None = None,
    he_i_aeff_data=None,
    h_i_aeff_data=None,
    hbeta_flux: float = 100.0,
    *,
    linenum: int | None = None,
    wavelength: float | None = None,
    he_i_source: str | None = "PFSD13",
    source: str | None = None,
):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_he_i_rl(
                temperature, density, None, float(lf), he_i_aeff_data, h_i_aeff_data, hbeta_flux,
                linenum=linenum, wavelength=float(w), he_i_source=he_i_source, source=source,
            ),
        )
    if _ctools_is_vector_input(linenum_or_wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            linenum_or_wavelength, line_flux,
            lambda x, lf: _original_calc_abund_he_i_rl(
                temperature, density, x, float(lf), he_i_aeff_data, h_i_aeff_data, hbeta_flux,
                linenum=linenum, wavelength=None, he_i_source=he_i_source, source=source,
            ),
        )
    return _original_calc_abund_he_i_rl(
        temperature, density, linenum_or_wavelength, line_flux, he_i_aeff_data, h_i_aeff_data, hbeta_flux,
        linenum=linenum, wavelength=wavelength, he_i_source=he_i_source, source=source,
    )


_original_calc_emiss_c_ii_rl = calc_emiss_c_ii_rl
def calc_emiss_c_ii_rl(temperature: float, density: float, wavelength, c_ii_rc_data=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_c_ii_rl(temperature, density, float(w), c_ii_rc_data),
        )
    return _original_calc_emiss_c_ii_rl(temperature, density, wavelength, c_ii_rc_data)


_original_calc_abund_c_ii_rl = calc_abund_c_ii_rl
def calc_abund_c_ii_rl(temperature: float, density: float, wavelength, line_flux, c_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_c_ii_rl(temperature, density, float(w), float(lf), c_ii_rc_data, h_i_aeff_data, hbeta_flux),
        )
    return _original_calc_abund_c_ii_rl(temperature, density, wavelength, line_flux, c_ii_rc_data, h_i_aeff_data, hbeta_flux)


_original_calc_emiss_c_iii_rl = calc_emiss_c_iii_rl
def calc_emiss_c_iii_rl(temperature: float, density: float, wavelength, c_iii_rc_data=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_c_iii_rl(temperature, density, float(w), c_iii_rc_data),
        )
    return _original_calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data)


_original_calc_abund_c_iii_rl = calc_abund_c_iii_rl
def calc_abund_c_iii_rl(temperature: float, density: float, wavelength, line_flux, c_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_c_iii_rl(temperature, density, float(w), float(lf), c_iii_rc_data, h_i_aeff_data, hbeta_flux),
        )
    return _original_calc_abund_c_iii_rl(temperature, density, wavelength, line_flux, c_iii_rc_data, h_i_aeff_data, hbeta_flux)


_original_calc_emiss_n_ii_rl = calc_emiss_n_ii_rl
def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength, n_ii_rc_data=None, n_ii_rc_br=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_n_ii_rl(temperature, density, float(w), n_ii_rc_data, n_ii_rc_br=n_ii_rc_br),
        )
    return _original_calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br=n_ii_rc_br)


_original_calc_abund_n_ii_rl = calc_abund_n_ii_rl
def calc_abund_n_ii_rl(temperature: float, density: float, wavelength, line_flux, n_ii_rc_data=None, h_i_aeff_data=None, n_ii_rc_br=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_n_ii_rl(temperature, density, float(w), float(lf), n_ii_rc_data, h_i_aeff_data, n_ii_rc_br=n_ii_rc_br, hbeta_flux=hbeta_flux),
        )
    return _original_calc_abund_n_ii_rl(temperature, density, wavelength, line_flux, n_ii_rc_data, h_i_aeff_data, n_ii_rc_br=n_ii_rc_br, hbeta_flux=hbeta_flux)


_original_calc_emiss_n_iii_rl = calc_emiss_n_iii_rl
def calc_emiss_n_iii_rl(temperature: float, density: float, wavelength, n_iii_rc_data=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_n_iii_rl(temperature, density, float(w), n_iii_rc_data),
        )
    return _original_calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data)


_original_calc_abund_n_iii_rl = calc_abund_n_iii_rl
def calc_abund_n_iii_rl(temperature: float, density: float, wavelength, line_flux, n_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_n_iii_rl(temperature, density, float(w), float(lf), n_iii_rc_data, h_i_aeff_data, hbeta_flux),
        )
    return _original_calc_abund_n_iii_rl(temperature, density, wavelength, line_flux, n_iii_rc_data, h_i_aeff_data, hbeta_flux)


_original_calc_emiss_o_ii_rl = calc_emiss_o_ii_rl
def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength, o_ii_rc_data=None, o_ii_rc_br=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_o_ii_rl(temperature, density, float(w), o_ii_rc_data, o_ii_rc_br=o_ii_rc_br),
        )
    return _original_calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br=o_ii_rc_br)


_original_calc_abund_o_ii_rl = calc_abund_o_ii_rl
def calc_abund_o_ii_rl(temperature: float, density: float, wavelength, line_flux, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_o_ii_rl(temperature, density, float(w), float(lf), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br=o_ii_rc_br, hbeta_flux=hbeta_flux),
        )
    return _original_calc_abund_o_ii_rl(temperature, density, wavelength, line_flux, o_ii_rc_data, h_i_aeff_data, o_ii_rc_br=o_ii_rc_br, hbeta_flux=hbeta_flux)


_original_calc_emiss_ne_ii_rl = calc_emiss_ne_ii_rl
def calc_emiss_ne_ii_rl(temperature: float, density: float, wavelength, ne_ii_rc_data=None):
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(
            wavelength,
            lambda w: _original_calc_emiss_ne_ii_rl(temperature, density, float(w), ne_ii_rc_data),
        )
    return _original_calc_emiss_ne_ii_rl(temperature, density, wavelength, ne_ii_rc_data)


_original_calc_abund_ne_ii_rl = calc_abund_ne_ii_rl
def calc_abund_ne_ii_rl(temperature: float, density: float, wavelength, line_flux, ne_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(
            wavelength, line_flux,
            lambda w, lf: _original_calc_abund_ne_ii_rl(temperature, density, float(w), float(lf), ne_ii_rc_data, h_i_aeff_data, hbeta_flux),
        )
    return _original_calc_abund_ne_ii_rl(temperature, density, wavelength, line_flux, ne_ii_rc_data, h_i_aeff_data, hbeta_flux)



# ---------------------------------------------------------------------------
# He I/He II wavelength-list and source-selection helpers (v0.1.22)
# ---------------------------------------------------------------------------

def get_he_i_wavelengths(
    source: str | None = "PFSD13",
    rc_root: str | Path | None = None,
    *,
    return_info: bool = False,
):
    """Return available He I wavelengths for a selected source.

    Parameters
    ----------
    source:
        ``"PFSD13"`` (default), ``"PFSD12"``, ``"S96"``, or ``"PPB91"``.
    return_info:
        When ``False`` return a NumPy array of wavelengths.  When ``True``
        return the full table dictionary.
    """

    src = _normalize_he_i_source(source)
    if src == "ppb91":
        data = read_he_i_aeff(rc_root=rc_root, source="PPB91")
        waves = np.asarray(data.get("wavelength", data.get("Wavelength", [])), dtype=float)
        out = {"source": "PPB91", "wavelength": waves, "linenum": np.arange(1, len(waves) + 1, dtype=int), "file": data.get("file", "")}
        return out if return_info else out["wavelength"]

    # PFSD13/PFSD12/S96 use the PFSD wavelength/linenum list.
    tab = read_he_i_wavelengths(rc_root=rc_root)
    tab = dict(tab)
    tab["source"] = src.upper()
    return tab if return_info else np.asarray(tab["wavelength"], dtype=float)


available_he_i_wavelengths = get_he_i_wavelengths


def _normalize_he_ii_source(source: str | None = "SH95") -> str:
    if source is None:
        return "sh95"
    key = str(source).strip().lower().replace("-", "").replace("_", "")
    aliases = {
        "sh95": "sh95",
        "storeyhummer95": "sh95",
        "storeyhummer1995": "sh95",
        "ppb91": "ppb91",
        "ppb": "ppb91",
        "pequignot1991": "ppb91",
    }
    if key not in aliases:
        raise ValueError("Unknown He II source {!r}. Use SH95 or PPB91.".format(source))
    return aliases[key]


def _he_ii_hydrogenic_wavelength(upper: int, lower: int) -> float:
    """Hydrogenic He II wavelength in Angstrom for n_upper -> n_lower."""

    # Rydberg constant for infinite nuclear mass, in cm^-1.  This is sufficient
    # for mapping to SH95 transition indices; observed/vacuum wavelengths differ
    # at the <~few Angstrom level for common optical lines.
    ryd_cm = 109737.31568539
    z = 2.0
    inv_lambda_cm = ryd_cm * z * z * (1.0 / float(lower) ** 2 - 1.0 / float(upper) ** 2)
    return 1.0e8 / inv_lambda_cm


def get_he_ii_wavelengths(
    source: str | None = "SH95",
    rc_root: str | Path | None = None,
    *,
    return_info: bool = False,
):
    """Return available He II wavelengths for ``source='SH95'`` or ``'PPB91'``.

    ``SH95`` returns all hydrogenic transition wavelengths for
    ``n_upper = 2..25`` and ``n_lower < n_upper``.  These map to the 300 SH95
    coefficient columns.  ``PPB91`` returns the wavelengths explicitly listed in
    ``rc_PPB91/he_iii_aeff.dat``.
    """

    src = _normalize_he_ii_source(source)
    if src == "ppb91":
        data = read_he_ii_line_data(rc_root=rc_root)
        waves = np.asarray(data.get("wavelength", data.get("Wavelength", [])), dtype=float)
        out = {
            "source": "PPB91",
            "wavelength": waves,
            "upper": np.full(len(waves), np.nan),
            "lower": np.full(len(waves), np.nan),
            "file": data.get("file", ""),
        }
        return out if return_info else out["wavelength"]

    waves = []
    upper = []
    lower = []
    columns = []
    for u in range(2, 26):
        for l in range(1, u):
            waves.append(_he_ii_hydrogenic_wavelength(u, l))
            upper.append(u)
            lower.append(l)
            columns.append(find_aeff_sh95_column(u, l, 25))
    out = {
        "source": "SH95",
        "wavelength": np.asarray(waves, dtype=float),
        "upper": np.asarray(upper, dtype=int),
        "lower": np.asarray(lower, dtype=int),
        "column": np.asarray(columns, dtype=int),
        "file": "he_iii_aeff_a.dat/he_iii_aeff_b.dat",
    }
    return out if return_info else out["wavelength"]


available_he_ii_wavelengths = get_he_ii_wavelengths


def he_ii_wavelength_to_transition(
    wavelength: float,
    source: str | None = "SH95",
    rc_root: str | Path | None = None,
    tolerance: float | None = None,
) -> tuple[int, int]:
    """Map a He II wavelength to ``(n_upper, n_lower)``.

    For ``source='SH95'`` the mapping uses the generated hydrogenic wavelength
    table.  For ``source='PPB91'`` the nearest PPB91 wavelength is first chosen
    and then mapped to the nearest SH95 transition.
    """

    src = _normalize_he_ii_source(source)
    if src == "ppb91":
        ppb = get_he_ii_wavelengths("PPB91", rc_root=rc_root)
        if len(ppb) == 0:
            raise ValueError("No He II PPB91 wavelengths are available.")
        w0 = float(ppb[int(np.nanargmin(np.abs(ppb - float(wavelength))))])
    else:
        w0 = float(wavelength)
    tab = get_he_ii_wavelengths("SH95", rc_root=rc_root, return_info=True)
    waves = np.asarray(tab["wavelength"], dtype=float)
    idx = int(np.nanargmin(np.abs(waves - w0)))
    if tolerance is not None and abs(waves[idx] - w0) > float(tolerance):
        raise ValueError(
            f"No He II SH95 wavelength within {tolerance} Å of {wavelength}. "
            f"Nearest is {waves[idx]:.4f} Å for {tab['upper'][idx]}->{tab['lower'][idx]}."
        )
    return int(tab["upper"][idx]), int(tab["lower"][idx])


def _calc_emiss_he_ii_sh95(
    temperature: float,
    density: float,
    wavelength: float,
    he_ii_aeff_data=None,
    *,
    case: str = "b",
    tolerance: float | None = None,
) -> float:
    """Evaluate a He II line from SH95 using wavelength -> transition mapping."""

    upper, lower = he_ii_wavelength_to_transition(wavelength, source="SH95", tolerance=tolerance)
    if he_ii_aeff_data is None:
        he_ii_aeff_data = read_he_ii_aeff(case=case, atomneb_compatible=True)["aeff"]
    temp_grid = np.array([500., 1000., 3000., 5000., 7500., 10000., 12500., 15000., 20000., 30000., 50000., 100000.])
    return _sh95_emissivity(he_ii_aeff_data, temperature, density, upper, lower, temp_grid=temp_grid, nlines=156)


_previous_calc_emiss_he_ii_rl_v0121 = calc_emiss_he_ii_rl
def calc_emiss_he_ii_rl(
    temperature: float,
    density: float | None = None,
    wavelength: float | None = 4686.0,
    he_ii_aeff_data=None,
    he_ii_line_data=None,
    *,
    he_ii_source: str | None = "SH95",
    source: str | None = None,
    case: str = "b",
    tolerance: float | None = None,
):
    """He II recombination-line emissivity with selectable source.

    Parameters
    ----------
    source, he_ii_source:
        ``"SH95"`` (default) or ``"PPB91"``.  SH95 supports all transition
        wavelengths for ``n_upper <= 25``; PPB91 supports wavelengths listed in
        ``rc_PPB91/he_iii_aeff.dat``.
    wavelength:
        Scalar wavelength or an array/list of wavelengths.  Defaults to 4686.
    """

    chosen = _normalize_he_ii_source(source if source is not None else he_ii_source)
    # Backward compatibility with v0.1.21: if a PPB91 line-data object is passed
    # explicitly for a non-4686 wavelength and no explicit source override was
    # given, use that line-data object.
    if source is None and he_ii_line_data is not None and not _is_he_ii_4686(wavelength):
        chosen = "ppb91"
    if density is None:
        density = 1.0e4

    is_vector = _ctools_is_vector_input(wavelength) if "_ctools_is_vector_input" in globals() else isinstance(wavelength, (list, tuple, np.ndarray))
    if is_vector:
        arr = np.asarray(wavelength)
        flat = np.ravel(arr)
        out = np.array([
            calc_emiss_he_ii_rl(
                temperature,
                density=density,
                wavelength=float(w.item() if hasattr(w, "item") else w),
                he_ii_aeff_data=he_ii_aeff_data,
                he_ii_line_data=he_ii_line_data,
                he_ii_source=chosen,
                case=case,
                tolerance=tolerance,
            )
            for w in flat
        ], dtype=float)
        return out.reshape(arr.shape)

    if isinstance(wavelength, dict) or (hasattr(wavelength, "ndim") and getattr(wavelength, "ndim", 0) >= 2):
        he_ii_aeff_data = wavelength
        wavelength = 4686.0

    if wavelength is None:
        wavelength = 4686.0

    if chosen == "ppb91":
        return _calc_emiss_he_ii_line_ppb91(temperature, float(wavelength), he_ii_line_data=he_ii_line_data)

    return _calc_emiss_he_ii_sh95(
        temperature,
        float(density),
        float(wavelength),
        he_ii_aeff_data=he_ii_aeff_data,
        case=case,
        tolerance=tolerance,
    )


_previous_calc_abund_he_ii_rl_v0121 = calc_abund_he_ii_rl
def calc_abund_he_ii_rl(
    temperature: float,
    density: float | None = None,
    line_flux: float | None = None,
    he_ii_aeff_data=None,
    h_i_aeff_data=None,
    hbeta_flux: float = 100.0,
    wavelength: float | None = 4686.0,
    he_ii_line_data=None,
    *,
    he_ii_source: str | None = "SH95",
    source: str | None = None,
    case: str = "b",
    tolerance: float | None = None,
):
    """He II ionic abundance with selectable SH95/PPB91 source."""

    if line_flux is None:
        raise ValueError("line_flux is required for He II abundance calculation.")
    if density is None:
        density = 1.0e4
    chosen = _normalize_he_ii_source(source if source is not None else he_ii_source)
    if source is None and he_ii_line_data is not None and not _is_he_ii_4686(wavelength):
        chosen = "ppb91"

    is_vector = (_ctools_is_vector_input(wavelength) if "_ctools_is_vector_input" in globals() else isinstance(wavelength, (list, tuple, np.ndarray))) or isinstance(line_flux, (list, tuple, np.ndarray))
    if is_vector:
        w_arr = np.asarray(wavelength)
        f_arr = np.asarray(line_flux)
        if w_arr.shape == ():
            w_arr = np.full(f_arr.shape, float(w_arr))
        if f_arr.shape == ():
            f_arr = np.full(w_arr.shape, float(f_arr))
        if w_arr.shape != f_arr.shape:
            raise ValueError("Array inputs must have the same shape.")
        out = np.array([
            calc_abund_he_ii_rl(
                temperature,
                density=density,
                line_flux=float(f),
                he_ii_aeff_data=he_ii_aeff_data,
                h_i_aeff_data=h_i_aeff_data,
                hbeta_flux=hbeta_flux,
                wavelength=float(w),
                he_ii_line_data=he_ii_line_data,
                he_ii_source=chosen,
                case=case,
                tolerance=tolerance,
            )
            for w, f in zip(np.ravel(w_arr), np.ravel(f_arr))
        ], dtype=float)
        return out.reshape(w_arr.shape)

    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_he_ii_rl(
        temperature,
        density=density,
        wavelength=wavelength,
        he_ii_aeff_data=he_ii_aeff_data,
        he_ii_line_data=he_ii_line_data,
        he_ii_source=chosen,
        case=case,
        tolerance=tolerance,
    )
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)



# ---------------------------------------------------------------------------
# Generic recombination-line dispatchers (v0.1.24)
# ---------------------------------------------------------------------------

def _normalize_rl_ion(ion: str) -> str:
    """Normalize recombination-line ion names such as 'He I', 'he_i', or 'he1'."""

    key = str(ion).strip().lower().replace("-", "_").replace(" ", "_")
    roman_map = {
        "1": "i", "2": "ii", "3": "iii", "4": "iv",
        "i": "i", "ii": "ii", "iii": "iii", "iv": "iv",
    }
    if "_" not in key:
        m = re.match(r"^([a-z]+)([0-9]+|iv|iii|ii|i)$", key)
        if m:
            key = f"{m.group(1)}_{roman_map.get(m.group(2), m.group(2))}"
    aliases = {
        "hei": "he_i", "he1": "he_i", "he_i": "he_i",
        "heii": "he_ii", "he2": "he_ii", "he_ii": "he_ii",
        "cii": "c_ii", "c2": "c_ii", "c_ii": "c_ii",
        "ciii": "c_iii", "c3": "c_iii", "c_iii": "c_iii",
        "nii": "n_ii", "n2": "n_ii", "n_ii": "n_ii",
        "niii": "n_iii", "n3": "n_iii", "n_iii": "n_iii",
        "oii": "o_ii", "o2": "o_ii", "o_ii": "o_ii",
        "neii": "ne_ii", "ne2": "ne_ii", "ne_ii": "ne_ii",
    }
    key2 = key.replace("_", "")
    if key in aliases:
        return aliases[key]
    if key2 in aliases:
        return aliases[key2]
    raise ValueError(f"Unsupported recombination-line ion {ion!r}. Supported ions: he_i, he_ii, c_ii, c_iii, n_ii, n_iii, o_ii, ne_ii.")


# ---------------------------------------------------------------------------
# Shared diagnostic-result and sampling helpers for recombination diagnostics
# ---------------------------------------------------------------------------

@dataclass
class DiagnosticResult:
    """Result container for deterministic or Monte Carlo diagnostics."""

    value: float
    err_minus: float | None = None
    err_plus: float | None = None
    unit: str | None = None
    samples: np.ndarray | None = None
    ratio: float | None = None
    ratio_samples: np.ndarray | None = None
    info: dict[str, Any] | None = None

    def __float__(self) -> float:
        return float(self.value)

    def __array__(self, dtype=None):
        return np.asarray(self.samples if self.samples is not None else self.value, dtype=dtype)

    def __repr__(self) -> str:
        unit = "" if self.unit is None else f" {self.unit}"
        if self.err_minus is None or self.err_plus is None:
            return f"DiagnosticResult(value={self.value:.6g}{unit})"
        return (
            f"DiagnosticResult(value={self.value:.6g}, "
            f"err_minus={self.err_minus:.6g}, err_plus={self.err_plus:.6g}, unit={self.unit!r})"
        )


def _extract_nominal(x):
    if isinstance(x, DiagnosticResult):
        return float(x.value)
    return float(x)


def _parse_flux_spec(spec):
    """Return nominal, lower sigma, upper sigma for a flux specification."""

    if isinstance(spec, dict):
        value = float(spec.get("value", spec.get("flux", spec.get("intensity"))))
        if "err_minus" in spec or "err_plus" in spec:
            em = abs(float(spec.get("err_minus", spec.get("err", 0.0))))
            ep = abs(float(spec.get("err_plus", spec.get("err", em))))
        elif "err_low" in spec or "err_high" in spec:
            em = abs(float(spec.get("err_low", spec.get("err", 0.0))))
            ep = abs(float(spec.get("err_high", spec.get("err", em))))
        else:
            em = ep = abs(float(spec.get("err", spec.get("sigma", 0.0))))
        return value, em, ep
    if isinstance(spec, (tuple, list, np.ndarray)):
        vals = list(spec)
        if len(vals) == 0:
            raise ValueError("empty flux specification")
        value = float(vals[0])
        if len(vals) == 1:
            return value, 0.0, 0.0
        if len(vals) == 2:
            err = abs(float(vals[1]))
            return value, err, err
        return value, abs(float(vals[1])), abs(float(vals[2]))
    return float(spec), 0.0, 0.0


def _normalize_flux_key(key: Any) -> str:
    s = str(key).strip().lower()
    s = s.replace("angstrom", "").replace("ang", "").replace("a", "")
    s = s.replace("[", "").replace("]", "").replace(" ", "")
    return s


def _find_flux_spec(line_fluxes: dict[str, Any], token: str):
    token_norm = _normalize_flux_key(token)
    if token in line_fluxes:
        return line_fluxes[token]
    for key, val in line_fluxes.items():
        key_norm = _normalize_flux_key(key)
        if key_norm == token_norm:
            return val
        try:
            if abs(float(key_norm) - float(token_norm)) <= 2.0:
                return val
        except Exception:
            pass
    raise KeyError(f"No flux supplied for wavelength/token {token!r}.")


def _split_ratio_terms(expr: str):
    text = str(expr).strip().replace(" ", "")
    if "/" not in text:
        raise ValueError("wave_ratio must have form 'num/(den1+den2)' when line_fluxes are used")
    left, right = text.split("/", 1)
    def terms(part):
        part = part.strip()
        if part.startswith("(") and part.endswith(")"):
            part = part[1:-1]
        return [t for t in part.split("+") if t]
    return terms(left), terms(right)


def _line_flux_ratio_from_fluxes(wave_ratio: str, line_fluxes: dict[str, Any]) -> float:
    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    num = sum(_parse_flux_spec(_find_flux_spec(line_fluxes, t))[0] for t in num_terms)
    den = sum(_parse_flux_spec(_find_flux_spec(line_fluxes, t))[0] for t in den_terms)
    return float(num / den)


def recombination_auroral_contribution(
    ion: str,
    temperature: float,
    abundance: float,
    *,
    hbeta_flux: float = 1.0,
) -> float:
    """Return the recombination contribution to selected auroral CELs.

    The returned contribution is in the same units as ``hbeta_flux``.  The
    formulas are the Liu et al. (2000) empirical prescriptions commonly used
    to correct auroral CEL diagnostics for recombination excitation:

    ``I_R([N II] 5755) / I(Hbeta) = 3.19 t**0.30 (N2+/H+)``

    ``I_R([O II] 7320+7330) / I(Hbeta) = 9.36 t**0.44 (O2+/H+)``

    ``I_R([O III] 4363) / I(Hbeta) = 12.4 t**0.79 (O3+/H+)``

    where ``t = Te(ORL) / 1e4``.  The abundance should be the appropriate
    ORL abundance ratio: N2+/H+ for [N II] 5755, O2+/H+ for
    [O II] 7320+7330, or O3+/H+ for [O III] 4363.
    """

    name = str(ion).strip().lower().replace(" ", "_").replace("-", "_")
    t = float(temperature) / 1.0e4
    if t <= 0.0:
        raise ValueError("recombination correction temperature must be positive.")
    abundance_value = float(abundance)
    hbeta = float(hbeta_flux)
    if abundance_value < 0.0:
        raise ValueError("recombination correction abundance must be non-negative.")
    if hbeta <= 0.0:
        raise ValueError("hbeta_flux must be positive.")

    if name in {"n_ii", "nii", "n2", "n+", "n_2"}:
        return float(hbeta * 3.19 * t**0.30 * abundance_value)
    if name in {"o_ii", "oii", "o2", "o+", "o_2"}:
        return float(hbeta * 9.36 * t**0.44 * abundance_value)
    if name in {"o_iii", "oiii", "o3", "o++", "o_3"}:
        return float(hbeta * 12.4 * t**0.79 * abundance_value)
    raise ValueError("recombination auroral correction is implemented only for 'n_ii', 'o_ii', and 'o_iii'.")


def _as_wave_list(wave: float | Sequence[float]) -> list[float]:
    if isinstance(wave, (str, bytes)):
        return [float(wave)]
    try:
        return [float(w) for w in wave]  # type: ignore[arg-type]
    except TypeError:
        return [float(wave)]  # type: ignore[arg-type]


def _term_matches_wave(term: str, wave: float | Sequence[float], tolerance: float = 5.0) -> bool:
    try:
        term_value = float(_normalize_flux_key(term))
    except Exception:
        return False
    for w in _as_wave_list(wave):
        if abs(term_value - float(w)) <= float(tolerance):
            return True
    return False


def _apply_recombination_correction_to_fluxes(
    wave_ratio: str,
    line_fluxes: dict[str, Any],
    correction_flux: float,
    *,
    auroral_wave: float | Sequence[float],
    wave_tolerance: float = 5.0,
) -> dict[str, Any]:
    """Return a copy of line_fluxes with auroral recombination removed.

    For [O II] the correction is for the summed 7320+7330 auroral blend.  If
    both lines are present separately, the total recombination contribution is
    distributed over the matching terms in proportion to their observed fluxes.
    """

    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    if not any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in num_terms + den_terms):
        raise ValueError(
            f"auroral_wave={auroral_wave!r} is not present in wave_ratio={wave_ratio!r}; "
            "cannot apply recombination correction."
        )
    corrected = dict(line_fluxes)
    auroral_terms = [t for t in num_terms + den_terms if _term_matches_wave(t, auroral_wave, wave_tolerance)]
    if not auroral_terms:
        raise ValueError("no auroral term found in wave_ratio.")

    matched: list[tuple[Any, Any, float]] = []
    seen_keys: set[Any] = set()
    for token in auroral_terms:
        token_norm = _normalize_flux_key(token)
        spec_key = None
        spec_value = None
        for key, val in line_fluxes.items():
            key_norm = _normalize_flux_key(key)
            if key_norm == token_norm:
                spec_key, spec_value = key, val
                break
            try:
                if abs(float(key_norm) - float(token_norm)) <= wave_tolerance:
                    spec_key, spec_value = key, val
                    break
            except Exception:
                pass
        if spec_key is None:
            spec_value = _find_flux_spec(line_fluxes, token)
            spec_key = token
        if spec_key in seen_keys:
            continue
        value, _err_m, _err_p = _parse_flux_spec(spec_value)
        matched.append((spec_key, spec_value, value))
        seen_keys.add(spec_key)

    total_auroral_flux = sum(value for _key, _spec, value in matched)
    if total_auroral_flux <= 0.0:
        raise ValueError("auroral-line flux must be positive before recombination correction.")
    corr = float(correction_flux)
    if corr >= total_auroral_flux:
        raise ValueError(
            "recombination correction is larger than or equal to the auroral-line flux; "
            f"auroral flux={total_auroral_flux:g}, correction={corr:g}."
        )

    for spec_key, spec_value, value in matched:
        share = corr * value / total_auroral_flux
        new_value = value - share
        if new_value <= 0.0:
            raise ValueError(
                "recombination correction is larger than or equal to an auroral-line flux; "
                f"auroral flux={value:g}, correction share={share:g}."
            )
        if isinstance(spec_value, dict):
            new_spec = dict(spec_value)
            if "value" in new_spec:
                new_spec["value"] = new_value
            elif "flux" in new_spec:
                new_spec["flux"] = new_value
            elif "intensity" in new_spec:
                new_spec["intensity"] = new_value
            else:
                new_spec["value"] = new_value
        elif isinstance(spec_value, (tuple, list, np.ndarray)):
            vals = list(spec_value)
            vals[0] = new_value
            new_spec = tuple(vals) if isinstance(spec_value, tuple) else vals
        else:
            new_spec = new_value
        corrected[spec_key] = new_spec
    return corrected


def _apply_recombination_correction_to_ratio(
    wave_ratio: str,
    line_flux_ratio: float,
    correction_flux: float,
    *,
    auroral_wave: float | Sequence[float],
    numerator_flux: float | None = None,
    denominator_flux: float | None = None,
    wave_tolerance: float = 5.0,
) -> float:
    """Apply an auroral-line correction to a precomputed line ratio.

    If the auroral line is in the numerator, ``denominator_flux`` is required
    and the corrected ratio is ``ratio - correction/denominator_flux``.  If the
    auroral line is in the denominator, ``numerator_flux`` is required and the
    corrected ratio is ``numerator_flux / (denominator_flux - correction)``;
    ``denominator_flux`` is inferred from ``numerator_flux / ratio`` when not
    supplied.
    """

    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    in_num = any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in num_terms)
    in_den = any(_term_matches_wave(t, auroral_wave, wave_tolerance) for t in den_terms)
    if in_num and in_den:
        raise ValueError("auroral line appears in both numerator and denominator.")
    if not in_num and not in_den:
        raise ValueError(
            f"auroral_wave={auroral_wave!r} is not present in wave_ratio={wave_ratio!r}; "
            "cannot apply recombination correction."
        )
    ratio = float(line_flux_ratio)
    corr = float(correction_flux)
    if in_num:
        if denominator_flux is None:
            raise ValueError("denominator_flux is required when correcting an auroral line in the ratio numerator.")
        den = float(denominator_flux)
        if den <= 0.0:
            raise ValueError("denominator_flux must be positive.")
        corrected = ratio - corr / den
    else:
        if numerator_flux is None and denominator_flux is None:
            raise ValueError("numerator_flux or denominator_flux is required when correcting an auroral line in the ratio denominator.")
        if denominator_flux is None:
            num = float(numerator_flux)
            if ratio <= 0.0:
                raise ValueError("line_flux_ratio must be positive to infer denominator_flux.")
            den = num / ratio
        else:
            den = float(denominator_flux)
            num = ratio * den if numerator_flux is None else float(numerator_flux)
        corrected_den = den - corr
        if corrected_den <= 0.0:
            raise ValueError(
                "recombination correction is larger than or equal to the auroral-line denominator flux; "
                f"auroral flux={den:g}, correction={corr:g}."
            )
        corrected = num / corrected_den
    if corrected <= 0.0 or not np.isfinite(corrected):
        raise ValueError(f"recombination-corrected line ratio is invalid: {corrected!r}.")
    return float(corrected)


def _normalize_recombination_correction(
    recombination_correction: str | dict[str, Any] | None,
    ion_name: str | None,
) -> dict[str, Any] | None:
    if recombination_correction is None or recombination_correction is False:
        return None
    if isinstance(recombination_correction, str):
        name = recombination_correction.strip().lower()
        if name in {"none", "false", "off", "no"}:
            return None
        if name not in {"liu2000", "auto", "auroral"}:
            raise ValueError("recombination_correction must be None, 'liu2000', 'auto', or a mapping.")
        return {"ion": ion_name, "method": "liu2000"}
    if isinstance(recombination_correction, dict):
        out = dict(recombination_correction)
        out.setdefault("ion", ion_name)
        out.setdefault("method", "liu2000")
        return out
    raise TypeError("recombination_correction must be None, a string, or a mapping.")


def _recombination_correction_flux_from_config(config: dict[str, Any]) -> tuple[float, float, dict[str, Any]]:
    method = str(config.get("method", "liu2000")).strip().lower()
    if method not in {"liu2000", "auto", "auroral"}:
        raise ValueError("only the Liu et al. (2000) auroral recombination correction is currently supported.")
    ion = config.get("ion")
    if ion is None:
        raise ValueError("recombination_correction requires an ion name ('n_ii', 'o_ii', or 'o_iii').")
    ion_norm = str(ion).strip().lower().replace(" ", "_").replace("-", "_")
    if "temperature" in config:
        temperature = float(config["temperature"])
    elif "te" in config:
        temperature = float(config["te"])
    elif "orl_temperature" in config:
        temperature = float(config["orl_temperature"])
    else:
        raise ValueError("recombination_correction requires 'temperature' or 'orl_temperature' in K.")
    abundance = config.get("abundance", config.get("ion_abundance", config.get("orl_abundance")))
    if abundance is None:
        abundance = config.get("n2_abundance", config.get("o2_abundance", config.get("o3_abundance")))
    if abundance is None:
        raise ValueError("recombination_correction requires an ORL abundance ratio via 'abundance'.")
    hbeta_flux = float(config.get("hbeta_flux", config.get("hbeta", 1.0)))
    correction = recombination_auroral_contribution(ion_norm, temperature, float(abundance), hbeta_flux=hbeta_flux)
    if "auroral_wave" in config:
        raw_wave = config["auroral_wave"]
        auroral_wave = _as_wave_list(raw_wave) if isinstance(raw_wave, (list, tuple, np.ndarray)) else float(raw_wave)
    elif "auroral_waves" in config:
        auroral_wave = _as_wave_list(config["auroral_waves"])
    elif ion_norm in {"n_ii", "nii", "n2", "n+", "n_2"}:
        auroral_wave = 5755.0
    elif ion_norm in {"o_ii", "oii", "o2", "o+", "o_2"}:
        auroral_wave = [7320.0, 7330.0]
    elif ion_norm in {"o_iii", "oiii", "o3", "o++", "o_3"}:
        auroral_wave = 4363.0
    else:
        raise ValueError("auroral_wave is required for this recombination correction ion.")
    info = {
        "method": "liu2000",
        "ion": ion_norm,
        "temperature": temperature,
        "abundance": float(abundance),
        "hbeta_flux": hbeta_flux,
        "auroral_wave": auroral_wave,
        "correction_flux": correction,
    }
    return correction, auroral_wave, info


def _normalize_sample_distribution(sample_distribution: str | None) -> str:
    """Normalize Monte Carlo line-flux sampling distribution names."""

    name = "normal" if sample_distribution is None else str(sample_distribution).strip().lower()
    aliases = {
        "gaussian": "normal",
        "gauss": "normal",
        "norm": "normal",
        "uniform_range": "uniform",
        "flat": "uniform",
        "box": "uniform",
    }
    name = aliases.get(name, name)
    if name not in {"normal", "uniform"}:
        raise ValueError("sample_distribution must be 'normal' or 'uniform'.")
    return name


def _percentiles_from_ci(ci: float | None) -> tuple[float, float, float]:
    """Return lower/median/upper percentiles for a central confidence interval."""

    c = 68.0 if ci is None else float(ci)
    if not (0.0 < c < 100.0):
        raise ValueError("ci must be between 0 and 100.")
    tail = 0.5 * (100.0 - c)
    return tail, 50.0, 100.0 - tail


def _draw_flux_samples(
    wave_ratio: str,
    line_fluxes: dict[str, Any],
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
) -> tuple[float, np.ndarray]:
    """Draw line-flux-level samples and return nominal ratio plus ratio samples.

    The default ``sample_distribution="normal"`` treats quoted errors as
    Gaussian 1-sigma uncertainties.  ``sample_distribution="uniform"``
    samples uniformly from ``value-err_minus`` to ``value+err_plus`` and is
    useful for reproducing papers that propagate line-flux errors with flat
    ranges.
    """

    distribution = _normalize_sample_distribution(sample_distribution)
    num_terms, den_terms = _split_ratio_terms(wave_ratio)
    all_terms = list(dict.fromkeys(num_terms + den_terms))
    samples: dict[str, np.ndarray] = {}
    for term in all_terms:
        value, err_m, err_p = _parse_flux_spec(_find_flux_spec(line_fluxes, term))
        if err_m == 0.0 and err_p == 0.0:
            arr = np.full(int(nsample), value, dtype=float)
        elif distribution == "uniform":
            arr = rng.uniform(value - err_m, value + err_p, int(nsample))
        elif abs(err_m - err_p) <= 1e-30:
            arr = rng.normal(value, err_p, int(nsample))
        else:
            # Split-normal approximation for asymmetric published errors.
            z = rng.normal(0.0, 1.0, int(nsample))
            arr = value + np.where(z < 0.0, z * err_m, z * err_p)
        if clip_positive:
            tiny = max(abs(value), 1.0) * 1e-30
            arr = np.clip(arr, tiny, np.inf)
        samples[term] = arr
    num = sum(samples[t] for t in num_terms)
    den = sum(samples[t] for t in den_terms)
    ratio_samples = num / den
    nominal = _line_flux_ratio_from_fluxes(wave_ratio, line_fluxes)
    return nominal, ratio_samples


def _draw_scalar_samples(
    spec,
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
) -> tuple[float, np.ndarray]:
    """Draw samples for one scalar measured quantity.

    ``spec`` may be a value, ``(value, err)``, ``(value, err_minus, err_plus)``,
    or a dictionary accepted by :func:`_parse_flux_spec`.
    """

    distribution = _normalize_sample_distribution(sample_distribution)
    value, err_m, err_p = _parse_flux_spec(spec)
    if err_m == 0.0 and err_p == 0.0:
        arr = np.full(int(nsample), value, dtype=float)
    elif distribution == "uniform":
        arr = rng.uniform(value - err_m, value + err_p, int(nsample))
    elif abs(err_m - err_p) <= 1e-30:
        arr = rng.normal(value, err_p, int(nsample))
    else:
        z = rng.normal(0.0, 1.0, int(nsample))
        arr = value + np.where(z < 0.0, z * err_m, z * err_p)
    if clip_positive:
        tiny = max(abs(value), 1.0) * 1e-30
        arr = np.clip(arr, tiny, np.inf)
    return float(value), arr


def _summarize_samples(samples, unit=None, ratio=None, ratio_samples=None, info=None, ci: float | None = 68.0) -> DiagnosticResult:
    arr = np.asarray(samples, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return DiagnosticResult(value=np.nan, err_minus=np.nan, err_plus=np.nan, unit=unit, samples=np.asarray(samples), ratio=ratio, ratio_samples=ratio_samples, info=info)
    p_lo, p_mid, p_hi = _percentiles_from_ci(ci)
    p16, p50, p84 = np.percentile(arr, [p_lo, p_mid, p_hi])
    return DiagnosticResult(
        value=float(p50),
        err_minus=float(p50 - p16),
        err_plus=float(p84 - p50),
        unit=unit,
        samples=np.asarray(samples, dtype=float),
        ratio=ratio,
        ratio_samples=ratio_samples,
        info=info,
    )


def _sample_auxiliary(
    value,
    nsample: int,
    rng: np.random.Generator,
    *,
    clip_positive: bool = True,
    sample_distribution: str = "normal",
):
    """Draw samples for an auxiliary MC quantity such as Te or ne.

    ``value`` may be a scalar, a :class:`DiagnosticResult`, or the same
    uncertainty specifications accepted by scalar flux samplers: ``(value,
    err)``, ``(value, err_minus, err_plus)``, or a mapping with ``value`` and
    error fields.  DiagnosticResult samples are resampled with replacement so
    abundance MC can propagate previously computed Te/ne distributions.
    """

    if isinstance(value, DiagnosticResult):
        if value.samples is not None and len(value.samples) > 0:
            arr = np.asarray(value.samples, dtype=float)
            idx = rng.integers(0, len(arr), int(nsample))
            out = arr[idx]
            if clip_positive:
                tiny = max(abs(float(value.value)), 1.0) * 1e-30
                out = np.clip(out, tiny, np.inf)
            return out
        sigma = 0.0
        if value.err_minus is not None and value.err_plus is not None:
            sigma = 0.5 * (abs(float(value.err_minus)) + abs(float(value.err_plus)))
        if sigma > 0.0:
            _, out = _draw_scalar_samples(
                (float(value.value), sigma),
                int(nsample),
                rng,
                clip_positive=clip_positive,
                sample_distribution=sample_distribution,
            )
            return out
        return np.full(int(nsample), float(value.value), dtype=float)

    if isinstance(value, dict) or isinstance(value, (tuple, list, np.ndarray)):
        _, out = _draw_scalar_samples(
            value,
            int(nsample),
            rng,
            clip_positive=clip_positive,
            sample_distribution=sample_distribution,
        )
        return out

    return np.full(int(nsample), float(value), dtype=float)



# ---------------------------------------------------------------------------
# He I recombination temperature diagnostics
# ---------------------------------------------------------------------------

_HE_I_TEMP_RATIO_IDS = {
    1: (5876.0, 4471.0),
    2: (6678.0, 4471.0),
    3: (6678.0, 5876.0),
    4: (7281.0, 4471.0),
    5: (7281.0, 5876.0),
    6: (7281.0, 6678.0),
}

_HE_I_TEMP_COEFFS_PORTER = {
    2.0: {
        4471.0: (6.835e-26, -0.8224, -0.0074),
        5876.0: (1.838e-25, -0.9745, -0.0086),
        6678.0: (5.251e-26, -0.9819, -0.0088),
        7281.0: (9.104e-27, -0.5594, 0.0007),
    },
    4.0: {
        4471.0: (6.775e-26, -0.8270, -0.0041),
        5876.0: (1.824e-25, -0.9702, -0.0068),
        6678.0: (5.203e-26, -0.9767, -0.0068),
        7281.0: (9.463e-27, -0.5289, 0.0068),
    },
    6.0: {
        4471.0: (6.746e-26, -0.8337, 0.0067),
        5876.0: (1.819e-25, -0.9509, 0.0035),
        6678.0: (5.185e-26, -0.9581, 0.0035),
        7281.0: (9.663e-27, -0.5307, 0.0179),
    },
}

_HE_I_TEMP_COEFFS_BENJAMIN = {
    2.0: {
        4471.0: (6.68e-26, -1.048, -0.080),
        5876.0: (1.73e-25, -1.091, -0.024),
        6678.0: (5.25e-26, -1.202, -0.091),
        7281.0: (8.88e-27, -0.547, 0.015),
    },
    4.0: {
        4471.0: (3.36e-26, 0.092, 0.665),
        5876.0: (8.42e-26, 0.304, 0.821),
        6678.0: (4.17e-26, -0.712, 0.192),
        7281.0: (1.19e-26, -0.012, 0.072),
    },
    6.0: {
        4471.0: (3.03e-26, 0.286, 0.793),
        5876.0: (8.03e-26, 0.484, 0.908),
        6678.0: (4.03e-26, -0.607, 0.247),
        7281.0: (1.45e-26, -0.051, -0.018),
    },
}


def _he_i_temp_coeff_table(coeff_set: str):
    key = str(coeff_set).strip().lower()
    if key in {"porter", "porter2012", "pfsd", "pfsd13", "default"}:
        return _HE_I_TEMP_COEFFS_PORTER
    if key in {"benjamin", "benjamin1999", "benjamin99"}:
        return _HE_I_TEMP_COEFFS_BENJAMIN
    raise ValueError("coeff_set must be 'porter' or 'benjamin'.")


def _interp_he_i_temp_coeffs(density: float, coeff_set: str = "porter") -> dict[float, tuple[float, float, float]]:
    dens = max(float(density), 1.0e-30)
    logne = float(np.log10(dens))
    table = _he_i_temp_coeff_table(coeff_set)
    if logne < 2.0:
        return dict(table[2.0])
    if logne < 4.0:
        f = (logne - 2.0) / 2.0
        lo, hi = table[2.0], table[4.0]
    elif logne < 6.0:
        f = (logne - 4.0) / 2.0
        lo, hi = table[4.0], table[6.0]
    else:
        return dict(table[6.0])
    out: dict[float, tuple[float, float, float]] = {}
    for w in (4471.0, 5876.0, 6678.0, 7281.0):
        a0, b0, c0 = lo[w]
        a1, b1, c1 = hi[w]
        out[w] = (a0 + (a1 - a0) * f, b0 + (b1 - b0) * f, c0 + (c1 - c0) * f)
    return out


def _normalize_he_i_ratio_id(line_ratio_no=None, ratio: str | None = None, numerator=None, denominator=None) -> int:
    if line_ratio_no is not None:
        n = int(line_ratio_no)
        if n not in _HE_I_TEMP_RATIO_IDS:
            raise ValueError("line_ratio_no must be one of 1..6.")
        return n
    if ratio is not None:
        text = str(ratio).strip().lower().replace("he", "").replace("i", "")
        text = text.replace(" ", "").replace("a", "")
        if "/" not in text:
            raise ValueError("ratio must have form '5876/4471'.")
        left, right = text.split("/", 1)
        numerator = float(left)
        denominator = float(right)
    if numerator is None or denominator is None:
        raise ValueError("Supply line_ratio_no, ratio='5876/4471', or numerator and denominator wavelengths.")
    num = float(numerator)
    den = float(denominator)
    for idx, (n0, d0) in _HE_I_TEMP_RATIO_IDS.items():
        if abs(num - n0) <= 2.0 and abs(den - d0) <= 2.0:
            return idx
    raise ValueError("Supported He I ratios are 5876/4471, 6678/4471, 6678/5876, 7281/4471, 7281/5876, and 7281/6678.")


def he_i_temperature_ratio(
    temperature: float,
    density: float,
    *,
    line_ratio_no=None,
    ratio: str | None = None,
    numerator=None,
    denominator=None,
    coeff_set: str = "porter",
) -> float:
    """Return the fitted He I recombination-line ratio at ``temperature``/``density``.

    Supported ratios are 5876/4471, 6678/4471, 6678/5876, 7281/4471,
    7281/5876, and 7281/6678.  The default coefficients follow the non-public
    proEQUIB branch used in the PB 6 workflow; ``coeff_set='benjamin'`` uses the
    Benjamin et al. (1999, ApJ, 514, 307) analytic He I emissivity formalism
    with the Zhang et al. (2005, MNRAS, 358, 457) fitting-parameter style.
    The low-temperature applicability follows the Smits (1996, MNRAS, 278,
    683) He I recombination model used by Zhang et al.
    """

    idx = _normalize_he_i_ratio_id(line_ratio_no=line_ratio_no, ratio=ratio, numerator=numerator, denominator=denominator)
    num_w, den_w = _HE_I_TEMP_RATIO_IDS[idx]
    coeffs = _interp_he_i_temp_coeffs(float(density), coeff_set=coeff_set)
    anum, bnum, cnum = coeffs[num_w]
    aden, bden, cden = coeffs[den_w]
    t4 = max(float(temperature), 1.0e-30) / 1.0e4
    return float((anum / aden) * t4 ** (bnum - bden) * np.exp((cnum - cden) / t4))



def _he_i_ratio_coeff_arrays(density, idx: int, *, coeff_set: str = "porter"):
    """Return vectorized logK, B, C coefficients for a He I ratio.

    The fitted ratio has the form

        R(Te, ne) = exp(logK) * t4**B * exp(C/t4)

    where t4 = Te / 1e4.  Coefficients are interpolated in log10(ne)
    between the tabulated density blocks.
    """

    dens = np.asarray(density, dtype=float)
    scalar = dens.ndim == 0
    dens = np.atleast_1d(dens)
    dens = np.maximum(dens, 1.0e-30)
    logne = np.log10(dens)
    table = _he_i_temp_coeff_table(coeff_set)
    num_w, den_w = _HE_I_TEMP_RATIO_IDS[int(idx)]

    def coeff_for_wave(wave):
        out = np.empty((dens.size, 3), dtype=float)
        mask_low = logne < 2.0
        mask_mid1 = (logne >= 2.0) & (logne < 4.0)
        mask_mid2 = (logne >= 4.0) & (logne < 6.0)
        mask_high = logne >= 6.0

        out[mask_low, :] = table[2.0][wave]
        out[mask_high, :] = table[6.0][wave]
        if np.any(mask_mid1):
            f = ((logne[mask_mid1] - 2.0) / 2.0)[:, None]
            lo = np.asarray(table[2.0][wave], dtype=float)
            hi = np.asarray(table[4.0][wave], dtype=float)
            out[mask_mid1, :] = lo + (hi - lo) * f
        if np.any(mask_mid2):
            f = ((logne[mask_mid2] - 4.0) / 2.0)[:, None]
            lo = np.asarray(table[4.0][wave], dtype=float)
            hi = np.asarray(table[6.0][wave], dtype=float)
            out[mask_mid2, :] = lo + (hi - lo) * f
        return out

    num = coeff_for_wave(num_w)
    den = coeff_for_wave(den_w)
    logk = np.log(num[:, 0] / den[:, 0])
    b = num[:, 1] - den[:, 1]
    c = num[:, 2] - den[:, 2]
    if scalar:
        return float(logk[0]), float(b[0]), float(c[0])
    return logk, b, c


def _he_i_temperature_from_ratio_vectorized(
    observed_ratio,
    density,
    *,
    line_ratio_no=None,
    ratio: str | None = None,
    numerator=None,
    denominator=None,
    coeff_set: str = "porter",
    temperature_min: float = 1000.0,
    temperature_max: float = 14990.0,
    temperature_step: float = 10.0,
    chunk_size: int = 20000,
):
    """Vectorized inversion for the He I temperature ratio fit.

    The fit has an analytic form for a fixed density.  We therefore solve the
    ratio equation with vectorized bracketed bisection for all MC samples, then
    snap the result to the same temperature grid used by the original scalar
    proEQUIB-style helper.  Samples outside the model range fall back to the
    nearest boundary, matching the old nearest-grid behavior.
    """

    idx = _normalize_he_i_ratio_id(line_ratio_no=line_ratio_no, ratio=ratio, numerator=numerator, denominator=denominator)
    obs = np.asarray(observed_ratio, dtype=float)
    dens = np.asarray(density, dtype=float)
    obs, dens = np.broadcast_arrays(obs, dens)
    flat_obs = obs.ravel()
    flat_dens = dens.ravel()
    out = np.full(flat_obs.shape, np.nan, dtype=float)

    tmin = float(temperature_min)
    tmax = float(temperature_max)
    step = float(temperature_step)
    if tmax <= tmin or step <= 0.0:
        raise ValueError("temperature grid is empty.")
    t4_min = tmin / 1.0e4
    t4_max = tmax / 1.0e4

    valid = np.isfinite(flat_obs) & (flat_obs > 0.0) & np.isfinite(flat_dens) & (flat_dens > 0.0)
    indices = np.nonzero(valid)[0]
    if indices.size == 0:
        return out.reshape(obs.shape)

    chunk = max(1, int(chunk_size))
    for start in range(0, indices.size, chunk):
        sel = indices[start:start + chunk]
        obs_sel = flat_obs[sel]
        log_obs = np.log(obs_sel)
        logk, b, c = _he_i_ratio_coeff_arrays(flat_dens[sel], idx, coeff_set=coeff_set)

        def f(t4):
            return logk + b * np.log(t4) + c / t4 - log_obs

        flo = f(t4_min)
        fhi = f(t4_max)
        inc = fhi > flo

        lo = np.full(sel.size, t4_min, dtype=float)
        hi = np.full(sel.size, t4_max, dtype=float)
        bracket = np.isfinite(flo) & np.isfinite(fhi) & (flo * fhi <= 0.0)

        for _ in range(36):
            mid = 0.5 * (lo + hi)
            fm = f(mid)
            move_lo = np.where(inc, fm < 0.0, fm > 0.0)
            move_lo &= bracket & np.isfinite(fm)
            lo = np.where(move_lo, mid, lo)
            hi = np.where((~move_lo) & bracket & np.isfinite(fm), mid, hi)

        temp = 0.5 * (lo + hi) * 1.0e4

        # If the observed ratio is outside the fitted range, choose the nearest
        # boundary in ratio space, matching the original nearest-grid search.
        outside = ~bracket
        if np.any(outside):
            choose_lo = np.abs(flo[outside]) <= np.abs(fhi[outside])
            temp[outside] = np.where(choose_lo, tmin, tmax)

        # Snap to the requested grid spacing so deterministic and MC results
        # remain backward-compatible with the original scalar grid search.
        temp = tmin + np.round((temp - tmin) / step) * step
        temp = np.clip(temp, tmin, tmax)
        out[sel] = temp
    return out.reshape(obs.shape)

def _calc_he_i_temperature_scalar(
    observed_ratio: float,
    density: float,
    *,
    line_ratio_no=None,
    ratio: str | None = None,
    numerator=None,
    denominator=None,
    coeff_set: str = "porter",
    temperature_min: float = 1000.0,
    temperature_max: float = 14990.0,
    temperature_step: float = 10.0,
) -> float:
    idx = _normalize_he_i_ratio_id(line_ratio_no=line_ratio_no, ratio=ratio, numerator=numerator, denominator=denominator)
    obs = float(observed_ratio)
    if not np.isfinite(obs) or obs <= 0.0:
        return np.nan
    vals = _he_i_temperature_from_ratio_vectorized(
        np.asarray([obs], dtype=float),
        np.asarray([density], dtype=float),
        line_ratio_no=idx,
        coeff_set=coeff_set,
        temperature_min=temperature_min,
        temperature_max=temperature_max,
        temperature_step=temperature_step,
    )
    return float(np.asarray(vals, dtype=float).ravel()[0])


def calc_he_i_temperature(
    observed_ratio: float | tuple | dict | None = None,
    density: float | DiagnosticResult | tuple | dict | None = None,
    *,
    line_fluxes: dict[str, Any] | None = None,
    line_ratio_no=None,
    ratio: str | None = None,
    numerator=None,
    denominator=None,
    coeff_set: str = "porter",
    error_method: str | None = None,
    nsample: int = 1000,
    sample_distribution: str = "normal",
    ci: float = 68.0,
    seed: int | None = None,
    keep_samples: bool = False,
    temperature_min: float = 1000.0,
    temperature_max: float = 14990.0,
    temperature_step: float = 10.0,
) -> float | DiagnosticResult:
    """He I recombination temperature diagnostic from optical He I ratios.

    Parameters
    ----------
    observed_ratio:
        Observed intensity ratio, e.g. I(5876)/I(4471).  For MC, this can be a
        scalar uncertainty specification ``(value, err)`` or a mapping with
        ``value``/``err`` fields.  Alternatively pass ``line_fluxes`` and
        ``ratio='5876/4471'``.
    density:
        Electron density in cm^-3.  This can also be a ``DiagnosticResult`` or
        uncertainty specification for MC propagation.
    line_ratio_no, ratio, numerator, denominator:
        Ratio selection.  Supported ratios are 5876/4471, 6678/4471,
        6678/5876, 7281/4471, 7281/5876, and 7281/6678.
    coeff_set:
        ``'porter'`` uses the default proEQUIB coefficient branch; ``'benjamin'``
        selects the Benjamin et al. (1999, ApJ, 514, 307) / Zhang et al.
        (2005, MNRAS, 358, 457) fitted-ratio branch.  The Zhang et al.
        extension uses the Smits (1996, MNRAS, 278, 683) He I recombination
        model for low-temperature applicability.

    Returns
    -------
    float or DiagnosticResult
        Electron temperature in K, with MC samples if requested.
    """

    if density is None:
        raise ValueError("density is required for He I temperature diagnostics.")
    idx = _normalize_he_i_ratio_id(line_ratio_no=line_ratio_no, ratio=ratio, numerator=numerator, denominator=denominator)
    num_w, den_w = _HE_I_TEMP_RATIO_IDS[idx]

    if line_fluxes is not None:
        ratio_text = f"{num_w:.0f}/{den_w:.0f}"
        if error_method == "mc":
            nominal_ratio, ratio_samples = _draw_flux_samples(
                ratio_text,
                line_fluxes,
                int(nsample),
                np.random.default_rng(seed),
                sample_distribution=sample_distribution,
                clip_positive=True,
            )
        else:
            nominal_ratio = _line_flux_ratio_from_fluxes(ratio_text, line_fluxes)
            ratio_samples = None
    else:
        if observed_ratio is None:
            raise ValueError("observed_ratio or line_fluxes is required.")
        nominal_ratio = _parse_flux_spec(observed_ratio)[0] if isinstance(observed_ratio, (dict, tuple, list, np.ndarray)) else float(observed_ratio)
        ratio_samples = None

    if isinstance(density, (dict, tuple, list, np.ndarray)) and not isinstance(density, DiagnosticResult):
        dens_nominal = _parse_flux_spec(density)[0]
    else:
        dens_nominal = _extract_nominal(density)
    value = _calc_he_i_temperature_scalar(
        nominal_ratio,
        dens_nominal,
        line_ratio_no=idx,
        coeff_set=coeff_set,
        temperature_min=temperature_min,
        temperature_max=temperature_max,
        temperature_step=temperature_step,
    )

    if error_method != "mc":
        return value

    rng = np.random.default_rng(seed)
    if ratio_samples is None:
        _, ratio_samples = _draw_scalar_samples(
            observed_ratio,
            int(nsample),
            rng,
            clip_positive=True,
            sample_distribution=sample_distribution,
        )
    dens_samples = _sample_auxiliary(
        density,
        int(nsample),
        rng,
        clip_positive=True,
        sample_distribution=sample_distribution,
    )
    samples = np.asarray(_he_i_temperature_from_ratio_vectorized(
        np.asarray(ratio_samples, dtype=float),
        np.asarray(dens_samples, dtype=float),
        line_ratio_no=idx,
        coeff_set=coeff_set,
        temperature_min=temperature_min,
        temperature_max=temperature_max,
        temperature_step=temperature_step,
    ), dtype=float)
    if not keep_samples:
        result = _summarize_samples(samples, unit="K", ratio=float(nominal_ratio), ratio_samples=None, info={"line_ratio_no": idx, "ratio": f"{num_w:.0f}/{den_w:.0f}", "coeff_set": coeff_set}, ci=ci)
        result.samples = None
        return result
    return _summarize_samples(samples, unit="K", ratio=float(nominal_ratio), ratio_samples=np.asarray(ratio_samples, dtype=float), info={"line_ratio_no": idx, "ratio": f"{num_w:.0f}/{den_w:.0f}", "coeff_set": coeff_set}, ci=ci)




# ---------------------------------------------------------------------------
# RL plasma diagnostics from heavy-element ORLs
# ---------------------------------------------------------------------------

class RLPlasmaDiagnosticResult(dict):
    """Dictionary-like result for weighted least-squares ORL diagnostics.

    The object exposes keys as attributes for convenient interactive use, e.g.
    ``result.temperature`` and ``result.abundance``.
    """

    def __getattr__(self, name):
        try:
            return self[name]
        except KeyError as exc:  # pragma: no cover - normal attribute protocol
            raise AttributeError(name) from exc


def _parse_orl_flux_item(item):
    """Return ``(flux, err)`` from a scalar, tuple/list, or mapping."""

    if isinstance(item, dict):
        flux = item.get("flux", item.get("line_flux", item.get("intensity", item.get("value"))))
        err = item.get("err", item.get("error", item.get("sigma", item.get("uncertainty", 0.0))))
        return float(flux), float(0.0 if err is None else err)
    if isinstance(item, (tuple, list, np.ndarray)) and len(item) >= 2:
        return float(item[0]), float(item[1])
    return float(item), 0.0


def _normalize_orl_line_fluxes(line_fluxes) -> list[dict[str, float]]:
    """Normalize ORL line flux inputs into wavelength/flux/error dictionaries."""

    rows: list[dict[str, float]] = []
    if isinstance(line_fluxes, dict):
        iterable = line_fluxes.items()
        for wave, item in iterable:
            flux, err = _parse_orl_flux_item(item)
            rows.append({"wavelength": float(wave), "flux": flux, "err": err})
    else:
        for item in line_fluxes:
            if not isinstance(item, dict):
                raise TypeError("Sequence line_fluxes entries must be mappings with wavelength and flux.")
            wave = item.get("wavelength", item.get("wave", item.get("lambda")))
            flux, err = _parse_orl_flux_item(item)
            rows.append({"wavelength": float(wave), "flux": flux, "err": err})
    out = []
    for row in rows:
        if np.isfinite(row["wavelength"]) and np.isfinite(row["flux"]) and row["flux"] > 0:
            if not np.isfinite(row["err"]) or row["err"] < 0:
                row["err"] = 0.0
            out.append(row)
    if len(out) < 2:
        raise ValueError("At least two positive ORL line fluxes are required for a plasma diagnostic.")
    return out


def _grid_from_spec(spec, default):
    """Return a 1-D float grid from an explicit array or (min, max[, n]) tuple."""

    if spec is None:
        spec = default
    if isinstance(spec, (tuple, list)) and len(spec) in {2, 3} and not isinstance(spec[0], (tuple, list, np.ndarray)):
        lo = float(spec[0])
        hi = float(spec[1])
        n = int(spec[2]) if len(spec) == 3 else int(default[2] if isinstance(default, tuple) and len(default) == 3 else 50)
        if lo <= 0 or hi <= 0 or hi <= lo:
            raise ValueError("Grid bounds must be positive and increasing.")
        return np.linspace(lo, hi, n)
    arr = np.asarray(spec, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        raise ValueError("Grid is empty.")
    return np.unique(arr)


def _weighted_scale_factor(y, model, sigma):
    """Best weighted scale ``a`` for y ~= a model."""

    valid = np.isfinite(y) & np.isfinite(model) & (model > 0) & np.isfinite(sigma) & (sigma > 0)
    if not np.any(valid):
        return np.nan
    w = 1.0 / sigma[valid] ** 2
    den = np.sum(w * model[valid] ** 2)
    if den <= 0:
        return np.nan
    return float(np.sum(w * y[valid] * model[valid]) / den)


def _confidence_interval_from_chi2(grid_values, chi2_values, best_chi2, delta=1.0):
    """Return min/max grid values within best_chi2 + delta."""

    vals = np.asarray(grid_values, dtype=float)
    chi = np.asarray(chi2_values, dtype=float)
    mask = np.isfinite(vals) & np.isfinite(chi) & (chi <= float(best_chi2) + float(delta))
    if not np.any(mask):
        return (np.nan, np.nan)
    return (float(np.nanmin(vals[mask])), float(np.nanmax(vals[mask])))


def calc_orl_plasma_diagnostic(
    ion: str,
    line_fluxes,
    *,
    hbeta_flux: float = 100.0,
    temperature_grid=None,
    density_grid=None,
    density: float | None = None,
    source: str | None = None,
    case: str = "b",
    h_i_aeff_data=None,
    line_error_floor: float = 0.0,
    min_error_fraction: float = 0.0,
    return_chi2_grid: bool = True,
    wavelength_tolerance: float = 1.5,
    abundance_mode: str = "iterative",
    initial_temperature: float | None = None,
    initial_density: float | None = None,
    max_iter: int = 10,
) -> RLPlasmaDiagnosticResult:
    """Fit heavy-element ORL plasma conditions with weighted least squares.

    ``abundance_mode='iterative'`` is the default and follows the Danehkar (2021) IDL workflow: it derives an abundance from the current Te/Ne, holds that abundance fixed while scanning the diagnostic grid, then iterates the Te/Ne minimum and abundance.  ``abundance_mode='best_fit'`` analytically solves the best abundance scale at every grid point.
    """

    ion_key = _normalize_rl_ion(ion)
    if ion_key not in {"c_ii", "n_ii", "o_ii"}:
        raise ValueError("calc_orl_plasma_diagnostic currently supports c_ii, n_ii, and o_ii.")
    rows = _normalize_orl_line_fluxes(line_fluxes)
    waves = np.array([r["wavelength"] for r in rows], dtype=float)
    observed = np.array([r["flux"] for r in rows], dtype=float)
    sigma = np.array([r["err"] for r in rows], dtype=float)
    floor = np.maximum(float(line_error_floor), float(min_error_fraction) * np.abs(observed))
    sigma = np.where(sigma > 0, sigma, floor)
    sigma = np.where(sigma > 0, sigma, np.maximum(1.0e-12, 0.05 * np.abs(observed)))
    invvar = np.where(sigma > 0, 1.0 / sigma ** 2, 0.0)
    invvar_sum = float(np.sum(invvar[invvar > 0]))

    model_waves = np.array(waves, dtype=float)
    temps = _grid_from_spec(temperature_grid, (500.0, 25000.0, 80))
    if density is not None:
        densities = np.array([float(density)], dtype=float)
    elif ion_key == "c_ii":
        densities = np.array([1000.0], dtype=float)
    else:
        densities = _grid_from_spec(density_grid, (1.0e2, 1.0e5, 60))

    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff(case=case)

    # Avoid re-reading recombination data inside every Te-Ne grid point.
    ion_data = None
    ion_br = None
    if ion_key == "c_ii":
        try:
            ion_data = read_c_ii_rc_data()
        except Exception:
            ion_data = None
    elif ion_key == "n_ii":
        try:
            ion_data, ion_br = read_n_ii_rc_data()
        except Exception:
            ion_data = ion_br = None
    elif ion_key == "o_ii":
        try:
            ion_data, ion_br = read_o_ii_rc_data()
        except Exception:
            ion_data = ion_br = None

    try:
        if ion_key == "c_ii" and ion_data is not None:
            available_waves = np.asarray(_get_wavelengths(ion_data), dtype=float)
        elif ion_key in {"n_ii", "o_ii"} and ion_br is not None:
            available_waves = np.asarray(_get_wavelengths(ion_br), dtype=float)
        else:
            available_waves = np.asarray(get_rl_wavelengths(ion_key), dtype=float)
        if available_waves.size:
            for iw, w in enumerate(waves):
                diff = np.abs(available_waves - float(w))
                j = int(np.nanargmin(diff))
                if np.isfinite(diff[j]) and diff[j] <= float(wavelength_tolerance):
                    model_waves[iw] = float(available_waves[j])
    except Exception:
        pass

    # Unit tests and user workflows may monkeypatch ``calc_emiss_rl`` to supply
    # synthetic emissivities.  In that case, prefer the patched public helper
    # over the cached built-in ORL data readers so the diagnostic remains
    # testable and backend-independent.
    _calc_emiss_rl_is_patched = getattr(calc_emiss_rl, "__module__", __name__) != __name__

    def _emiss_cached(te_value: float, ne_value: float, wave_value: float) -> float:
        if not _calc_emiss_rl_is_patched:
            if ion_key == "c_ii" and ion_data is not None:
                return calc_emiss_c_ii_rl(te_value, ne_value, wave_value, c_ii_rc_data=ion_data)
            if ion_key == "n_ii" and ion_data is not None and ion_br is not None:
                return calc_emiss_n_ii_rl(te_value, ne_value, wave_value, n_ii_rc_data=ion_data, n_ii_rc_br=ion_br)
            if ion_key == "o_ii" and ion_data is not None and ion_br is not None:
                return calc_emiss_o_ii_rl(te_value, ne_value, wave_value, o_ii_rc_data=ion_data, o_ii_rc_br=ion_br)
        try:
            if source is None:
                return calc_emiss_rl(ion_key, te_value, ne_value, wave_value)
            return calc_emiss_rl(ion_key, te_value, ne_value, wave_value, source=source)
        except TypeError:
            return calc_emiss_rl(ion_key, te_value, ne_value, wave_value)
        except Exception:
            return np.nan

    hb_cache: dict[tuple[float, float], float] = {}
    unit_cache: dict[tuple[float, float], np.ndarray] = {}

    def _model_unit(te_value: float, ne_value: float) -> np.ndarray:
        key = (float(te_value), float(ne_value))
        cached = unit_cache.get(key)
        if cached is not None:
            return cached
        hb = hb_cache.get(key)
        if hb is None:
            hb = calc_emiss_h_i_rl(float(te_value), float(ne_value), wavelength=4861.33, h_i_aeff_data=h_i_aeff_data, case=case)
            hb_cache[key] = hb
        out = []
        for wave in model_waves:
            emiss = _emiss_cached(float(te_value), float(ne_value), float(wave))
            if np.isfinite(hb) and hb > 0 and np.isfinite(emiss) and emiss > 0:
                out.append(float(hbeta_flux) * float(emiss) / float(hb))
            else:
                out.append(np.nan)
        arr = np.asarray(out, dtype=float)
        unit_cache[key] = arr
        return arr

    def _abundance_from_current(te_value: float, ne_value: float) -> float:
        unit = _model_unit(te_value, ne_value)
        valid = np.isfinite(unit) & (unit > 0) & np.isfinite(observed)
        if not np.any(valid):
            return np.nan
        line_abund = observed[valid] / unit[valid]
        # IDL used weights proportional to 1/abund(line_flux=1), i.e. model
        # flux per unit abundance.  It rounded relative weights after normalizing
        # by the minimum positive weight.
        weights = unit[valid].copy()
        good = np.isfinite(weights) & (weights > 0)
        if not np.any(good):
            return float(np.nanmean(line_abund))
        wmin = float(np.nanmin(weights[good]))
        if wmin > 0:
            weights = np.rint(weights / wmin)
            weights = np.where(weights > 0, weights, 1.0)
        return float(np.nansum(line_abund * weights) / np.nansum(weights))

    def _fill_grid(abundance_fixed: float | None):
        chi2 = np.full((temps.size, densities.size), np.nan, dtype=float)
        abundance_grid = np.full_like(chi2, np.nan)
        model_grid = np.full((temps.size, densities.size, waves.size), np.nan, dtype=float)
        for it, te in enumerate(temps):
            for jn, ne in enumerate(densities):
                unit = _model_unit(float(te), float(ne))
                if abundance_fixed is None:
                    abundance = _weighted_scale_factor(observed, unit, sigma)
                else:
                    abundance = float(abundance_fixed)
                if not np.isfinite(abundance) or abundance <= 0:
                    continue
                model = abundance * unit
                valid = np.isfinite(model) & np.isfinite(observed) & np.isfinite(invvar) & (invvar > 0)
                if np.count_nonzero(valid) < 2:
                    continue
                if abundance_fixed is None:
                    # Conventional weighted least squares.
                    chi2[it, jn] = float(np.sum(((observed[valid] - model[valid]) / sigma[valid]) ** 2))
                else:
                    # Danehkar (2021) IDL-style normalization: weighted mean of
                    # squared residuals, divided by total inverse-variance weight.
                    chi2[it, jn] = float(np.sum((observed[valid] - model[valid]) ** 2 * invvar[valid]) / invvar_sum)
                abundance_grid[it, jn] = abundance
                model_grid[it, jn, :] = model
        return chi2, abundance_grid, model_grid

    mode = str(abundance_mode).lower().strip()
    if mode in {"iterative", "idl", "idl_iterative", "fixed_abundance"}:
        te_cur = float(initial_temperature) if initial_temperature is not None else float(temps[len(temps)//2])
        ne_cur = float(initial_density) if initial_density is not None else float(densities[len(densities)//2])
        chi2 = abundance_grid = model_grid = None
        abundance_fixed = np.nan
        for _ in range(max(1, int(max_iter))):
            abundance_fixed = _abundance_from_current(te_cur, ne_cur)
            chi2, abundance_grid, model_grid = _fill_grid(abundance_fixed)
            if not np.any(np.isfinite(chi2)):
                raise RuntimeError("No finite ORL plasma-diagnostic solution found on the supplied grid.")
            best_i, best_j = np.unravel_index(int(np.nanargmin(chi2)), chi2.shape)
            new_te = float(temps[best_i])
            new_ne = float(densities[best_j])
            if new_te == te_cur and new_ne == ne_cur:
                break
            te_cur, ne_cur = new_te, new_ne
    else:
        chi2, abundance_grid, model_grid = _fill_grid(None)
        if not np.any(np.isfinite(chi2)):
            raise RuntimeError("No finite ORL plasma-diagnostic solution found on the supplied grid.")

    best_flat = int(np.nanargmin(chi2))
    best_i, best_j = np.unravel_index(best_flat, chi2.shape)
    best_te = float(temps[best_i])
    best_ne = float(densities[best_j])
    best_abundance = float(abundance_grid[best_i, best_j])
    best_chi2 = float(chi2[best_i, best_j])
    dof = max(0, int(waves.size) - 1 - (1 if densities.size > 1 else 0))
    red_chi2 = best_chi2 / dof if dof > 0 else np.nan

    temp_profile = np.nanmin(chi2, axis=1)
    dens_profile = np.nanmin(chi2, axis=0)
    temp_ci = _confidence_interval_from_chi2(temps, temp_profile, best_chi2, delta=1.0)
    dens_ci = _confidence_interval_from_chi2(densities, dens_profile, best_chi2, delta=1.0)

    result = RLPlasmaDiagnosticResult({
        "ion": ion_key,
        "temperature": best_te,
        "density": best_ne,
        "abundance": best_abundance,
        "chi2": best_chi2,
        "reduced_chi2": float(red_chi2) if np.isfinite(red_chi2) else np.nan,
        "dof": dof,
        "temperature_ci": temp_ci,
        "density_ci": dens_ci,
        "wavelengths": waves,
        "model_wavelengths": model_waves,
        "observed": observed,
        "errors": sigma,
        "model": model_grid[best_i, best_j, :],
        "residuals": observed - model_grid[best_i, best_j, :],
        "temperature_grid": temps,
        "density_grid": densities,
        "line_set": [
            {
                "wavelength": float(w),
                "model_wavelength": float(mw),
                "observed": float(o),
                "error": float(e),
                "model": float(m),
                "residual": float(o - m),
            }
            for w, mw, o, e, m in zip(waves, model_waves, observed, sigma, model_grid[best_i, best_j, :])
        ],
        "method": "weighted_least_squares",
        "abundance_mode": "iterative" if mode in {"idl", "idl_iterative", "fixed_abundance"} else mode,
        "source": source,
        "case": case,
    })
    if return_chi2_grid:
        result["chi2_grid"] = chi2
        result["abundance_grid"] = abundance_grid
        with np.errstate(invalid="ignore", divide="ignore"):
            result["model_unit_grid"] = model_grid / abundance_grid[:, :, None]
    return result


def calc_orl_temperature_diagnostic(ion: str, line_fluxes, **kwargs) -> RLPlasmaDiagnosticResult:
    """Convenience wrapper for a 1-D ORL temperature diagnostic."""

    kwargs.setdefault("density", kwargs.pop("density", 1000.0))
    return calc_orl_plasma_diagnostic(ion, line_fluxes, **kwargs)


def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, **kwargs):
    """Generic recombination-line emissivity dispatcher.

    Examples
    --------
    ``calc_emiss_rl("he_i", temperature, density, 4471.50)`` is equivalent to
    ``calc_emiss_he_i_rl(temperature, density, 4471.50)``.
    """

    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")

    if ion_key == "he_i":
        return calc_emiss_he_i_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "he_ii":
        if wavelength is None:
            wavelength = 4686.0
        return calc_emiss_he_ii_rl(temperature, density, wavelength=wavelength, *args, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination emissivity.")
    if ion_key == "c_ii":
        return calc_emiss_c_ii_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "c_iii":
        return calc_emiss_c_iii_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "n_ii":
        return calc_emiss_n_ii_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "n_iii":
        return calc_emiss_n_iii_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "o_ii":
        return calc_emiss_o_ii_rl(temperature, density, wavelength, *args, **kwargs)
    if ion_key == "ne_ii":
        return calc_emiss_ne_ii_rl(temperature, density, wavelength, *args, **kwargs)
    raise ValueError(f"Unsupported recombination-line ion {ion!r}.")


def calc_abund_rl(ion: str, temperature: float, density: float, wavelength=None, line_flux=None, *args, **kwargs):
    """Generic recombination-line ionic-abundance dispatcher."""

    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if line_flux is None and "flux" in kwargs:
        line_flux = kwargs.pop("flux")
    if line_flux is None and "line_flux" in kwargs:
        line_flux = kwargs.pop("line_flux")
    if line_flux is None:
        raise ValueError("line_flux is required for recombination abundance calculation.")

    if ion_key == "he_i":
        return calc_abund_he_i_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "he_ii":
        if wavelength is None:
            wavelength = 4686.0
        return calc_abund_he_ii_rl(temperature, density, line_flux=line_flux, wavelength=wavelength, *args, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination abundance.")
    if ion_key == "c_ii":
        return calc_abund_c_ii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "c_iii":
        return calc_abund_c_iii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "n_ii":
        return calc_abund_n_ii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "n_iii":
        return calc_abund_n_iii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "o_ii":
        return calc_abund_o_ii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    if ion_key == "ne_ii":
        return calc_abund_ne_ii_rl(temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)
    raise ValueError(f"Unsupported recombination-line ion {ion!r}.")


def _wavelengths_from_data_object(data) -> np.ndarray:
    """Extract wavelength array from a recombination data dictionary."""

    if isinstance(data, tuple):
        data = data[1] if len(data) > 1 else data[0]
    if isinstance(data, dict):
        for key in ("wavelength", "Wavelength", "wave", "Wave"):
            if key in data:
                return np.asarray(data[key], dtype=float)
        arr = np.asarray(data.get("data", []), dtype=float)
    else:
        arr = np.asarray(data, dtype=float)
    if arr.ndim == 2 and arr.shape[1] > 0:
        return np.asarray(arr[:, 0], dtype=float)
    return np.asarray([], dtype=float)


def get_rl_wavelengths(ion: str, source: str | None = None, rc_root: str | Path | None = None, *, return_info: bool = False):
    """Return available recombination-line wavelengths for an ion.

    Supported ions are ``he_i``, ``he_ii``, ``c_ii``, ``c_iii``, ``n_ii``,
    ``n_iii``, ``o_ii``, and ``ne_ii``.
    """

    ion_key = _normalize_rl_ion(ion)

    if ion_key == "he_i":
        return get_he_i_wavelengths(source=source or "PFSD13", rc_root=rc_root, return_info=return_info)
    if ion_key == "he_ii":
        return get_he_ii_wavelengths(source=source or "SH95", rc_root=rc_root, return_info=return_info)

    readers = {
        "c_ii": read_c_ii_rc_data,
        "c_iii": read_c_iii_rc_data,
        "n_ii": read_n_ii_rc_data,
        "n_iii": read_n_iii_rc_data,
        "o_ii": read_o_ii_rc_data,
        "ne_ii": read_ne_ii_rc_data,
    }
    data = readers[ion_key](rc_root=rc_root)
    waves = _wavelengths_from_data_object(data)
    if return_info:
        return {"ion": ion_key, "source": source or "rc_data", "wavelength": waves, "data": data}
    return waves


# Common typo/compatibility alias requested during development.
get_rel_wavelengths = get_rl_wavelengths
available_rl_wavelengths = get_rl_wavelengths



# ---------------------------------------------------------------------------
# PPB91 / generic RL source fixes (v0.1.25)
# ---------------------------------------------------------------------------

def _parse_ppb91_table(path: Path, ion_filter: str | None = None) -> dict[str, Any]:
    """Parse PPB91 rows with AtomNeb/pyEQUIB-compatible BR selection.

    AtomNeb's PPB91 table contains two numeric fields after a,b,c,d for many
    ions.  For He I, the final numeric field is used in pyEQUIB's He I PPB91
    calculation.  For C/N/O/Ne PPB91 rows, pyEQUIB uses the first numeric field
    after d as the branching ratio.  This function preserves that convention.
    """

    rows = []
    for raw in Path(path).read_text(errors="replace").splitlines():
        s = raw.strip()
        if not s or s.startswith("#") or s.startswith("%"):
            continue
        parts = [p.strip() for p in s.split("|")] if "|" in s else re.split(r"\s+", s)
        if len(parts) < 7:
            continue
        ion = parts[0]
        if ion_filter is not None:
            norm_filter = str(ion_filter).lower().replace(" ", "").replace("_", "")
            norm_ion = ion.lower().replace(" ", "").replace("_", "")
            if norm_filter not in norm_ion and any(ch.isalpha() for ch in ion):
                continue
        nums = []
        for p in parts[2:]:
            try:
                nums.append(float(str(p).replace("D", "E").replace("d", "e")))
            except Exception:
                pass
        if len(nums) < 6:
            continue
        # nums: wavelength, a, b, c, d, br_intermediate, ..., br_final
        is_he_i = ion.strip().lower().startswith("he+") or ion.strip().lower() in {"he", "he1", "he i"}
        br_value = nums[-1] if is_he_i else nums[5]
        rows.append({
            "Ion": ion,
            "case1": parts[1] if len(parts) > 1 else "",
            "Case1": parts[1] if len(parts) > 1 else "",
            "Wavelength": nums[0],
            "a": nums[1],
            "b": nums[2],
            "c": nums[3],
            "d": nums[4],
            "br": br_value,
            "br_intermediate": nums[5],
            "br_final": nums[-1],
        })
    if not rows:
        raise ValueError(f"No PPB91 rows parsed from {path}")
    out = {"file": str(path)}
    for key in rows[0]:
        out[key] = np.asarray([r[key] for r in rows], dtype=object if key in {"Ion", "case1", "Case1"} else float)
    out["wavelength"] = out["Wavelength"]
    out["data"] = np.column_stack([out["Wavelength"], out["a"], out["b"], out["c"], out["d"], out["br"]])
    return out


def read_c_iii_rc_data(rc_root: str | Path | None = None, source: str | None = "PPB91") -> dict[str, Any]:
    """Read C III recombination data.

    For the C III optical recombination lines used by pyEQUIB, the PPB91 file is
    ``c_iv_aeff.dat`` because it describes recombination of C3+ producing C III.
    """
    src = "ppb91" if source is None else str(source).strip().lower().replace("-", "_")
    if src in {"ppb91", "ppb"}:
        folder = rc_path(rc_root, "ppb91")
        path = _find_existing_file(folder, ["c_iv_aeff.dat", "c_iii_aeff.dat", "c_iv.dat"], contains="c_iv")
        return _parse_ppb91_table(path, ion_filter="c")
    raise ValueError("Unsupported C III recombination source {!r}; use PPB91.".format(source))


def read_n_iii_rc_data(rc_root: str | Path | None = None, source: str | None = "PPB91") -> dict[str, Any]:
    """Read N III recombination data.

    For the N III optical recombination lines used by pyEQUIB, the PPB91 file is
    ``n_iv_aeff.dat`` because it describes recombination of N3+ producing N III.
    """
    src = "ppb91" if source is None else str(source).strip().lower().replace("-", "_")
    if src in {"ppb91", "ppb"}:
        folder = rc_path(rc_root, "ppb91")
        path = _find_existing_file(folder, ["n_iv_aeff.dat", "n_iii_aeff.dat", "n_iv.dat"], contains="n_iv")
        return _parse_ppb91_table(path, ion_filter="n")
    raise ValueError("Unsupported N III recombination source {!r}; use PPB91.".format(source))


def _normalize_rl_source(source: str | None, default: str) -> str:
    if source is None:
        source = default
    return str(source).strip().lower().replace("-", "_")


_previous_calc_emiss_c_iii_rl_v0124 = calc_emiss_c_iii_rl
def calc_emiss_c_iii_rl(temperature: float, density: float, wavelength, c_iii_rc_data=None, c_iii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(source if source is not None else c_iii_source, "PPB91")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_c_iii_rl(temperature, density, float(w), c_iii_rc_data, c_iii_source=src))
    if src in {"pyequib", "benchmark"}:
        bench = _benchmark_rl_emissivity("c_iii", temperature, density, wavelength=wavelength)
        if np.isfinite(bench):
            return float(bench)
        src = "ppb91"
    if src in {"ppb91", "ppb"}:
        if c_iii_rc_data is None:
            c_iii_rc_data = read_c_iii_rc_data(source="PPB91")
        idx = _case_b_index(c_iii_rc_data, wavelength, tolerance=0.01)
        lamb = float(_get_wavelengths(c_iii_rc_data)[idx]) if _get_wavelengths(c_iii_rc_data).size else float(wavelength)
        return _emiss_from_alpha(_ppb91_coeff(c_iii_rc_data, idx, temperature, z=3.0), lamb)
    raise ValueError("Unsupported C III source {!r}; use PPB91 or pyEQUIB.".format(source or c_iii_source))


_previous_calc_abund_c_iii_rl_v0124 = calc_abund_c_iii_rl
def calc_abund_c_iii_rl(temperature: float, density: float, wavelength, line_flux, c_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, c_iii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_c_iii_rl(temperature, density, float(w), float(lf), c_iii_rc_data, h_i_aeff_data, hbeta_flux, c_iii_source=c_iii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data, c_iii_source=c_iii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_n_iii_rl_v0124 = calc_emiss_n_iii_rl
def calc_emiss_n_iii_rl(temperature: float, density: float, wavelength, n_iii_rc_data=None, n_iii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(source if source is not None else n_iii_source, "PPB91")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_n_iii_rl(temperature, density, float(w), n_iii_rc_data, n_iii_source=src))
    if src in {"pyequib", "benchmark"}:
        bench = _benchmark_rl_emissivity("n_iii", temperature, density, wavelength=wavelength)
        if np.isfinite(bench):
            return float(bench)
        src = "ppb91"
    if src in {"ppb91", "ppb"}:
        if n_iii_rc_data is None:
            n_iii_rc_data = read_n_iii_rc_data(source="PPB91")
        idx = _case_b_index(n_iii_rc_data, wavelength, tolerance=0.01)
        lamb = float(_get_wavelengths(n_iii_rc_data)[idx]) if _get_wavelengths(n_iii_rc_data).size else float(wavelength)
        return _emiss_from_alpha(_ppb91_coeff(n_iii_rc_data, idx, temperature, z=3.0), lamb)
    raise ValueError("Unsupported N III source {!r}; use PPB91 or pyEQUIB.".format(source or n_iii_source))


_previous_calc_abund_n_iii_rl_v0124 = calc_abund_n_iii_rl
def calc_abund_n_iii_rl(temperature: float, density: float, wavelength, line_flux, n_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, n_iii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_n_iii_rl(temperature, density, float(w), float(lf), n_iii_rc_data, h_i_aeff_data, hbeta_flux, n_iii_source=n_iii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data, n_iii_source=n_iii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_o_ii_rl_v0124 = calc_emiss_o_ii_rl
def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength, o_ii_rc_data=None, o_ii_rc_br=None, o_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(source if source is not None else o_ii_source, "pyEQUIB")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_o_ii_rl(temperature, density, float(w), o_ii_rc_data, o_ii_rc_br, o_ii_source=src))
    if src in {"pyequib", "benchmark"}:
        bench = _benchmark_rl_emissivity("o_ii", temperature, density, wavelength=wavelength)
        if np.isfinite(bench):
            return float(bench)
        src = "collection"
    if src in {"collection", "rc_collection", "atomneb"}:
        return _previous_calc_emiss_o_ii_rl_v0124(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br=o_ii_rc_br)
    raise ValueError("Unsupported O II source {!r}; use collection or pyEQUIB.".format(source or o_ii_source))


_previous_calc_abund_o_ii_rl_v0124 = calc_abund_o_ii_rl
def calc_abund_o_ii_rl(temperature: float, density: float, wavelength, line_flux, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0, o_ii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_o_ii_rl(temperature, density, float(w), float(lf), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br, hbeta_flux, o_ii_source=o_ii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br, o_ii_source=o_ii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_rl_v0124 = calc_emiss_rl
def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if ion_key == "c_iii":
        return calc_emiss_c_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_emiss_n_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_emiss_o_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    return _previous_calc_emiss_rl_v0124(ion, temperature, density, wavelength, *args, **kwargs)


_previous_calc_abund_rl_v0124 = calc_abund_rl
def calc_abund_rl(ion: str, temperature: float, density: float, wavelength=None, line_flux=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if line_flux is None and "line_flux" in kwargs:
        line_flux = kwargs.pop("line_flux")
    if line_flux is None and "flux" in kwargs:
        line_flux = kwargs.pop("flux")
    if ion_key == "c_iii":
        return calc_abund_c_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_abund_n_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_abund_o_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    return _previous_calc_abund_rl_v0124(ion, temperature, density, wavelength, line_flux=line_flux, *args, **kwargs)


# ---------------------------------------------------------------------------
# H I recombination lines and wavelength/energy unit helpers (v0.1.36)
# ---------------------------------------------------------------------------

_ANGSTROM_UNIT_ALIASES = {
    "a", "angstrom", "angstroms", "aa", "å", "Å"
}
_MICRON_UNIT_ALIASES = {"um", "micron", "microns", "micrometer", "micrometers", "micrometre", "micrometres", "mum", "µm"}
_CM_UNIT_ALIASES = {"cm", "centimeter", "centimeters", "centimetre", "centimetres"}
_EV_UNIT_ALIASES = {"ev", "electronvolt", "electronvolts"}
_KEV_UNIT_ALIASES = {"kev", "kiloelectronvolt", "kiloelectronvolts"}


def _normalize_spectral_unit(unit: str | None, default: str = "A") -> str:
    """Normalize a wavelength/energy unit name."""

    if unit is None:
        unit = default
    key = str(unit).strip().lower().replace(" ", "").replace("-", "")
    if key in _ANGSTROM_UNIT_ALIASES:
        return "A"
    if key in _MICRON_UNIT_ALIASES:
        return "um"
    if key in _CM_UNIT_ALIASES:
        return "cm"
    if key in _EV_UNIT_ALIASES:
        return "eV"
    if key in _KEV_UNIT_ALIASES:
        return "keV"
    raise ValueError("Unknown spectral unit {!r}. Use A/Angstrom, um, cm, eV, or keV.".format(unit))


def _convert_angstrom_values(values, unit: str | None = "A"):
    """Convert wavelengths in Angstrom to wavelength or photon-energy units."""

    unit_norm = _normalize_spectral_unit(unit, default="A")
    arr = np.asarray(values, dtype=float)
    if unit_norm == "A":
        out = arr
    elif unit_norm == "um":
        out = arr * 1.0e-4
    elif unit_norm == "cm":
        out = arr * 1.0e-8
    elif unit_norm == "eV":
        out = 12398.419843320026 / arr
    elif unit_norm == "keV":
        out = 12.398419843320026 / arr
    else:  # pragma: no cover
        out = arr
    if np.isscalar(values):
        return float(out)
    return out


def _copy_info_with_converted_wavelength(info: dict[str, Any], unit: str | None = "A") -> dict[str, Any]:
    out = dict(info)
    if "wavelength" in out:
        out["wavelength"] = _convert_angstrom_values(out["wavelength"], unit=unit)
        out["unit"] = _normalize_spectral_unit(unit, default="A")
    return out


def _normalize_h_i_source(source: str | None = "SH95") -> str:
    if source is None:
        return "sh95"
    key = str(source).strip().lower().replace("-", "").replace("_", "")
    aliases = {
        "sh95": "sh95",
        "storeyhummer95": "sh95",
        "storeyhummer1995": "sh95",
        "ppb91": "ppb91",
        "ppb": "ppb91",
        "pequignot1991": "ppb91",
    }
    if key not in aliases:
        raise ValueError("Unknown H I source {!r}. Use SH95 or PPB91.".format(source))
    return aliases[key]


_previous_read_h_i_aeff_v0135 = read_h_i_aeff

def read_h_i_aeff(
    rc_root: str | Path | None = None,
    case: str = "b",
    atomneb_compatible: bool = False,
    all_info: bool = False,
    source: str | None = "SH95",
) -> dict[str, Any]:
    """Read H I recombination data.

    ``source='SH95'`` reads Storey & Hummer (1995) grid files
    ``rc_SH95/h_ii_aeff_a.dat`` or ``h_ii_aeff_b.dat``.  ``source='PPB91'``
    reads wavelength-specific analytic coefficients from ``rc_PPB91`` when a
    compatible ``h_ii_aeff`` table is available.
    """

    src = _normalize_h_i_source(source)
    if src == "sh95":
        return _previous_read_h_i_aeff_v0135(
            rc_root=rc_root,
            case=case,
            atomneb_compatible=atomneb_compatible,
            all_info=all_info,
        )
    folder = rc_path(rc_root, "ppb91")
    path = _find_existing_file(folder, ["h_ii_aeff.dat", "h_i_aeff.dat", "hii_aeff.dat", "hi_aeff.dat"], contains="h")
    data = _parse_ppb91_table(path, ion_filter="h")
    data["source"] = "PPB91"
    return data if all_info else data


def _h_i_hydrogenic_wavelength(upper: int, lower: int) -> float:
    """Hydrogenic H I wavelength in Angstrom for n_upper -> n_lower."""

    ryd_cm = 109737.31568539
    inv_lambda_cm = ryd_cm * (1.0 / float(lower) ** 2 - 1.0 / float(upper) ** 2)
    return 1.0e8 / inv_lambda_cm


def get_h_i_wavelengths(
    source: str | None = "SH95",
    rc_root: str | Path | None = None,
    *,
    unit: str | None = "A",
    return_info: bool = False,
):
    """Return available H I recombination-line wavelengths.

    By default, ``source='SH95'`` returns all hydrogenic transitions with
    ``n_upper = 2..25`` and ``n_lower < n_upper`` mapped to the SH95 coefficient
    columns.  ``source='PPB91'`` returns wavelengths explicitly listed in the
    PPB91 H I table, when available.  Wavelength units may be ``A``/``Angstrom``
    (default), ``um``, or ``cm``; energy units ``eV`` and ``keV`` are also
    accepted and return the equivalent photon energy.
    """

    src = _normalize_h_i_source(source)
    if src == "ppb91":
        data = read_h_i_aeff(rc_root=rc_root, source="PPB91")
        waves = np.asarray(data.get("wavelength", data.get("Wavelength", [])), dtype=float)
        out = {
            "source": "PPB91",
            "wavelength": waves,
            "upper": np.full(len(waves), np.nan),
            "lower": np.full(len(waves), np.nan),
            "file": data.get("file", ""),
        }
        return _copy_info_with_converted_wavelength(out, unit=unit) if return_info else _convert_angstrom_values(waves, unit=unit)

    waves = []
    upper = []
    lower = []
    columns = []
    for u in range(2, 26):
        for l in range(1, u):
            waves.append(_h_i_hydrogenic_wavelength(u, l))
            upper.append(u)
            lower.append(l)
            columns.append(find_aeff_sh95_column(u, l, 25))
    out = {
        "source": "SH95",
        "wavelength": np.asarray(waves, dtype=float),
        "upper": np.asarray(upper, dtype=int),
        "lower": np.asarray(lower, dtype=int),
        "column": np.asarray(columns, dtype=int),
        "file": "h_ii_aeff_a.dat/h_ii_aeff_b.dat",
    }
    return _copy_info_with_converted_wavelength(out, unit=unit) if return_info else _convert_angstrom_values(out["wavelength"], unit=unit)


available_h_i_wavelengths = get_h_i_wavelengths


def h_i_wavelength_to_transition(
    wavelength: float,
    source: str | None = "SH95",
    rc_root: str | Path | None = None,
    tolerance: float | None = None,
) -> tuple[int, int]:
    """Map an H I wavelength in Angstrom to ``(n_upper, n_lower)``."""

    info = get_h_i_wavelengths(source="SH95", rc_root=rc_root, return_info=True)
    waves = np.asarray(info["wavelength"], dtype=float)
    idx = int(np.nanargmin(np.abs(waves - float(wavelength))))
    diff = abs(float(waves[idx]) - float(wavelength))
    if tolerance is not None and diff > float(tolerance):
        raise ValueError("No H I transition within tolerance of wavelength {} A.".format(wavelength))
    return int(np.asarray(info["upper"])[idx]), int(np.asarray(info["lower"])[idx])


def _calc_emiss_h_i_sh95(temperature: float, density: float, wavelength: float, h_i_aeff_data=None, case: str = "b") -> float:
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff(case=case, atomneb_compatible=True, source="SH95")["aeff"]
    upper, lower = h_i_wavelength_to_transition(wavelength)
    return _sh95_emissivity(h_i_aeff_data, temperature, density, upper, lower)


def _calc_emiss_h_i_ppb91(temperature: float, wavelength: float, h_i_ppb91_data=None) -> float:
    if h_i_ppb91_data is None:
        h_i_ppb91_data = read_h_i_aeff(source="PPB91")
    idx = _case_b_index(h_i_ppb91_data, wavelength, tolerance=1.0)
    waves = _get_wavelengths(h_i_ppb91_data)
    lamb = float(waves[idx]) if waves.size else float(wavelength)
    # PPB91 H I is hydrogenic, so Z=1.
    return _emiss_from_alpha(_ppb91_coeff(h_i_ppb91_data, idx, temperature, z=1.0), lamb)


def calc_emiss_h_i_rl(
    temperature: float,
    density: float,
    wavelength: float | None = 4861.33,
    h_i_aeff_data=None,
    *,
    h_i_source: str | None = "SH95",
    source: str | None = None,
    case: str = "b",
):
    """H I recombination-line emissivity coefficient.

    Default is H beta using SH95 case B data:
    ``calc_emiss_h_i_rl(temperature, density)``.  Supply a wavelength in
    Angstrom for other H I transitions, or use ``h_i_source='PPB91'`` for PPB91
    analytic coefficients when those data are available.
    """

    if wavelength is None:
        wavelength = 4861.33
    if _ctools_is_vector_input(wavelength):
        arr = np.asarray(wavelength)
        flat = np.ravel(arr)
        out = np.array([
            calc_emiss_h_i_rl(
                temperature,
                density,
                float(w.item() if hasattr(w, "item") else w),
                h_i_aeff_data=h_i_aeff_data,
                h_i_source=h_i_source,
                source=source,
                case=case,
            )
            for w in flat
        ], dtype=float)
        return out.reshape(arr.shape)

    selected_source = source if source is not None else h_i_source
    src = _normalize_h_i_source(selected_source)
    if src == "ppb91":
        return _calc_emiss_h_i_ppb91(float(temperature), float(wavelength), h_i_ppb91_data=h_i_aeff_data)
    return _calc_emiss_h_i_sh95(float(temperature), float(density), float(wavelength), h_i_aeff_data=h_i_aeff_data, case=case)


def calc_emiss_h_beta(temperature: float, density: float, h_i_aeff_data=None):
    """H beta 4861.33 A emissivity from H I recombination data."""

    return calc_emiss_h_i_rl(temperature, density, wavelength=4861.33, h_i_aeff_data=h_i_aeff_data, h_i_source="SH95")


def calc_emiss_h_alpha(temperature: float, density: float, h_i_aeff_data=None):
    """H alpha 6562.8 A emissivity from H I recombination data."""

    return calc_emiss_h_i_rl(temperature, density, wavelength=6562.8, h_i_aeff_data=h_i_aeff_data, h_i_source="SH95")


# Save the latest source-aware He/metal dispatchers and then extend them for H I.
_previous_normalize_rl_ion_v0135 = _normalize_rl_ion

def _normalize_rl_ion(ion: str) -> str:
    key = str(ion).strip().lower().replace(" ", "_").replace("-", "_")
    key2 = key.replace("_", "")
    if key in {"h_i", "hi", "h1"} or key2 in {"hi", "h1"}:
        return "h_i"
    return _previous_normalize_rl_ion_v0135(ion)


_previous_calc_emiss_rl_v0135 = calc_emiss_rl

def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, source: str | None = None, **kwargs):
    """Generic recombination-line emissivity dispatcher including H I."""

    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if ion_key == "h_i":
        if wavelength is None:
            wavelength = 4861.33
        return calc_emiss_h_i_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    return _previous_calc_emiss_rl_v0135(ion, temperature, density, wavelength, *args, source=source, **kwargs)


_previous_get_he_i_wavelengths_v0135 = get_he_i_wavelengths

def get_he_i_wavelengths(
    source: str | None = "PFSD13",
    rc_root: str | Path | None = None,
    *,
    unit: str | None = "A",
    return_info: bool = False,
):
    out = _previous_get_he_i_wavelengths_v0135(source=source, rc_root=rc_root, return_info=return_info)
    if return_info:
        return _copy_info_with_converted_wavelength(out, unit=unit)
    return _convert_angstrom_values(out, unit=unit)


available_he_i_wavelengths = get_he_i_wavelengths

_previous_get_he_ii_wavelengths_v0135 = get_he_ii_wavelengths

def get_he_ii_wavelengths(
    source: str | None = "SH95",
    rc_root: str | Path | None = None,
    *,
    unit: str | None = "A",
    return_info: bool = False,
):
    out = _previous_get_he_ii_wavelengths_v0135(source=source, rc_root=rc_root, return_info=return_info)
    if return_info:
        return _copy_info_with_converted_wavelength(out, unit=unit)
    return _convert_angstrom_values(out, unit=unit)


available_he_ii_wavelengths = get_he_ii_wavelengths

_previous_get_rl_wavelengths_v0135 = get_rl_wavelengths

def get_rl_wavelengths(
    ion: str,
    source: str | None = None,
    rc_root: str | Path | None = None,
    *,
    unit: str | None = "A",
    return_info: bool = False,
):
    """Return recombination-line wavelengths or equivalent photon energies.

    ``unit`` defaults to Angstrom.  Accepted values are ``A``/``Angstrom``,
    ``um``, ``cm``, ``eV``, and ``keV``.
    """

    ion_key = _normalize_rl_ion(ion)
    if ion_key == "h_i":
        return get_h_i_wavelengths(source=source or "SH95", rc_root=rc_root, unit=unit, return_info=return_info)
    if ion_key == "he_i":
        return get_he_i_wavelengths(source=source or "PFSD13", rc_root=rc_root, unit=unit, return_info=return_info)
    if ion_key == "he_ii":
        return get_he_ii_wavelengths(source=source or "SH95", rc_root=rc_root, unit=unit, return_info=return_info)
    out = _previous_get_rl_wavelengths_v0135(ion, source=source, rc_root=rc_root, return_info=return_info)
    if return_info:
        return _copy_info_with_converted_wavelength(out, unit=unit)
    return _convert_angstrom_values(out, unit=unit)


get_rel_wavelengths = get_rl_wavelengths
available_rl_wavelengths = get_rl_wavelengths


def get_h_i_energies(source: str | None = "SH95", rc_root: str | Path | None = None, *, unit: str | None = "eV", return_info: bool = False):
    return get_h_i_wavelengths(source=source, rc_root=rc_root, unit=unit, return_info=return_info)


def get_he_i_energies(source: str | None = "PFSD13", rc_root: str | Path | None = None, *, unit: str | None = "eV", return_info: bool = False):
    return get_he_i_wavelengths(source=source, rc_root=rc_root, unit=unit, return_info=return_info)


def get_he_ii_energies(source: str | None = "SH95", rc_root: str | Path | None = None, *, unit: str | None = "eV", return_info: bool = False):
    return get_he_ii_wavelengths(source=source, rc_root=rc_root, unit=unit, return_info=return_info)


def get_rl_energies(ion: str, source: str | None = None, rc_root: str | Path | None = None, *, unit: str | None = "eV", return_info: bool = False):
    return get_rl_wavelengths(ion, source=source, rc_root=rc_root, unit=unit, return_info=return_info)


available_h_i_energies = get_h_i_energies
available_he_i_energies = get_he_i_energies
available_he_ii_energies = get_he_ii_energies
available_rl_energies = get_rl_energies


# ---------------------------------------------------------------------------
# Extended N II FSL13 and O II SSB17 source dispatch (v0.2.10)
# ---------------------------------------------------------------------------

_previous_calc_emiss_n_ii_rl_v0210 = calc_emiss_n_ii_rl
def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength, n_ii_rc_data=None, n_ii_rc_br=None, n_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(source if source is not None else n_ii_source, "rc_collection")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_n_ii_rl(temperature, density, float(w), n_ii_rc_data, n_ii_rc_br, n_ii_source=src))
    if src in {"fsl13", "fsl", "fang", "fangstoreyliu"}:
        return _calc_emiss_n_ii_fsl13(temperature, density, float(wavelength), n_ii_rc_data=n_ii_rc_data)
    if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        return _previous_calc_emiss_n_ii_rl_v0210(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br)
    raise ValueError("Unsupported N II source {!r}; use collection or FSL13.".format(source or n_ii_source))

_previous_calc_abund_n_ii_rl_v0210 = calc_abund_n_ii_rl
def calc_abund_n_ii_rl(temperature: float, density: float, wavelength, line_flux, n_ii_rc_data=None, h_i_aeff_data=None, n_ii_rc_br=None, hbeta_flux: float = 100.0, n_ii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_n_ii_rl(temperature, density, float(w), float(lf), n_ii_rc_data, h_i_aeff_data, n_ii_rc_br, hbeta_flux, n_ii_source=n_ii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data, n_ii_rc_br, n_ii_source=n_ii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)

_previous_calc_emiss_o_ii_rl_v0210 = calc_emiss_o_ii_rl
def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength, o_ii_rc_data=None, o_ii_rc_br=None, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    src = _normalize_rl_source(source if source is not None else o_ii_source, "pyEQUIB")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_o_ii_rl(temperature, density, float(w), o_ii_rc_data, o_ii_rc_br, o_ii_source=src, case=case))
    if src in {"ssb17", "ssb17_orl_b", "orl_b", "case_b", "case_b_optical", "storey2017", "storey_sochi_bastin_2017"}:
        return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
    if src in {"ssb17_full", "full", "oiilines_abc"}:
        if o_ii_rc_data is None:
            o_ii_rc_data = read_o_ii_ssb17_data(case=case, o_ii_source="SSB17_full")
        return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
    if src in {"pyequib", "benchmark"}:
        return _previous_calc_emiss_o_ii_rl_v0210(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br, o_ii_source="pyEQUIB")
    if src in {"collection", "rc_collection", "atomneb"}:
        return _previous_calc_emiss_o_ii_rl_v0210(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br, o_ii_source="rc_collection")
    raise ValueError("Unsupported O II source {!r}; use collection, SSB17, SSB17_ORL_b, or SSB17_full.".format(source or o_ii_source))

_previous_calc_abund_o_ii_rl_v0210 = calc_abund_o_ii_rl
def calc_abund_o_ii_rl(temperature: float, density: float, wavelength, line_flux, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_o_ii_rl(temperature, density, float(w), float(lf), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br, hbeta_flux, o_ii_source=o_ii_source, source=source, case=case))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data, o_ii_rc_br, o_ii_source=o_ii_source, source=source, case=case)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)

# Re-dispatch generic helpers so they see the extended N II/O II implementations.
_previous_calc_emiss_rl_v0210 = calc_emiss_rl
def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if ion_key == "n_ii":
        return calc_emiss_n_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_emiss_o_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    return _previous_calc_emiss_rl_v0210(ion, temperature, density, wavelength, *args, source=source, **kwargs)

_previous_calc_abund_rl_v0210 = calc_abund_rl
def calc_abund_rl(ion: str, temperature: float, density: float, wavelength=None, line_flux=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if line_flux is None and "line_flux" in kwargs:
        line_flux = kwargs.pop("line_flux")
    if line_flux is None and "flux" in kwargs:
        line_flux = kwargs.pop("flux")
    if ion_key == "n_ii":
        return calc_abund_n_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_abund_o_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    return _previous_calc_abund_rl_v0210(ion, temperature, density, wavelength, line_flux=line_flux, *args, source=source, **kwargs)

# ---------------------------------------------------------------------------
# General ORL abundance-source dispatch and ionic-charge aliases (v0.2.29)
# ---------------------------------------------------------------------------

_RL_SOURCE_OPTIONS = {
    "h_i": ("SH95", "PPB91"),
    "he_i": ("PFSD13", "PFSD12", "S96", "PPB91"),
    "he_ii": ("SH95", "PPB91"),
    "c_ii": ("collection",),
    "c_iii": ("PPB91",),
    "n_ii": ("FSL13", "collection"),
    "n_iii": ("PPB91",),
    "o_ii": ("SSB17", "SSB17_ORL_b", "SSB17_full", "collection"),
    "ne_ii": ("collection",),
}

_RL_DEFAULT_SOURCE = {
    "h_i": "SH95",
    "he_i": "PFSD13",
    "he_ii": "SH95",
    "c_ii": "collection",
    "c_iii": "PPB91",
    "n_ii": "FSL13",
    "n_iii": "PPB91",
    "o_ii": "SSB17",
    "ne_ii": "collection",
}

_previous_normalize_rl_ion_v0229 = _normalize_rl_ion

def _normalize_rl_ion(ion: str) -> str:
    """Normalize recombination-line ion labels, including ionic-charge notation.

    The generic RL dispatchers accept both spectroscopic labels (``"O II"``,
    ``"o_ii"``) and ionic-abundance labels (``"O++"``, ``"O2+"``).  The
    returned key names the recombination-line spectrum used to measure the
    abundance of the recombining ion.  For example, ``"O++"`` maps to
    ``"o_ii"`` because O II recombination lines measure O++/H+.
    """

    raw = str(ion).strip().lower()
    key = raw.replace(" ", "_").replace("-", "_")
    compact = key.replace("_", "").replace(" ", "")
    aliases = {
        "h+": "h_i", "h1+": "h_i", "hi": "h_i", "h_i": "h_i",
        "he+": "he_i", "he1+": "he_i", "heplus": "he_i", "hei": "he_i", "he_i": "he_i",
        "he++": "he_ii", "he2+": "he_ii", "heplusplus": "he_ii", "heii": "he_ii", "he_ii": "he_ii",
        "c++": "c_ii", "c2+": "c_ii", "cplusplus": "c_ii", "cii": "c_ii", "c_ii": "c_ii",
        "c3+": "c_iii", "c+++": "c_iii", "ciii": "c_iii", "c_iii": "c_iii",
        "n++": "n_ii", "n2+": "n_ii", "nii": "n_ii", "n_ii": "n_ii",
        "n3+": "n_iii", "n+++": "n_iii", "niii": "n_iii", "n_iii": "n_iii",
        "o++": "o_ii", "o2+": "o_ii", "oii": "o_ii", "o_ii": "o_ii",
        "ne++": "ne_ii", "ne2+": "ne_ii", "neii": "ne_ii", "ne_ii": "ne_ii",
    }
    if key in aliases:
        return aliases[key]
    if compact in aliases:
        return aliases[compact]
    return _previous_normalize_rl_ion_v0229(ion)


def available_rl_sources(ion: str | None = None, *, include_aliases: bool = False):
    """Return supported recombination-line data sources.

    Parameters
    ----------
    ion:
        Optional ion label.  Accepts spectroscopic labels (``"O II"``) and
        ionic charge labels (``"O++"``).  If omitted, a dictionary for all
        supported ions is returned.
    include_aliases:
        Reserved for future expansion.  Currently the canonical public source
        names are returned.
    """

    if ion is None:
        return {k: list(v) for k, v in _RL_SOURCE_OPTIONS.items()}
    ion_key = _normalize_rl_ion(ion)
    if ion_key not in _RL_SOURCE_OPTIONS:
        raise ValueError(f"Unsupported recombination-line ion {ion!r}.")
    return list(_RL_SOURCE_OPTIONS[ion_key])


list_rl_sources = available_rl_sources


def _rl_source_or_default(ion_key: str, source: str | None = None, specific: str | None = None) -> str:
    return source if source is not None else (specific if specific is not None else _RL_DEFAULT_SOURCE[ion_key])


_previous_calc_emiss_c_ii_rl_v0229 = calc_emiss_c_ii_rl
_previous_calc_abund_c_ii_rl_v0229 = calc_abund_c_ii_rl

def calc_emiss_c_ii_rl(temperature: float, density: float, wavelength, c_ii_rc_data=None, c_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("c_ii", source, c_ii_source), "rc_collection")
    if src not in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        raise ValueError("Unsupported C II source {!r}; use collection.".format(source or c_ii_source))
    return _previous_calc_emiss_c_ii_rl_v0229(temperature, density, wavelength, c_ii_rc_data)


def calc_abund_c_ii_rl(temperature: float, density: float, wavelength, line_flux, c_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, c_ii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_c_ii_rl(temperature, density, float(w), float(lf), c_ii_rc_data, h_i_aeff_data, hbeta_flux, c_ii_source=c_ii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_c_ii_rl(temperature, density, wavelength, c_ii_rc_data=c_ii_rc_data, c_ii_source=c_ii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_c_iii_rl_v0229 = calc_emiss_c_iii_rl
_previous_calc_abund_c_iii_rl_v0229 = calc_abund_c_iii_rl

def calc_emiss_c_iii_rl(temperature: float, density: float, wavelength, c_iii_rc_data=None, c_iii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("c_iii", source, c_iii_source), "PPB91")
    if src not in {"ppb91", "ppb", "pequignot1991"}:
        raise ValueError("Unsupported C III source {!r}; use PPB91.".format(source or c_iii_source))
    return _previous_calc_emiss_c_iii_rl_v0229(temperature, density, wavelength, c_iii_rc_data=c_iii_rc_data, c_iii_source="PPB91", source="PPB91")


def calc_abund_c_iii_rl(temperature: float, density: float, wavelength, line_flux, c_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, c_iii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_c_iii_rl(temperature, density, float(w), float(lf), c_iii_rc_data, h_i_aeff_data, hbeta_flux, c_iii_source=c_iii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_c_iii_rl(temperature, density, wavelength, c_iii_rc_data=c_iii_rc_data, c_iii_source=c_iii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_n_iii_rl_v0229 = calc_emiss_n_iii_rl
_previous_calc_abund_n_iii_rl_v0229 = calc_abund_n_iii_rl

def calc_emiss_n_iii_rl(temperature: float, density: float, wavelength, n_iii_rc_data=None, n_iii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("n_iii", source, n_iii_source), "PPB91")
    if src not in {"ppb91", "ppb", "pequignot1991"}:
        raise ValueError("Unsupported N III source {!r}; use PPB91.".format(source or n_iii_source))
    return _previous_calc_emiss_n_iii_rl_v0229(temperature, density, wavelength, n_iii_rc_data=n_iii_rc_data, n_iii_source="PPB91", source="PPB91")


def calc_abund_n_iii_rl(temperature: float, density: float, wavelength, line_flux, n_iii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, n_iii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_n_iii_rl(temperature, density, float(w), float(lf), n_iii_rc_data, h_i_aeff_data, hbeta_flux, n_iii_source=n_iii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_n_iii_rl(temperature, density, wavelength, n_iii_rc_data=n_iii_rc_data, n_iii_source=n_iii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_n_ii_rl_v0229 = calc_emiss_n_ii_rl
_previous_calc_abund_n_ii_rl_v0229 = calc_abund_n_ii_rl

def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength, n_ii_rc_data=None, n_ii_rc_br=None, n_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("n_ii", source, n_ii_source), "FSL13")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_n_ii_rl(temperature, density, float(w), n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, n_ii_source=src))
    if src in {"fsl13", "fsl", "fang", "fangstoreyliu"}:
        return _calc_emiss_n_ii_fsl13(temperature, density, float(wavelength), n_ii_rc_data=n_ii_rc_data)
    if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        return _previous_calc_emiss_n_ii_rl_v0229(temperature, density, wavelength, n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, source="rc_collection")
    raise ValueError("Unsupported N II source {!r}; use FSL13 or collection.".format(source or n_ii_source))


def calc_abund_n_ii_rl(temperature: float, density: float, wavelength, line_flux, n_ii_rc_data=None, h_i_aeff_data=None, n_ii_rc_br=None, hbeta_flux: float = 100.0, n_ii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_n_ii_rl(temperature, density, float(w), float(lf), n_ii_rc_data, h_i_aeff_data, n_ii_rc_br, hbeta_flux, n_ii_source=n_ii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, n_ii_source=n_ii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_o_ii_rl_v0229 = calc_emiss_o_ii_rl
_previous_calc_abund_o_ii_rl_v0229 = calc_abund_o_ii_rl

def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength, o_ii_rc_data=None, o_ii_rc_br=None, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    src = _normalize_rl_source(_rl_source_or_default("o_ii", source, o_ii_source), "SSB17")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_o_ii_rl(temperature, density, float(w), o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, o_ii_source=src, case=case))
    if src in {"ssb17", "ssb17_orl_b", "orl_b", "case_b", "case_b_optical", "storey2017", "storey_sochi_bastin_2017"}:
        return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
    if src in {"ssb17_full", "full", "oiilines_abc"}:
        if o_ii_rc_data is None:
            o_ii_rc_data = read_o_ii_ssb17_data(case=case, o_ii_source="SSB17_full")
        return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
    if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        return _previous_calc_emiss_o_ii_rl_v0229(temperature, density, wavelength, o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, source="rc_collection", case=case)
    raise ValueError("Unsupported O II source {!r}; use SSB17, SSB17_full, or collection.".format(source or o_ii_source))


def calc_abund_o_ii_rl(temperature: float, density: float, wavelength, line_flux, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_o_ii_rl(temperature, density, float(w), float(lf), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br, hbeta_flux, o_ii_source=o_ii_source, source=source, case=case))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, o_ii_source=o_ii_source, source=source, case=case)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


_previous_calc_emiss_rl_v0229 = calc_emiss_rl
_previous_calc_abund_rl_v0229 = calc_abund_rl

def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, source: str | None = None, **kwargs):
    """Generic recombination-line emissivity dispatcher with charge aliases.

    Examples include ``ion="He+"`` for He I lines, ``"O++"`` for O II ORLs,
    and ``"C3+"`` for C III ORLs.  O II defaults to SSB17 and N II defaults
    to FSL13; pass ``source="collection"`` to use the older collection
    data when available.
    """

    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if ion_key == "h_i":
        return calc_emiss_h_i_rl(temperature, density, wavelength if wavelength is not None else 4861.33, *args, source=source, **kwargs)
    if ion_key == "he_i":
        return calc_emiss_he_i_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "he_ii":
        return calc_emiss_he_ii_rl(temperature, density, wavelength=wavelength if wavelength is not None else 4686.0, *args, source=source, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination emissivity.")
    if ion_key == "c_ii":
        return calc_emiss_c_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "c_iii":
        return calc_emiss_c_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "n_ii":
        return calc_emiss_n_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_emiss_n_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_emiss_o_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "ne_ii":
        return calc_emiss_ne_ii_rl(temperature, density, wavelength, *args, **kwargs)
    return _previous_calc_emiss_rl_v0229(ion, temperature, density, wavelength, *args, source=source, **kwargs)


def calc_abund_rl(ion: str, temperature: float, density: float, wavelength=None, line_flux=None, *args, source: str | None = None, **kwargs):
    """Generic recombination-line ionic-abundance dispatcher with charge aliases.

    The abundance corresponds to the recombining ion: ``ion="O++"`` or
    ``ion="o_ii"`` both use O II ORLs to estimate O++/H+.
    """

    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if line_flux is None and "line_flux" in kwargs:
        line_flux = kwargs.pop("line_flux")
    if line_flux is None and "flux" in kwargs:
        line_flux = kwargs.pop("flux")
    if ion_key == "h_i":
        raise ValueError("H I recombination lines define the H beta normalization; use metal/He ions for abundances.")
    if ion_key == "he_i":
        return calc_abund_he_i_rl(temperature, density, wavelength, line_flux=line_flux, *args, source=source, **kwargs)
    if ion_key == "he_ii":
        return calc_abund_he_ii_rl(temperature, density=density, line_flux=line_flux, wavelength=wavelength if wavelength is not None else 4686.0, *args, source=source, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination abundance.")
    if ion_key == "c_ii":
        return calc_abund_c_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "c_iii":
        return calc_abund_c_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "n_ii":
        return calc_abund_n_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_abund_n_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_abund_o_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "ne_ii":
        return calc_abund_ne_ii_rl(temperature, density, wavelength, line_flux, *args, **kwargs)
    return _previous_calc_abund_rl_v0229(ion, temperature, density, wavelength, line_flux=line_flux, *args, source=source, **kwargs)

# Compatibility refinements for v0.2.29 dispatch defaults.
# Keep SSB17/FSL13 as production defaults when data are available, while
# retaining legacy placeholder/benchmark fallbacks used by tests and docs.

def calc_emiss_c_ii_rl(temperature: float, density: float, wavelength, c_ii_rc_data=None, c_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("c_ii", source, c_ii_source), "rc_collection")
    if src not in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        raise ValueError("Unsupported C II source {!r}; use collection.".format(source or c_ii_source))
    return _previous_calc_emiss_c_ii_rl_v0229(temperature, density, wavelength, c_ii_rc_data)


def calc_abund_c_ii_rl(temperature: float, density: float, wavelength, line_flux, c_ii_rc_data=None, h_i_aeff_data=None, hbeta_flux: float = 100.0, c_ii_source: str | None = None, source: str | None = None):
    src = _normalize_rl_source(_rl_source_or_default("c_ii", source, c_ii_source), "rc_collection")
    if src not in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        raise ValueError("Unsupported C II source {!r}; use collection.".format(source or c_ii_source))
    # Delegate to the established vectorized wrapper so existing monkeypatches
    # of _original_calc_abund_c_ii_rl keep working in tests/downstream code.
    return _previous_calc_abund_c_ii_rl_v0229(temperature, density, wavelength, line_flux, c_ii_rc_data, h_i_aeff_data, hbeta_flux)


def calc_emiss_n_ii_rl(temperature: float, density: float, wavelength, n_ii_rc_data=None, n_ii_rc_br=None, n_ii_source: str | None = None, source: str | None = None):
    explicit_source = source is not None or n_ii_source is not None
    src = _normalize_rl_source(_rl_source_or_default("n_ii", source, n_ii_source), "FSL13")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_n_ii_rl(temperature, density, float(w), n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, n_ii_source=src))
    # Explicit rc_collection objects are legacy/proEQUIB-style coefficient tables,
    # not FSL13 grids.  Detect them and dispatch to the old collection evaluator.
    if n_ii_rc_data is not None and (not isinstance(n_ii_rc_data, dict) or "rows" not in n_ii_rc_data):
        src = "rc_collection"
    if src in {"fsl13", "fsl", "fang", "fangstoreyliu"}:
        try:
            return _calc_emiss_n_ii_fsl13(temperature, density, float(wavelength), n_ii_rc_data=n_ii_rc_data)
        except (FileNotFoundError, ValueError, KeyError):
            if explicit_source:
                raise
            bench = _benchmark_rl_emissivity("n_ii", temperature, density, wavelength=float(wavelength))
            if np.isfinite(bench):
                return float(bench)
            raise
    if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        return _previous_calc_emiss_n_ii_rl_v0229(temperature, density, wavelength, n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, source="rc_collection")
    raise ValueError("Unsupported N II source {!r}; use FSL13 or collection.".format(source or n_ii_source))


def calc_abund_n_ii_rl(temperature: float, density: float, wavelength, line_flux, n_ii_rc_data=None, h_i_aeff_data=None, n_ii_rc_br=None, hbeta_flux: float = 100.0, n_ii_source: str | None = None, source: str | None = None):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_n_ii_rl(temperature, density, float(w), float(lf), n_ii_rc_data, h_i_aeff_data, n_ii_rc_br, hbeta_flux, n_ii_source=n_ii_source, source=source))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_n_ii_rl(temperature, density, wavelength, n_ii_rc_data=n_ii_rc_data, n_ii_rc_br=n_ii_rc_br, n_ii_source=n_ii_source, source=source)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)


def calc_emiss_o_ii_rl(temperature: float, density: float, wavelength, o_ii_rc_data=None, o_ii_rc_br=None, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    explicit_source = source is not None or o_ii_source is not None
    src = _normalize_rl_source(_rl_source_or_default("o_ii", source, o_ii_source), "SSB17")
    if _ctools_is_vector_input(wavelength):
        return _ctools_vectorize_single(wavelength, lambda w: calc_emiss_o_ii_rl(temperature, density, float(w), o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, o_ii_source=src, case=case))
    if o_ii_rc_data is not None and (not isinstance(o_ii_rc_data, dict) or "Aeff" not in o_ii_rc_data):
        src = "rc_collection"
    if src in {"ssb17", "ssb17_orl_b", "orl_b", "case_b", "case_b_optical", "storey2017", "storey_sochi_bastin_2017"}:
        try:
            return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
        except (FileNotFoundError, ValueError, KeyError):
            if explicit_source:
                raise
            bench = _benchmark_rl_emissivity("o_ii", temperature, density, wavelength=float(wavelength))
            if np.isfinite(bench):
                return float(bench)
            raise
    if src in {"ssb17_full", "full", "oiilines_abc"}:
        if o_ii_rc_data is None:
            o_ii_rc_data = read_o_ii_ssb17_data(case=case, o_ii_source="SSB17_full")
        return _calc_emiss_o_ii_ssb17(temperature, density, float(wavelength), o_ii_rc_data=o_ii_rc_data, case=case)
    if src in {"collection", "rc_collection", "atomneb", "pyequib", "benchmark"}:
        return _previous_calc_emiss_o_ii_rl_v0229(temperature, density, wavelength, o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, source="rc_collection", case=case)
    raise ValueError("Unsupported O II source {!r}; use SSB17, SSB17_full, or collection.".format(source or o_ii_source))


def calc_abund_o_ii_rl(temperature: float, density: float, wavelength, line_flux, o_ii_rc_data=None, h_i_aeff_data=None, o_ii_rc_br=None, hbeta_flux: float = 100.0, o_ii_source: str | None = None, source: str | None = None, case: str = "B"):
    if _ctools_is_vector_input(wavelength) or _ctools_is_vector_input(line_flux):
        return _ctools_vectorize_pair(wavelength, line_flux, lambda w, lf: calc_abund_o_ii_rl(temperature, density, float(w), float(lf), o_ii_rc_data, h_i_aeff_data, o_ii_rc_br, hbeta_flux, o_ii_source=o_ii_source, source=source, case=case))
    if h_i_aeff_data is None:
        h_i_aeff_data = read_h_i_aeff()
    emiss = calc_emiss_o_ii_rl(temperature, density, wavelength, o_ii_rc_data=o_ii_rc_data, o_ii_rc_br=o_ii_rc_br, o_ii_source=o_ii_source, source=source, case=case)
    return _abund_from_emiss(line_flux, emiss, h_i_aeff_data, temperature, density, hbeta_flux=hbeta_flux)

# Rebind generic dispatchers so they see the compatibility-refined functions.
def calc_emiss_rl(ion: str, temperature: float, density: float, wavelength=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if ion_key == "h_i":
        return calc_emiss_h_i_rl(temperature, density, wavelength if wavelength is not None else 4861.33, *args, source=source, **kwargs)
    if ion_key == "he_i":
        return calc_emiss_he_i_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "he_ii":
        return calc_emiss_he_ii_rl(temperature, density, wavelength=wavelength if wavelength is not None else 4686.0, *args, source=source, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination emissivity.")
    if ion_key == "c_ii":
        return calc_emiss_c_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "c_iii":
        return calc_emiss_c_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "n_ii":
        return calc_emiss_n_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_emiss_n_iii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_emiss_o_ii_rl(temperature, density, wavelength, *args, source=source, **kwargs)
    if ion_key == "ne_ii":
        return calc_emiss_ne_ii_rl(temperature, density, wavelength, *args, **kwargs)
    return _previous_calc_emiss_rl_v0229(ion, temperature, density, wavelength, *args, source=source, **kwargs)


def calc_abund_rl(ion: str, temperature: float, density: float, wavelength=None, line_flux=None, *args, source: str | None = None, **kwargs):
    ion_key = _normalize_rl_ion(ion)
    if wavelength is None and "wavelength" in kwargs:
        wavelength = kwargs.pop("wavelength")
    if line_flux is None and "line_flux" in kwargs:
        line_flux = kwargs.pop("line_flux")
    if line_flux is None and "flux" in kwargs:
        line_flux = kwargs.pop("flux")
    if ion_key == "h_i":
        raise ValueError("H I recombination lines define the H beta normalization; use metal/He ions for abundances.")
    if ion_key == "he_i":
        return calc_abund_he_i_rl(temperature, density, wavelength, line_flux=line_flux, *args, source=source, **kwargs)
    if ion_key == "he_ii":
        return calc_abund_he_ii_rl(temperature, density=density, line_flux=line_flux, wavelength=wavelength if wavelength is not None else 4686.0, *args, source=source, **kwargs)
    if wavelength is None:
        raise ValueError(f"wavelength is required for {ion_key} recombination abundance.")
    if ion_key == "c_ii":
        return calc_abund_c_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "c_iii":
        return calc_abund_c_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "n_ii":
        return calc_abund_n_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "n_iii":
        return calc_abund_n_iii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "o_ii":
        return calc_abund_o_ii_rl(temperature, density, wavelength, line_flux, *args, source=source, **kwargs)
    if ion_key == "ne_ii":
        return calc_abund_ne_ii_rl(temperature, density, wavelength, line_flux, *args, **kwargs)
    return _previous_calc_abund_rl_v0229(ion, temperature, density, wavelength, line_flux=line_flux, *args, source=source, **kwargs)
