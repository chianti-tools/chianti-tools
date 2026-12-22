"""
chianti_tools.io

Small direct reader for CHIANTI/Cloudy atomic data folders.

Supported collision files:
  * CHIANTI 9 original / 10 / 11: .scups three-block format
  * Cloudy-converted CHIANTI 9 style: .splups one-line scaled-upsilon format

Supported radiative/level files:
  * .elvlc with CHIANTI 9/10/11 variants
  * .wgfa with first-five-column CHIANTI format plus optional trailing labels

The public functions intentionally return plain NumPy arrays and dictionaries,
so the reader can be used by post-processing codes without depending on FITS
or AtomNeb.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional, Sequence
import math
import re
import warnings
import os
import sys
import urllib.request
import tarfile
import shutil

import numpy as np

from .data import DEFAULT_CHIANTI_VERSION


RYD_K = 157887.518  # Rydberg energy / k_B in Kelvin

_ROMAN_TO_INT = {
    "i": 1, "ii": 2, "iii": 3, "iv": 4, "v": 5, "vi": 6, "vii": 7, "viii": 8,
    "ix": 9, "x": 10, "xi": 11, "xii": 12, "xiii": 13, "xiv": 14, "xv": 15,
    "xvi": 16, "xvii": 17, "xviii": 18, "xix": 19, "xx": 20, "xxi": 21,
    "xxii": 22, "xxiii": 23, "xxiv": 24, "xxv": 25, "xxvi": 26,
    "xxvii": 27, "xxviii": 28, "xxix": 29, "xxx": 30,
}
_INT_TO_ROMAN = {v: k for k, v in _ROMAN_TO_INT.items()}

_L_SYMBOLS = {
    "S", "P", "D", "F", "G", "H", "I", "K", "L", "M", "N", "O", "Q", "R",
    "s", "p", "d", "f", "g", "h", "i", "k", "l", "m", "n", "o", "q", "r",
}

_ELEMENTS = [
    "h","he","li","be","b","c","n","o","f","ne","na","mg","al","si","p","s",
    "cl","ar","k","ca","sc","ti","v","cr","mn","fe","co","ni","cu","zn",
]
_Z_BY_ELEMENT = {el: i + 1 for i, el in enumerate(_ELEMENTS)}


_DEFAULT_CHIANTI_ROOT: Path | None = None
_ANNOUNCED_CHIANTI_ROOTS: set[str] = set()


def package_root() -> Path:
    """Return the installed/source package root directory.

    In an editable source checkout this is the repository/package directory,
    e.g. ``.../chianti-tools-0.1.7``.  In a wheel install it is the nearest
    ancestor that contains ``src/chianti_tools`` when present, otherwise the
    package parent.
    """

    here = Path(__file__).resolve()
    # Editable/source layout: <root>/src/chianti_tools/io.py
    if here.parent.parent.name == "src":
        return here.parent.parent.parent
    return here.parent.parent


def bundled_chianti_path() -> Path:
    """Return the conventional bundled CHIANTI data path ``<package>/chianti``."""

    return package_root() / "chianti"


def datapath_file() -> Path:
    """Return the small text file used to remember downloaded data roots.

    The file lives at ``<package>/datapath`` and stores one ``key=value`` pair
    per line: ``chianti=...``, ``rc_data=...`` and optional ``cloudy_data=...``.
    """

    return package_root() / "datapath"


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


def _saved_chianti_path() -> Path | None:
    value = _read_datapath_entries().get("chianti")
    if not value or _is_pytest_temp_path(value):
        return None
    path = Path(value).expanduser()
    return path if _is_chianti_root_candidate(path) else None


def _prompt_download_destination(kind: str, default: Path) -> Path:
    """Ask for a download destination in interactive sessions.

    Pressing Enter chooses ``default``.  In non-interactive sessions the default
    is used without prompting.
    """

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


def _read_chianti_version(root: str | Path) -> str | None:
    """Read CHIANTI version text from VERSION if present."""

    path = Path(root).expanduser() / "VERSION"
    if not path.exists():
        return None
    try:
        txt = path.read_text(errors="replace").strip()
    except Exception:
        return None
    return txt.splitlines()[0].strip() if txt else None


def _announce_chianti_root(root: str | Path, *, once: bool = True) -> None:
    """Print a short user-facing CHIANTI data-root message.

    Reader functions may resolve the same explicit ``root=...`` many times in
    one benchmark.  By default we announce each root only once per Python
    process so optional examples do not flood the terminal with repeated
    identical data-root messages.
    """

    path = Path(root).expanduser()
    key = str(path.resolve()) if path.exists() else str(path)
    if once and key in _ANNOUNCED_CHIANTI_ROOTS:
        return
    _ANNOUNCED_CHIANTI_ROOTS.add(key)
    version = _read_chianti_version(path)
    if version:
        print(f"chianti-tools: using CHIANTI data at {path} (VERSION: {version})")
    else:
        print(f"chianti-tools: using CHIANTI data at {path}")


def _find_default_chianti_root() -> Path | None:
    """Return configured, saved, or bundled ``chianti`` directory when available."""

    if _DEFAULT_CHIANTI_ROOT is not None:
        return _DEFAULT_CHIANTI_ROOT
    saved = _saved_chianti_path()
    if saved is not None and _is_chianti_root_candidate(saved):
        return saved
    bundled = bundled_chianti_path()
    if bundled.exists() and bundled.is_dir():
        return bundled
    return None


def _interactive_download_prompts_enabled() -> bool:
    """Return True when import-time download prompts are allowed."""

    value = os.environ.get("CHIANTI_TOOLS_NO_PROMPT", "").strip().lower()
    if value in {"1", "true", "yes", "y", "on"}:
        return False
    return bool(getattr(sys.stdin, "isatty", lambda: False)())


def prompt_download_chianti_if_missing(
    version: str | int | None = DEFAULT_CHIANTI_VERSION,
    *,
    enabled: bool | None = None,
) -> Path | None:
    """Interactively offer to download bundled CHIANTI data when missing.

    This helper is used at import time by :mod:`chianti_tools`.  It is
    deliberately conservative: it returns immediately when a CHIANTI root is
    already configured or bundled data exist, and it does not prompt in
    non-interactive sessions.  Set ``CHIANTI_TOOLS_NO_PROMPT=1`` to suppress
    import-time prompts explicitly.
    """

    found = _find_default_chianti_root()
    if found is not None:
        return found

    if enabled is None:
        enabled = _interactive_download_prompts_enabled()
    if not enabled:
        return None

    default_dest = bundled_chianti_path()
    try:
        ans = input(
            "chianti-tools: CHIANTI data were not found. "
            f"Download CHIANTI {version or DEFAULT_CHIANTI_VERSION} now? [y/N] "
        ).strip().lower()
    except (EOFError, KeyboardInterrupt):
        print("chianti-tools: CHIANTI data download skipped.")
        return None

    if ans in {"y", "yes"}:
        return download_chianti(version, dest=None, clean=False)

    print(
        "chianti-tools: CHIANTI data download skipped. "
        "Use chianti_tools.download_chianti() or chianti_tools.set_root(...) later."
    )
    return None


def clean_chianti_folder(root: str | Path, *, yes: bool = False) -> Path:
    """Remove unnecessary files from a CHIANTI data tree.

    Keeps only files needed by ``chianti-tools`` direct readers:
    ``.elvlc``, ``.wgfa``, ``.scups``, ``.splups`` and ionization/recombination
    rate files (M12.3), plus top-level
    ``README_CHIANTI`` and ``VERSION``.  The ``ioneq`` folder is preserved only
    with ``ioneq/chianti.ioneq`` so CIE ion-fraction workflows remain available;
    other files/folders inside ``ioneq`` are removed.  Empty directories are
    removed.  The top-level ``masterlist``, ``abundance`` and ``ip`` directories
    are never touched, including archived abundance files and references.
    """

    root = Path(root).expanduser()
    if not root.exists():
        raise FileNotFoundError(root)

    if not yes:
        ans = input(
            "Remove unnecessary files from the CHIANTI folder and keep only "
            "emissivity and ionization/recombination rate files, chianti.ioneq, ip, masterlist and abundance? [y/N] "
        ).strip().lower()
        if ans not in ("y", "yes"):
            print("chianti-tools: leaving CHIANTI folder unchanged.")
            return root

    keep_suffixes = {".elvlc", ".wgfa", ".scups", ".splups",
                     ".diparams", ".easplups", ".easplom", ".rrparams", ".drparams",
                     ".trparams", ".cilvl", ".reclvl", ".rrlvl", ".dilvl", ".ealvl",
                     ".rrcoeffs", ".drcoeffs", ".ctilvl", ".ctrlvl", ".models", ".ions"}
    keep_top_names = {"README_CHIANTI", "VERSION"}
    removed_files = 0
    removed_dirs = 0

    for path in sorted(root.rglob("*"), key=lambda p: len(p.parts), reverse=True):
        rel = path.relative_to(root)
        if rel.parts and rel.parts[0] in ("masterlist", "abundance", "ip"):
            continue
        if path.is_file():
            if path.parent == root and path.name in keep_top_names:
                continue
            if rel.parts == ("ioneq", "chianti.ioneq"):
                continue
            if rel.parts and rel.parts[0] == "ioneq":
                try:
                    path.unlink()
                    removed_files += 1
                except Exception:
                    pass
                continue
            if path.suffix.lower() in keep_suffixes:
                continue
            try:
                path.unlink()
                removed_files += 1
            except Exception:
                pass

    for path in sorted([p for p in root.rglob("*") if p.is_dir()], key=lambda p: len(p.parts), reverse=True):
        rel = path.relative_to(root)
        if rel.parts and rel.parts[0] in ("masterlist", "abundance", "ip"):
            continue
        if rel.parts and rel.parts[0] == "ioneq":
            # Keep the top-level ioneq directory itself when chianti.ioneq was
            # preserved, but remove any now-empty subdirectories below it.
            if len(rel.parts) == 1 and (path / "chianti.ioneq").exists():
                continue
        try:
            if not any(path.iterdir()):
                path.rmdir()
                removed_dirs += 1
        except Exception:
            pass

    print(f"chianti-tools: cleaned CHIANTI folder {root}; removed {removed_files} files and {removed_dirs} empty folders.")
    return root


def _is_chianti_root_candidate(p: Path) -> bool:
    """Return True if a directory looks like a CHIANTI database root."""

    if not p.exists() or not p.is_dir():
        return False
    has_version = (p / "VERSION").exists()
    has_readme = (p / "README_CHIANTI").exists()
    has_masterlist = (p / "masterlist").exists()
    # Element folders expected in CHIANTI database roots.
    element_dirs = sum(1 for el in ("h", "he", "c", "n", "o", "ne", "mg", "si", "s", "fe") if (p / el).is_dir())
    # A direct database root commonly has several element folders.  Use >=2 so
    # old/minimal test extractions are still accepted.
    return bool(has_version or has_readme or has_masterlist or element_dirs >= 2)


def _find_extracted_chianti_dir(parent: Path) -> Path:
    """Find the extracted CHIANTI data directory inside a temporary directory.

    Some official CHIANTI tarballs extract into a named top-level directory;
    others can extract the database contents directly into the target directory.
    Therefore the extraction parent itself must be considered a valid candidate.
    """

    parent = Path(parent)

    # Important: first check the extraction directory itself.  This fixes
    # tarballs that unpack VERSION/README_CHIANTI/element folders directly into
    # .chianti_download_<version>/.
    if _is_chianti_root_candidate(parent):
        return parent

    candidates = []
    for p in parent.rglob("*"):
        if p.is_dir() and _is_chianti_root_candidate(p):
            candidates.append(p)

    if candidates:
        # Prefer shallow directories and then those with VERSION/README/masterlist.
        def score(p: Path):
            return (
                len(p.relative_to(parent).parts),
                0 if (p / "VERSION").exists() else 1,
                0 if (p / "README_CHIANTI").exists() else 1,
                0 if (p / "masterlist").exists() else 1,
                p.name,
            )
        candidates.sort(key=score)
        return candidates[0]

    tops = [p for p in parent.iterdir() if p.is_dir() and not p.name.startswith(".")]
    listing = []
    for p in sorted(parent.iterdir()):
        try:
            kind = "dir" if p.is_dir() else "file"
            listing.append(f"{kind}: {p.name}")
        except Exception:
            pass
    msg = (
        "Could not identify extracted CHIANTI database directory.\n"
        f"Extraction directory: {parent}\n"
        "Top-level extracted entries:\n  "
        + "\n  ".join(listing[:80])
        + "\n\nManual workaround: find the directory containing element folders such as "
          "o/o_3/o_3.elvlc, then call chianti_tools.set_root('/path/to/that/directory')."
    )
    if len(tops) == 1:
        msg += f"\nOnly one top-level directory was found: {tops[0]}. You can try ct.set_root('{tops[0]}')."
    raise RuntimeError(msg)


def download_chianti(
    version: str | int | None = DEFAULT_CHIANTI_VERSION,
    *,
    dest: str | Path | None = None,
    clean: bool | None = False,
    overwrite: bool = False,
) -> Path:
    """Download and install a CHIANTI database into ``<package>/chianti``.

    Parameters
    ----------
    version:
        Exact version such as ``"11.0.2"`` or major-version alias such as
        ``"11"``. Major aliases use the newest saved release for that series.
        Defaults to the qualified release 11.0.2.
        ``"latest"`` explicitly discovers the current Zenodo concept-record release.
    dest:
        Destination directory.  Defaults to the saved ``datapath`` entry when
        valid, otherwise ``<package>/chianti``.  In interactive sessions,
        ``dest=None`` asks for the destination and Enter accepts the default.
    clean:
        ``True`` cleans without prompting, ``False`` (default) preserves the full tree, and
        ``None`` asks interactively before removing unnecessary files.
        Cleaning retains the complete abundance and masterlist trees,
        and the default ionization-equilibrium file.
    overwrite:
        Replace an existing destination when ``True``.  When ``False`` and the
        destination already exists, no download is performed.
    """

    from .data import _version_key, resolve_chianti_archive
    import hashlib

    ver = _version_key(version)
    if dest is None:
        default_dest = _saved_chianti_path() or bundled_chianti_path()
        dest = _prompt_download_destination("CHIANTI", default_dest)
    else:
        dest = Path(dest).expanduser()

    if dest.exists() and any(dest.iterdir()) and not overwrite:
        print(f"chianti-tools: CHIANTI data already exists at {dest}; not downloading again.")
        set_root(dest)
        return dest

    metadata = resolve_chianti_archive(ver)
    ver = metadata.version
    url = metadata.url
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = dest.parent / f".chianti_download_{ver.replace('.', '_')}"
    if tmpdir.exists():
        shutil.rmtree(tmpdir)
    tmpdir.mkdir(parents=True)

    archive = tmpdir / metadata.filename
    print(f"chianti-tools: downloading CHIANTI {ver} from {url}")
    try:
        _download_with_progress(url, archive, label=f"downloading CHIANTI {ver}")
        algorithm, expected = metadata.checksum.split(":", 1)
        h = hashlib.new(algorithm, usedforsecurity=False)
        with archive.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                h.update(block)
        if archive.stat().st_size != metadata.size or h.hexdigest().lower() != expected.lower():
            raise RuntimeError(f"Zenodo archive integrity check failed for {metadata.filename}")
    except Exception:
        archive.unlink(missing_ok=True)
        raise
    print(f"chianti-tools: verified Zenodo record {metadata.record_id} ({metadata.checksum})")

    print(f"chianti-tools: unpacking {archive}")
    with tarfile.open(archive, "r:gz") as tar:
        tar.extractall(tmpdir)

    extracted = _find_extracted_chianti_dir(tmpdir)
    actual_version = _read_chianti_version(extracted)
    if actual_version is not None and actual_version != ver and _version_key(actual_version) != ver:
        raise RuntimeError(f"CHIANTI archive VERSION {actual_version!r} does not match requested {ver!r}")
    if dest.exists():
        shutil.rmtree(dest)
    if extracted.resolve() == tmpdir.resolve():
        # Tarball extracted database contents directly into tmpdir.  Move all
        # contents into dest rather than trying to move tmpdir into its sibling.
        dest.mkdir(parents=True, exist_ok=True)
        for item in list(tmpdir.iterdir()):
            if item == archive:
                continue
            shutil.move(str(item), str(dest / item.name))
    else:
        shutil.move(str(extracted), str(dest))

    # If archive lacks VERSION, write the resolved version for later reporting.
    version_file = dest / "VERSION"
    if not version_file.exists():
        version_file.write_text(f"{ver}\n")

    if clean is None:
        clean_chianti_folder(dest, yes=False)
    elif clean:
        clean_chianti_folder(dest, yes=True)
    else:
        print("chianti-tools: keeping full CHIANTI folder; no cleaning performed.")

    shutil.rmtree(tmpdir, ignore_errors=True)
    set_root(dest)
    return dest



def update_chianti(
    *,
    version: str | int | None = DEFAULT_CHIANTI_VERSION,
    dest: str | Path | None = None,
    clean: bool | None = False,
) -> Path:
    """Replace the configured database with the requested release.

    Defaults to qualified CHIANTI 11.0.2, preserving the complete tree.
    Pass version="latest" explicitly to discover a newer, unqualified release.
    This is an overwrite operation, even if the installed release is newer.
    """
    return download_chianti(version, dest=dest, clean=clean, overwrite=True)


def set_root(root: str | Path) -> Path:
    """Set the default CHIANTI data root used by reader functions."""

    global _DEFAULT_CHIANTI_ROOT
    _DEFAULT_CHIANTI_ROOT = Path(root).expanduser()
    _write_datapath_entry("chianti", _DEFAULT_CHIANTI_ROOT)
    _announce_chianti_root(_DEFAULT_CHIANTI_ROOT)
    return _DEFAULT_CHIANTI_ROOT


def get_root() -> Path | None:
    """Return the configured default CHIANTI root, or bundled data if present."""

    return _find_default_chianti_root()


def _require_root(root: str | Path | None = None) -> Path:
    if root is not None:
        out = Path(root).expanduser()
        _announce_chianti_root(out)
        return out
    found = _find_default_chianti_root()
    if found is not None:
        return found
    raise ValueError(
        "CHIANTI data are not available. Pass root=..., call chianti_tools.set_root(...), "
        "or install a bundled database with chianti_tools.download_chianti(). "
        "If you want a different version, choose one of the saved CHIANTI database URLs "
        "in chianti_tools.data.CHIANTI_DATABASE_URLS."
    )


def parse_ion_name(name: str | tuple[str, str | int]) -> tuple[str, int]:
    """Parse flexible ion names such as ``'O III'``, ``'o_iii'``, ``'OIII'``, or ``'o3'``.

    Returns
    -------
    tuple
        ``(element, ion_stage)`` where the element is lowercase and the stage is
        an integer CHIANTI ion stage.
    """

    if isinstance(name, tuple) and len(name) == 2:
        return str(name[0]).lower(), roman_to_int(name[1])

    raw = str(name).strip()
    if not raw:
        raise ValueError("Empty ion name")
    s = raw.replace("-", "_").replace(" ", "_").lower()
    parts = [p for p in s.split("_") if p]
    if len(parts) == 2:
        return parts[0].lower(), roman_to_int(parts[1])

    compact = re.sub(r"[^a-z0-9]", "", raw.lower())
    # Prefer longest valid element symbol, so 'ne3' maps to Ne, not N.
    for el in sorted(_ELEMENTS, key=len, reverse=True):
        if compact.startswith(el):
            tail = compact[len(el):]
            if tail:
                return el, roman_to_int(tail)
    raise ValueError(f"Cannot parse ion name {name!r}; examples: 'O III', 'o_iii', 'OIII', 'o3'.")


def _resolve_root_atom_ion(
    first: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    root: str | Path | None = None,
) -> tuple[Path, str, int]:
    """Resolve old and new reader calling conventions.

    Supported forms are:
      read_elj(root, atom, ion)
      read_elj("O III", root=root)
      set_root(root); read_elj("O III")
    """

    if ion is not None:
        # Backward-compatible old style: first argument is the CHIANTI root.
        if atom is None:
            raise ValueError("atom must be supplied when ion is supplied")
        return Path(root if root is not None else first).expanduser(), str(atom).lower(), roman_to_int(ion)
    if atom is not None:
        # Also allow read_elj('o', 'iii', root=...).
        return _require_root(root), str(first).lower(), roman_to_int(atom)
    a, z = parse_ion_name(str(first))
    return _require_root(root), a, z


def _trim_info(data: dict, keep: set[str], all_info: bool) -> dict:
    """Return either full metadata or only the compact public keys."""

    if all_info:
        return data
    return {k: v for k, v in data.items() if k in keep}


@dataclass
class Level:
    """One CHIANTI energy level."""

    level: int                 # CHIANTI 1-based level index
    configuration: str
    term: str
    multiplicity: int
    l_symbol: str
    j: float                   # J value
    g: float                   # statistical weight, 2J+1 unless explicitly present
    energy: float              # preferred energy, cm^-1
    energy_obs: float          # observed energy, cm^-1, NaN if unavailable
    energy_theory: float       # theoretical energy, cm^-1, NaN if unavailable
    reference: str = ""


@dataclass
class RadiativeTransition:
    """One radiative transition from .wgfa."""

    lower: int                 # lower level, 1-based
    upper: int                 # upper level, 1-based
    wavelength: float          # Angstrom
    gf: float
    a_value: float             # s^-1
    label: str = ""


@dataclass
class CollisionTransition:
    """One electron-impact excitation transition."""

    lower: int                 # lower level, 1-based
    upper: int                 # upper level, 1-based
    delta_e_ryd: float
    gf: float
    high_t_limit: float
    spline_type: int
    c_param: float
    scaled_x: np.ndarray
    scaled_y: np.ndarray
    source_format: str         # scups or splups


def roman_to_int(ion: str | int) -> int:
    if isinstance(ion, int):
        return ion
    s = str(ion).strip().lower()
    if s.isdigit():
        return int(s)
    if s not in _ROMAN_TO_INT:
        raise ValueError(f"Unknown ion stage {ion!r}; use e.g. 'iii' or 3")
    return _ROMAN_TO_INT[s]


def int_to_roman(stage: int) -> str:
    return _INT_TO_ROMAN[int(stage)]


def ion_path(chianti_root: str | Path, atom: str, ion: str | int) -> Path:
    """Return the directory for an ion, e.g. chianti/o/o_3."""

    root = Path(chianti_root)
    atom = str(atom).strip().lower()
    stage = roman_to_int(ion)
    return root / atom / f"{atom}_{stage}"


def ion_basename(atom: str, ion: str | int) -> str:
    atom = str(atom).strip().lower()
    return f"{atom}_{roman_to_int(ion)}"


def _is_int_token(s: str) -> bool:
    return re.fullmatch(r"[+-]?\d+", s.strip()) is not None


def _to_int(s: str) -> Optional[int]:
    try:
        return int(str(s).strip())
    except Exception:
        return None


def _to_float(s: str) -> Optional[float]:
    t = str(s).strip().replace("D", "E").replace("d", "e")
    try:
        return float(t)
    except Exception:
        return None


def _split_data_line(line: str) -> list[str]:
    """Split a CHIANTI data line, treating commas as separators."""

    return line.replace(",", " ").split()


def _data_lines(path: Path) -> list[str]:
    out = []
    for raw in path.read_text(errors="replace").splitlines():
        line = raw.rstrip("\n")
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("%"):
            continue
        if stripped == "-1" or stripped.startswith("-1 "):
            break
        out.append(line)
    return out


def _tail_reference_lines(path: Path) -> list[str]:
    """Return text after the first -1 marker, usually CHIANTI references."""

    lines = path.read_text(errors="replace").splitlines()
    try:
        i0 = next(i for i, line in enumerate(lines) if line.strip().startswith("-1"))
    except StopIteration:
        return []
    return [line.strip() for line in lines[i0 + 1:] if line.strip()]


_PREFIX_RE = re.compile(
    r"""^\s*%?\s*(?:
        A\s*values|
        oscillator\s*strengths?|
        transition\s+data|
        experimental\s+energies|
        experimental\s+energy\s+levels?|
        theoretical\s+energies|
        effective\s+collision\s+strengths?|
        effective\s+collision\s+strength|
        excitation\s+data\s+from|
        data\s+from|
        outer\s+shell|
        levels?\b.*?\bfrom
    )\s*:?\s*""",
    re.IGNORECASE | re.VERBOSE,
)


def clean_reference_line(line: str) -> str:
    """Clean CHIANTI reference/comment prefixes and make ASCII-safe text."""

    s = str(line).strip()
    s = s.lstrip("%").strip()
    # Common "Something from: Reference" style prefixes.
    for _ in range(3):
        new = _PREFIX_RE.sub("", s).strip()
        if new == s:
            break
        s = new
    s = re.sub(r"^\s*from\s*:?\s*", "", s, flags=re.I)
    s = s.replace("\u2013", "-").replace("\u2014", "-")
    s = s.replace("\u2018", "'").replace("\u2019", "'")
    s = s.replace("\u201c", '"').replace("\u201d", '"')
    s = s.encode("ascii", "replace").decode("ascii")
    return s.strip()


def extract_references(path: str | Path, max_lines: int = 20) -> list[str]:
    """Extract and clean reference lines from a CHIANTI file."""

    refs: list[str] = []
    for line in _tail_reference_lines(Path(path)):
        cleaned = clean_reference_line(line)
        if not cleaned:
            continue
        if cleaned == "-1":
            continue
        if cleaned not in refs:
            refs.append(cleaned)
        if len(refs) >= max_lines:
            break
    return refs


def _find_elvlc_pattern(tokens: Sequence[str]):
    """Find level-field pattern in a tokenized .elvlc row.

    Returns a tuple:
      (kind, mult_idx, l_idx, j_idx, eobs_idx, eth_idx, g_idx_or_None)

    The parser supports:
      compact: idx config... mult L J Eobs Eth
      compact+extras: idx config... mult L J Eobs Eth g n l / labels / Ryd columns
      old CHIANTI: idx config... mult Lint L J g Eobs EobsRyd Eth EthRyd
    """

    n = len(tokens)

    # Old CHIANTI/Cloudy style with an integer L code before L symbol and g after J.
    for i in range(1, max(1, n - 8)):
        mult = _to_int(tokens[i])
        if mult is None or not (1 <= abs(mult) <= 20):
            continue
        lint = _to_int(tokens[i + 1])
        if lint is None:
            continue
        l_symbol = tokens[i + 2]
        if l_symbol not in _L_SYMBOLS:
            continue
        j = _to_float(tokens[i + 3])
        g = _to_float(tokens[i + 4])
        eobs = _to_float(tokens[i + 5])
        eth = _to_float(tokens[i + 7])
        if j is not None and g is not None and eobs is not None and eth is not None:
            return ("old", i, i + 2, i + 3, i + 5, i + 7, i + 4)

    # Compact and modern style. Choose the last plausible pattern so that
    # configuration strings containing "2 P 0.5" do not get misread too early.
    candidates = []
    for i in range(1, max(1, n - 4)):
        mult = _to_int(tokens[i])
        if mult is None or not (1 <= abs(mult) <= 20):
            continue
        l_symbol = tokens[i + 1]
        if l_symbol not in _L_SYMBOLS:
            continue
        j = _to_float(tokens[i + 2])
        eobs = _to_float(tokens[i + 3])
        eth = _to_float(tokens[i + 4])
        if j is not None and eobs is not None and eth is not None:
            candidates.append(("compact", i, i + 1, i + 2, i + 3, i + 4, None))
    if candidates:
        return candidates[-1]

    return None


def _parse_elvlc_line(line: str) -> Optional[Level]:
    toks = _split_data_line(line)
    if len(toks) < 6:
        return None
    level = _to_int(toks[0])
    if level is None or level < 1:
        return None
    pat = _find_elvlc_pattern(toks)
    if pat is None:
        return None

    _kind, mult_i, l_i, j_i, eobs_i, eth_i, g_i = pat
    mult = _to_int(toks[mult_i])
    l_symbol = toks[l_i].upper()
    j = _to_float(toks[j_i])
    eobs = _to_float(toks[eobs_i])
    eth = _to_float(toks[eth_i])
    if mult is None or j is None:
        return None

    # Configuration is everything between the level index and the multiplicity.
    config_tokens = list(toks[1:mult_i])
    # Some older CHIANTI 6/7-style files include a configuration-index column
    # immediately after the level index, e.g.
    #   idx cfg_index configuration mult Lint L J g ...
    # Some CHIANTI 11 files include a configuration-index column immediately
    # before multiplicity.  Neither index is part of the spectroscopic
    # configuration string.
    if len(config_tokens) > 1 and _is_int_token(config_tokens[0]):
        config_tokens = config_tokens[1:]
    if len(config_tokens) > 1 and _is_int_token(config_tokens[-1]):
        config_tokens = config_tokens[:-1]
    config = " ".join(config_tokens).strip()

    g = _to_float(toks[g_i]) if g_i is not None else None
    if g is None:
        g = 2.0 * float(j) + 1.0

    eobs_f = float(eobs) if eobs is not None else math.nan
    eth_f = float(eth) if eth is not None else math.nan
    energy = eobs_f if math.isfinite(eobs_f) and eobs_f >= 0.0 else eth_f
    term = f"{int(mult)}{l_symbol}"

    return Level(
        level=int(level),
        configuration=config,
        term=term,
        multiplicity=int(mult),
        l_symbol=l_symbol,
        j=float(j),
        g=float(g),
        energy=float(energy),
        energy_obs=eobs_f,
        energy_theory=eth_f,
    )


def read_levels_raw(path: str | Path, level_num: Optional[int] = None) -> list[Level]:
    """Read raw Level records from an .elvlc file."""

    path = Path(path)
    levels: list[Level] = []
    for line in _data_lines(path):
        lev = _parse_elvlc_line(line)
        if lev is not None:
            if level_num is None or lev.level <= level_num:
                levels.append(lev)
    if not levels:
        raise ValueError(f"No levels read from {path}")
    return levels


def read_elj(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    root: str | Path | None = None,
    all_info: bool = False,
) -> dict:
    """Read energy levels from a CHIANTI ``.elvlc`` file.

    Examples
    --------
    ``read_elj(root, "o", "iii")`` and ``read_elj("O III", root=root)``
    are equivalent.  If :func:`set_root` has been called, ``read_elj("O III")``
    also works.

    By default a compact dictionary is returned.  Set ``all_info=True`` to
    include metadata such as file path, configuration strings, and references.
    """

    chianti_root, atom_name, ion_stage = _resolve_root_atom_ion(ion_or_root, atom, ion, root)
    base = ion_path(chianti_root, atom_name, ion_stage) / f"{ion_basename(atom_name, ion_stage)}.elvlc"
    levels = read_levels_raw(base, level_num=level_num)

    data = {
        "atom": atom_name,
        "ion": int_to_roman(ion_stage),
        "file": str(base),
        "level": np.array([x.level for x in levels], dtype=int),
        "configuration": np.array([x.configuration for x in levels], dtype=object),
        "term": np.array([x.term for x in levels], dtype=object),
        "j_v": np.array([x.j for x in levels], dtype=float),
        "g": np.array([x.g for x in levels], dtype=float),
        "ej": np.array([x.energy for x in levels], dtype=float),
        "ej_obs": np.array([x.energy_obs for x in levels], dtype=float),
        "ej_theory": np.array([x.energy_theory for x in levels], dtype=float),
        "reference": extract_references(base),
    }
    return _trim_info(data, {"level", "j_v", "g", "ej"}, all_info)


def read_aij_raw(path: str | Path, level_num: Optional[int] = None) -> list[RadiativeTransition]:
    """Read radiative transition records from a .wgfa file."""

    path = Path(path)
    out: list[RadiativeTransition] = []
    for raw in _data_lines(path):
        toks = _split_data_line(raw)
        if len(toks) < 5:
            continue
        lo = _to_int(toks[0])
        up = _to_int(toks[1])
        wave = _to_float(toks[2])
        gf = _to_float(toks[3])
        aval = _to_float(toks[4])
        if lo is None or up is None or wave is None or gf is None or aval is None:
            continue
        if level_num is not None and (lo > level_num or up > level_num):
            continue
        label = " ".join(toks[5:]) if len(toks) > 5 else ""
        out.append(RadiativeTransition(lo, up, float(wave), float(gf), float(aval), label))
    return out


def read_aij(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    matrix_size: Optional[int] = None,
    root: str | Path | None = None,
    all_info: bool = False,
) -> dict:
    """Read transition probabilities from a CHIANTI ``.wgfa`` file.

    The returned matrix ``aij[lower-1, upper-1]`` contains ``A(upper -> lower)``
    values in s^-1.  Set ``all_info=True`` to include file path, labels, and
    references.
    """

    chianti_root, atom_name, ion_stage = _resolve_root_atom_ion(ion_or_root, atom, ion, root)
    base = ion_path(chianti_root, atom_name, ion_stage) / f"{ion_basename(atom_name, ion_stage)}.wgfa"
    trans = read_aij_raw(base, level_num=level_num)
    if matrix_size is None:
        matrix_size = level_num or max([max(t.lower, t.upper) for t in trans], default=0)
    mat = np.zeros((matrix_size, matrix_size), dtype=float)
    for t in trans:
        if 1 <= t.lower <= matrix_size and 1 <= t.upper <= matrix_size:
            mat[t.lower - 1, t.upper - 1] = t.a_value
    data = {
        "atom": atom_name,
        "ion": int_to_roman(ion_stage),
        "file": str(base),
        "level1": np.array([t.lower for t in trans], dtype=int),
        "level2": np.array([t.upper for t in trans], dtype=int),
        "wavelength": np.array([t.wavelength for t in trans], dtype=float),
        "gf": np.array([t.gf for t in trans], dtype=float),
        "a_value": np.array([t.a_value for t in trans], dtype=float),
        "aij": mat,
        "label": np.array([t.label for t in trans], dtype=object),
        "reference": extract_references(base),
    }
    return _trim_info(data, {"level1", "level2", "wavelength", "a_value", "aij"}, all_info)



# ---------------------------------------------------------------------------
# CEL wavelength/energy listing helpers
# ---------------------------------------------------------------------------

_ANGSTROM_UNIT_ALIASES = {"a", "angstrom", "angstroms", "aa", "å", "Å"}
_MICRON_UNIT_ALIASES = {"um", "micron", "microns", "micrometer", "micrometers", "micrometre", "micrometres", "mum", "µm"}
_CM_UNIT_ALIASES = {"cm", "centimeter", "centimeters", "centimetre", "centimetres"}
_EV_UNIT_ALIASES = {"ev", "electronvolt", "electronvolts"}
_KEV_UNIT_ALIASES = {"kev", "kiloelectronvolt", "kiloelectronvolts"}


def _normalize_spectral_unit(unit: str | None, default: str = "A") -> str:
    """Normalize wavelength/energy units used by listing helpers."""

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


def _copy_transition_info_with_converted_wavelength(info: dict, unit: str | None = "A") -> dict:
    out = dict(info)
    if "wavelength" in out:
        out["wavelength"] = _convert_angstrom_values(out["wavelength"], unit=unit)
        out["unit"] = _normalize_spectral_unit(unit, default="A")
    return out


def get_wavelengths(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    root: str | Path | None = None,
    *,
    unit: str | None = "A",
    return_info: bool = False,
):
    """Return available CHIANTI CEL transition wavelengths for an ion.

    Examples
    --------
    ``get_wavelengths("o_iii")`` returns all wavelengths listed in the
    CHIANTI ``.wgfa`` file.  ``get_wavelengths("o_iii", level_num=5)``
    restricts the list to transitions whose lower and upper levels are both
    within the first five levels.  The default unit is Angstrom; supported
    units are ``A``/``Angstrom``, ``um``, ``cm``, ``eV``, and ``keV``.

    Set ``return_info=True`` to also return lower/upper level numbers and
    A-values.
    """

    data = read_aij(ion_or_root, atom=atom, ion=ion, level_num=level_num, root=root, all_info=True)
    waves = np.asarray(data.get("wavelength", []), dtype=float)
    finite = np.isfinite(waves) & (waves > 0.0)
    if return_info:
        out = {
            "atom": data.get("atom"),
            "ion": data.get("ion"),
            "wavelength": waves[finite],
            "level1": np.asarray(data.get("level1", []), dtype=int)[finite],
            "level2": np.asarray(data.get("level2", []), dtype=int)[finite],
            "a_value": np.asarray(data.get("a_value", []), dtype=float)[finite],
            "file": data.get("file", ""),
        }
        if "label" in data:
            out["label"] = np.asarray(data.get("label", []), dtype=object)[finite]
        if "reference" in data:
            out["reference"] = data.get("reference")
        return _copy_transition_info_with_converted_wavelength(out, unit=unit)
    return _convert_angstrom_values(waves[finite], unit=unit)


def get_energies(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    root: str | Path | None = None,
    *,
    unit: str | None = "eV",
    return_info: bool = False,
):
    """Return available CHIANTI CEL transition photon energies for an ion.

    The default unit is ``eV``.  ``unit="keV"`` returns keV.  Wavelength
    units accepted by :func:`get_wavelengths` are also allowed.
    """

    return get_wavelengths(
        ion_or_root,
        atom=atom,
        ion=ion,
        level_num=level_num,
        root=root,
        unit=unit,
        return_info=return_info,
    )


available_wavelengths = get_wavelengths
available_energies = get_energies

def _read_n_floats(lines: Sequence[str], start: int, n: int) -> tuple[np.ndarray, int]:
    vals: list[float] = []
    i = start
    while i < len(lines) and len(vals) < n:
        stripped = lines[i].strip()
        if stripped.startswith("-1"):
            break
        for tok in _split_data_line(stripped):
            val = _to_float(tok)
            if val is not None:
                vals.append(float(val))
                if len(vals) == n:
                    break
        i += 1
    if len(vals) != n:
        raise ValueError(f"Expected {n} float values in .scups block, got {len(vals)}")
    return np.array(vals, dtype=float), i


def read_scups_raw(path: str | Path, level_num: Optional[int] = None) -> list[CollisionTransition]:
    """Read CHIANTI 9 original/10/11 .scups three-block format."""

    path = Path(path)
    lines = [ln.rstrip("\n") for ln in path.read_text(errors="replace").splitlines()
             if ln.strip() and not ln.strip().startswith("%")]
    out: list[CollisionTransition] = []
    i = 0
    while i < len(lines):
        stripped = lines[i].strip()
        if stripped.startswith("-1"):
            break
        toks = _split_data_line(stripped)
        if len(toks) < 8:
            i += 1
            continue
        lo = _to_int(toks[0])
        up = _to_int(toks[1])
        de = _to_float(toks[2])
        gf = _to_float(toks[3])
        high_t = _to_float(toks[4])
        npts = _to_int(toks[5])
        typ = _to_int(toks[6])
        cpar = _to_float(toks[7])
        if None in (lo, up, de, gf, high_t, npts, typ, cpar):
            i += 1
            continue
        i += 1
        x, i = _read_n_floats(lines, i, int(npts))
        y, i = _read_n_floats(lines, i, int(npts))
        if level_num is not None and (lo > level_num or up > level_num):
            continue
        out.append(CollisionTransition(
            int(lo), int(up), float(de), float(gf), float(high_t), int(typ),
            float(cpar), x, y, "scups"
        ))
    return out


def read_splups_raw(path: str | Path, level_num: Optional[int] = None) -> list[CollisionTransition]:
    """Read old Cloudy-converted CHIANTI 9 style .splups one-line format.

    The common row structure is:
      Z ion lower upper type gf deltaE_ryd C spline_values...
    """

    path = Path(path)
    out: list[CollisionTransition] = []
    for raw in _data_lines(path):
        toks = _split_data_line(raw)
        if len(toks) < 9:
            continue
        # Old files often start with Z and ion, so lower/upper are at 2/3.
        lo = _to_int(toks[2])
        up = _to_int(toks[3])
        typ = _to_int(toks[4])
        gf = _to_float(toks[5])
        de = _to_float(toks[6])
        cpar = _to_float(toks[7])
        values = [_to_float(t) for t in toks[8:]]
        if lo is None or up is None or typ is None or gf is None or de is None or cpar is None:
            continue
        if any(v is None for v in values) or len(values) < 2:
            continue
        if level_num is not None and (lo > level_num or up > level_num):
            continue
        y = np.array(values, dtype=float)
        x = np.linspace(0.0, 1.0, len(y))
        out.append(CollisionTransition(
            int(lo), int(up), float(de), float(gf), math.nan, int(typ),
            float(cpar), x, y, "splups"
        ))
    return out


def _natural_cubic_interp(x: np.ndarray, y: np.ndarray, xq: np.ndarray) -> np.ndarray:
    """Small NumPy-only natural-cubic spline interpolation.

    CHIANTI .scups/.splups scaled collision-strength values are spline knot
    values in scaled temperature, not ordinary linear-interpolation samples.
    This routine avoids making SciPy a required dependency while matching the
    spline-style interpolation used by CHIANTI/AtomNeb workflows more closely
    than linear interpolation.
    """

    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xq = np.asarray(xq, dtype=float)
    order = np.argsort(x)
    x = x[order]
    y = y[order]
    # Remove duplicate x knots, if any.
    keep = np.concatenate(([True], np.diff(x) > 0))
    x = x[keep]
    y = y[keep]
    n = len(x)
    if n < 3:
        return np.interp(xq, x, y)
    h = np.diff(x)
    if np.any(h <= 0):
        return np.interp(xq, x, y)

    alpha = np.zeros(n, dtype=float)
    alpha[1:-1] = 3.0 * ((y[2:] - y[1:-1]) / h[1:] - (y[1:-1] - y[:-2]) / h[:-1])

    l = np.ones(n, dtype=float)
    mu = np.zeros(n, dtype=float)
    z = np.zeros(n, dtype=float)
    for i in range(1, n - 1):
        l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1]
        if abs(l[i]) < 1e-300:
            return np.interp(xq, x, y)
        mu[i] = h[i] / l[i]
        z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i]

    c = np.zeros(n, dtype=float)
    b = np.zeros(n - 1, dtype=float)
    d = np.zeros(n - 1, dtype=float)
    for j in range(n - 2, -1, -1):
        c[j] = z[j] - mu[j] * c[j + 1]
        b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0
        d[j] = (c[j + 1] - c[j]) / (3.0 * h[j])

    xqc = np.clip(xq, x[0], x[-1])
    idx = np.searchsorted(x, xqc, side="right") - 1
    idx = np.clip(idx, 0, n - 2)
    dx = xqc - x[idx]
    return y[idx] + b[idx] * dx + c[idx] * dx * dx + d[idx] * dx * dx * dx



def _descale_upsilon(
    x: np.ndarray,
    y: np.ndarray,
    temperature: np.ndarray,
    delta_e_ryd: float,
    gf: float,
    spline_type: int,
    c_param: float,
) -> np.ndarray:
    """Evaluate a CHIANTI scaled upsilon record on a physical temperature grid.

    CHIANTI uses Burgess--Tully scaled temperature with

        t = kT / DeltaE

    not DeltaE/kT.  Earlier versions of this package used the inverse variable,
    which produced noticeably different nebular diagnostics.  The interpolation
    is done with a small natural-cubic spline because the .scups/.splups values
    are spline knot values.
    """

    T = np.asarray(temperature, dtype=float)
    te_ryd = np.maximum(T / RYD_K, 1.0e-300)       # kT in Ryd
    de = max(float(delta_e_ryd), 1.0e-300)
    c = max(float(c_param), 1.0e-300)
    t = te_ryd / de                                # kT / DeltaE
    typ = int(spline_type)

    if typ in (1, 4):
        xs = 1.0 - np.log(c) / np.log(t + c)
    elif typ in (2, 3, 5, 6):
        xs = t / (t + c)
    else:
        xs = t / (t + c)

    xs = np.clip(xs, np.nanmin(x), np.nanmax(x))
    sy = _natural_cubic_interp(np.asarray(x, dtype=float), np.asarray(y, dtype=float), xs)
    sy = np.maximum(sy, 0.0)

    if typ == 1:
        return sy * np.log(t + np.e)
    if typ == 2:
        return sy
    if typ == 3:
        return sy * (t + 1.0)
    if typ == 4:
        return sy * np.log(t + c)
    if typ == 5:
        # CHIANTI type 5 is rarely used in nebular optical diagnostics.  This
        # inverse follows the common high-temperature scaling convention.
        return sy * t
    if typ == 6:
        return sy
    return sy

def find_collision_file(
    chianti_root: str | Path,
    atom: str,
    ion: str | int,
    collision_format: str = "auto",
) -> tuple[Path, str]:
    """Locate a .scups or .splups collision file."""

    base_dir = ion_path(chianti_root, atom, ion)
    stem = ion_basename(atom, ion)
    scups = base_dir / f"{stem}.scups"
    splups = base_dir / f"{stem}.splups"
    fmt = collision_format.lower()

    if fmt == "scups":
        return scups, "scups"
    if fmt == "splups":
        return splups, "splups"
    if fmt != "auto":
        raise ValueError("collision_format must be 'auto', 'scups', or 'splups'")

    if scups.exists():
        return scups, "scups"
    if splups.exists():
        return splups, "splups"
    raise FileNotFoundError(f"No .scups or .splups file found for {atom}_{roman_to_int(ion)} in {base_dir}")


def read_collisions_raw(
    chianti_root: str | Path,
    atom: str,
    ion: str | int,
    level_num: Optional[int] = None,
    collision_format: str = "auto",
) -> tuple[list[CollisionTransition], Path, str]:
    path, fmt = find_collision_file(chianti_root, atom, ion, collision_format=collision_format)
    if fmt == "scups":
        rows = read_scups_raw(path, level_num=level_num)
    else:
        rows = read_splups_raw(path, level_num=level_num)
    return rows, path, fmt


def read_omij(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    temperature: Optional[Sequence[float]] = None,
    collision_format: str = "auto",
    atomneb_compatible: bool = False,
    root: str | Path | None = None,
    all_info: bool = False,
) -> dict:
    """Read/evaluate effective collision strengths from ``.scups`` or ``.splups``.

    By default, compact keys are returned.  Set ``all_info=True`` to include
    file path, source collision format, raw scaled arrays, references, and the
    ``atomneb_compatible`` flag.
    """

    chianti_root, atom_name, ion_stage = _resolve_root_atom_ion(ion_or_root, atom, ion, root)
    T = np.asarray(temperature if temperature is not None else np.logspace(2, 9, 71), dtype=float)
    rows, path, fmt = read_collisions_raw(
        chianti_root, atom_name, ion_stage, level_num=level_num, collision_format=collision_format
    )
    strengths = []
    for r in rows:
        strengths.append(
            _descale_upsilon(
                r.scaled_x, r.scaled_y, T, r.delta_e_ryd, r.gf, r.spline_type, r.c_param
            )
        )

    level1 = np.array([r.lower for r in rows], dtype=int)
    level2 = np.array([r.upper for r in rows], dtype=int)
    strength = np.vstack(strengths) if strengths else np.zeros((0, len(T)))
    delta_e_ryd = np.array([r.delta_e_ryd for r in rows], dtype=float)
    gf = np.array([r.gf for r in rows], dtype=float)
    spline_type = np.array([r.spline_type for r in rows], dtype=int)
    c_param = np.array([r.c_param for r in rows], dtype=float)

    if atomneb_compatible:
        level1 = np.concatenate(([0], level1))
        level2 = np.concatenate(([0], level2))
        strength = np.vstack([T.reshape(1, -1), strength])
        delta_e_ryd = np.concatenate(([0.0], delta_e_ryd))
        gf = np.concatenate(([0.0], gf))
        spline_type = np.concatenate(([0], spline_type))
        c_param = np.concatenate(([0.0], c_param))

    data = {
        "atom": atom_name,
        "ion": int_to_roman(ion_stage),
        "file": str(path),
        "collision_format": fmt,
        "level1": level1,
        "level2": level2,
        "delta_e_ryd": delta_e_ryd,
        "gf": gf,
        "spline_type": spline_type,
        "c_param": c_param,
        "temperature": T,
        "strength": strength,
        "scaled_x": [r.scaled_x for r in rows],
        "scaled_y": [r.scaled_y for r in rows],
        "reference": extract_references(path),
        "atomneb_compatible": atomneb_compatible,
    }
    return _trim_info(
        data,
        {"level1", "level2", "temperature", "strength"},
        all_info,
    )


def read_omij_atomneb(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    temperature: Optional[Sequence[float]] = None,
    collision_format: str = "auto",
    root: str | Path | None = None,
    all_info: bool = False,
) -> dict:
    """Read collision strengths using AtomNeb-like row layout."""

    return read_omij(
        ion_or_root,
        atom,
        ion,
        level_num=level_num,
        temperature=temperature,
        collision_format=collision_format,
        atomneb_compatible=True,
        root=root,
        all_info=all_info,
    )


def read_ion(
    ion_or_root: str | Path,
    atom: str | None = None,
    ion: str | int | None = None,
    level_num: Optional[int] = None,
    temperature: Optional[Sequence[float]] = None,
    collision_format: str = "auto",
    atomneb_compatible: bool = False,
    root: str | Path | None = None,
    all_info: bool = False,
) -> dict:
    """Read Ej, Aij, and Ωij/Υij data for one ion."""

    chianti_root, atom_name, ion_stage = _resolve_root_atom_ion(ion_or_root, atom, ion, root)
    ion_label = f"{atom_name}_{ion_stage}"
    elj = read_elj(ion_label, level_num=level_num, root=chianti_root, all_info=all_info)
    aij = read_aij(ion_label, level_num=level_num, matrix_size=len(elj["level"]), root=chianti_root, all_info=all_info)
    omij = read_omij(
        ion_label,
        level_num=level_num,
        temperature=temperature,
        collision_format=collision_format,
        atomneb_compatible=atomneb_compatible,
        root=chianti_root,
        all_info=all_info,
    )
    return {"elj": elj, "aij": aij, "omij": omij}


def available_ions(chianti_root: str | Path) -> list[tuple[str, int]]:
    """Return all ion folders found as (atom, stage) sorted by atomic order."""

    root = Path(chianti_root)
    found: list[tuple[str, int]] = []
    for atom_dir in root.iterdir() if root.exists() else []:
        if not atom_dir.is_dir():
            continue
        atom = atom_dir.name.lower()
        for ion_dir in atom_dir.iterdir():
            if not ion_dir.is_dir():
                continue
            m = re.fullmatch(rf"{re.escape(atom)}_(\d+)", ion_dir.name.lower())
            if m:
                found.append((atom, int(m.group(1))))
    found.sort(key=lambda x: (_Z_BY_ELEMENT.get(x[0], 999), x[1]))
    return found
