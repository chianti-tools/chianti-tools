"""Optional, version-pinned Cloudy C25.00 atomic data for RT/photoionization.

No Cloudy execution, source compilation, or coefficient regeneration occurs.
Only the accepted 43 regular files and two n=100 aliases are installed.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import sys
import tarfile
import tempfile

from . import io
from .data import _get_json
from ._cloudy_c25_manifest import CLOUDY_C25_FILES, CLOUDY_C25_ALIASES

CLOUDY_VERSION = "25.00"
CLOUDY_ZENODO_RECORD_ID = 16946071
CLOUDY_ARCHIVE_NAME = "c25.00.tar.gz"
CLOUDY_DOI = "10.5281/zenodo.16946071"
_CLOUDY_ROOT = None

@dataclass(frozen=True)
class CloudyArchive:
    version: str
    record_id: int
    filename: str
    url: str
    size: int
    checksum: str


def resolve_cloudy_archive() -> CloudyArchive:
    """Resolve only the pinned C25.00 Zenodo record; no moving latest alias."""
    rid = CLOUDY_ZENODO_RECORD_ID
    record = _get_json(f"https://zenodo.org/api/records/{rid}")
    if str(record.get("id")) != str(rid):
        raise RuntimeError("Unexpected Cloudy Zenodo record ID")
    matches = [f for f in record.get("files", []) if f.get("key") == CLOUDY_ARCHIVE_NAME]
    if len(matches) != 1:
        raise RuntimeError("Expected exactly one c25.00.tar.gz in the pinned Zenodo record")
    f = matches[0]
    try:
        size = int(f["size"])
        checksum = f["checksum"]
    except (KeyError, ValueError, TypeError) as exc:
        raise RuntimeError("Invalid Cloudy Zenodo metadata") from exc
    if size <= 0 or not isinstance(checksum, str) or not re.fullmatch(
        r"(?:md5:[a-fA-F0-9]{32}|sha256:[a-fA-F0-9]{64})", checksum
    ):
        raise RuntimeError("Invalid Cloudy Zenodo archive size or checksum")
    return CloudyArchive(CLOUDY_VERSION, rid, CLOUDY_ARCHIVE_NAME,
                         f"https://zenodo.org/records/{rid}/files/{CLOUDY_ARCHIVE_NAME}?download=1",
                         size, checksum)


def _hash(path, algorithm="sha256"):
    h = hashlib.new(algorithm, usedforsecurity=False)
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def bundled_cloudy_path() -> Path:
    """Conventional local directory, alongside chianti/ and rc_data/."""
    return io.package_root() / "cloudy_data"


def verify_cloudy_data(root, *, hashes=True) -> Path:
    """Validate the accepted C25.00 subset; reject missing/changed files.

    An upstream directory may keep the two known relative n=100 symlinks.
    Our installer uses byte-identical regular copies for portability.
    With hashes=False, only names, sizes and link targets are checked.
    """
    root = Path(root).expanduser().resolve()
    for name, (size, digest) in CLOUDY_C25_FILES.items():
        path = root / name
        if path.is_symlink() or not path.is_file() or path.stat().st_size != size:
            raise ValueError(f"Missing or incompatible Cloudy C25.00 data: {path}")
        if hashes and _hash(path) != digest:
            raise ValueError(f"Cloudy C25.00 SHA-256 mismatch: {path}")
    for name, target in CLOUDY_C25_ALIASES.items():
        path = root / name
        size, digest = CLOUDY_C25_FILES[target]
        if path.is_symlink():
            if os.readlink(path) != target or not path.is_file():
                raise ValueError(f"Unexpected Cloudy data alias: {path}")
        elif not path.is_file() or path.stat().st_size != size:
            raise ValueError(f"Missing or incompatible Cloudy data alias: {path}")
        elif hashes and _hash(path) != digest:
            raise ValueError(f"Cloudy data alias SHA-256 mismatch: {path}")
    return root


def _configured_root():
    if _CLOUDY_ROOT is not None:
        return _CLOUDY_ROOT
    for key in ("CHIANTI_TOOLS_CLOUDY_DATA", "CLOUDY_DATA"):
        if os.environ.get(key):
            return Path(os.environ[key]).expanduser()
    value = io._read_datapath_entries().get("cloudy_data")
    return Path(value).expanduser() if value and not io._is_pytest_temp_path(value) else bundled_cloudy_path()


def get_cloudy_root(*, verify=True) -> Path | None:
    """Return the available selected data root, or None if not installed/valid.

    Precedence: set_cloudy_root, CHIANTI_TOOLS_CLOUDY_DATA, CLOUDY_DATA,
    saved datapath, conventional directory. No implicit download.
    """
    try:
        return verify_cloudy_data(_configured_root(), hashes=verify)
    except (ValueError, OSError):
        return None


def set_cloudy_root(root, *, persist=True) -> Path:
    """Verify and configure existing Cloudy data without downloading."""
    global _CLOUDY_ROOT
    checked = verify_cloudy_data(root)
    _CLOUDY_ROOT = checked
    if persist:
        io._write_datapath_entry("cloudy_data", checked)
    return checked


def cloudy_data_path(name, *, root=None) -> Path:
    """Resolve a selected file only after verifying the configured data subset."""
    if name not in CLOUDY_C25_FILES and name not in CLOUDY_C25_ALIASES:
        raise ValueError(f"Unregistered C25.00 file: {name!r}")
    checked = verify_cloudy_data(root) if root is not None else get_cloudy_root()
    if checked is None:
        raise FileNotFoundError("Cloudy C25.00 supplementary RT data unavailable or invalid. "
                                "Use download_cloudy_data() or set_cloudy_root(...).")
    return checked / name


def _extract_subset(archive, dest, *, local=False):
    """Extract selected regular files, never arbitrary archive paths or links."""
    names = set(CLOUDY_C25_FILES) | set(CLOUDY_C25_ALIASES)
    seen = set()
    data_prefix = None
    with tarfile.open(archive, "r|gz") as tar:
        for member in tar:
            path = PurePosixPath(member.name)
            parts = path.parts
            name = path.name
            if name not in names:
                continue
            # Accept release data/ or c25.00/data/, or flat supplied subset.
            prefix = parts[:-1]
            allowed = (prefix == ("data",) or
                       (len(prefix) == 2 and prefix[1] == "data" and prefix[0] not in ("/", "..")))
            if local and not prefix:
                allowed = True
            if not allowed:
                continue
            if path.is_absolute() or ".." in parts or "\\" in member.name:
                raise RuntimeError(f"Unsafe selected Cloudy archive member: {member.name}")
            if data_prefix is None:
                data_prefix = prefix
            if prefix != data_prefix or name in seen:
                raise RuntimeError(f"Duplicate or ambiguous selected Cloudy member: {name}")
            seen.add(name)
            if name in CLOUDY_C25_ALIASES:
                target = CLOUDY_C25_ALIASES[name]
                if member.issym():
                    if member.linkname != target:
                        raise RuntimeError(f"Unexpected Cloudy alias target: {name}")
                    continue
                size, expected = CLOUDY_C25_FILES[target]
            else:
                size, expected = CLOUDY_C25_FILES[name]
            if not member.isfile() or member.size != size:
                raise RuntimeError(f"Unexpected Cloudy file type/size: {name}")
            h = hashlib.sha256()
            with tar.extractfile(member) as stream, (dest / name).open("xb") as output:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    h.update(block)
                    output.write(block)
            if h.hexdigest() != expected:
                raise RuntimeError(f"Cloudy selected-file SHA-256 mismatch: {name}")
    if seen != names:
        raise RuntimeError("Missing Cloudy C25.00 selected files: " + ", ".join(sorted(names-seen)))
    for name, target in CLOUDY_C25_ALIASES.items():
        if not (dest/name).exists():
            shutil.copyfile(dest/target, dest/name)
    verify_cloudy_data(dest)


def download_cloudy_data(*, dest=None, archive=None) -> Path:
    """Download C25.00 from Zenodo and retain only the 45 selected entries.

    Alternatively pass archive=... for a local c25.00.tar.gz or the original
    selected data.tar.gz. Verify every selected file; never overwrite a
    nonempty incompatible destination. Existing valid data are reused offline.
    The full compressed download is temporary and deleted on exit.
    """
    if dest is None:
        existing = get_cloudy_root()
        if existing is not None:
            return existing
        dest = io._prompt_download_destination("Cloudy supplementary RT", _configured_root())
    dest = Path(dest).expanduser().absolute()
    if dest.is_symlink():
        raise ValueError(f"Cloudy download destination may not be a symlink: {dest}")
    if dest.exists():
        if not dest.is_dir():
            raise ValueError(f"Cloudy destination is not a directory: {dest}")
        if any(dest.iterdir()):
            return set_cloudy_root(dest)  # incompatible existing data fail closed
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".cloudy_download_", dir=dest.parent) as work:
        work = Path(work)
        staged = work/"selected"
        staged.mkdir()
        local = archive is not None
        if local:
            source = Path(archive).expanduser().resolve(strict=True)
        else:
            metadata = resolve_cloudy_archive()
            source = work/metadata.filename
            print(f"chianti-tools: downloading Cloudy C25.00 from Zenodo ({metadata.size/1024**2:.1f} MiB)")
            io._download_with_progress(metadata.url, source, label="downloading Cloudy C25.00")
            algorithm, expected = metadata.checksum.split(":", 1)
            if source.stat().st_size != metadata.size or _hash(source, algorithm).lower() != expected.lower():
                raise RuntimeError("Cloudy Zenodo archive integrity check failed")
        _extract_subset(source, staged, local=local)
        # All verification finished before the existing destination is touched.
        if dest.exists():
            dest.rmdir()  # refuses a directory populated concurrently
        staged.rename(dest)
    result = set_cloudy_root(dest)
    print(f"chianti-tools: verified Cloudy C25.00 supplementary atomic data in {result}")
    return result


def prompt_download_cloudy_if_missing(*, enabled=None) -> Path | None:
    """Offer optional supplementary RT data interactively, defaulting to no."""
    # Verify content only when actually requested; importing ordinary diagnostics
    # never hashes 100 MiB or reaches the network.
    existing = get_cloudy_root(verify=False)
    if existing is not None:
        return existing
    if enabled is None:
        enabled = io._interactive_download_prompts_enabled()
    if not enabled:
        return None
    try:
        answer = input(
            "chianti-tools: optional Cloudy C25.00 supplementary atomic data "
            "for RT/photoionization were not found. Download from Zenodo "
            "(approximately 1 GB transfer, ~110 MB retained)? [y/N] "
        ).strip().lower()
    except (EOFError, KeyboardInterrupt):
        return None
    if answer not in {"y", "yes"}:
        return None
    try:
        return download_cloudy_data()
    except (OSError, ValueError, RuntimeError, tarfile.TarError) as exc:
        print(f"chianti-tools: optional Cloudy data download failed: {exc}. "
              "Ordinary diagnostics remain available; retry download_cloudy_data() later.",
              file=sys.stderr)
        return None
