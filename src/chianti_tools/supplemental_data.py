"""Version-pinned external chianti-tools data release (no implicit network)."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import tarfile
import tempfile

from . import io
from ._cloudy_c25_manifest import CLOUDY_C25_FILES

DATA_VERSION = "1.0.0"
DATA_RECORD_ID = 25700590
DATA_DOI = "10.5281/zenodo.25700590"
DATA_CONCEPT_DOI = "10.5281/zenodo.25700589"

@dataclass(frozen=True)
class DataArchive:
    filename: str
    size: int
    sha256: str
    md5: str
    root: str
    manifest: str

    @property
    def url(self):
        return f"https://zenodo.org/records/{DATA_RECORD_ID}/files/{self.filename}?download=1"


DATA_ARCHIVES = {
    "hydrogenic_data": DataArchive("hydrogenic_data.tar.gz", 11285138,
        "20c1009777420d7b410a7ba721767efd6cc2c612ea277652d36c441b01f9cff1",
        "f09f253eeec50d4953a6cf8c49f07272", "hydrogenic_data", "SHA256SUMS.txt"),
    "heliumlike_data": DataArchive("heliumlike_data.tar.gz", 2910728,
        "608834573bc808cb9e115f96f7b89303ed5c36c94d77f3a7937e7260337fcceb",
        "6c1054fb5cd6df5051937ea6559202c6", "heliumlike_data", "SHA256SUMS.txt"),
    "rc_data": DataArchive("rc_data.tar.gz", 7827564,
        "de185f286bed9132bb10de0b6d834212acd97a81ff52402b9e7363da41caad75",
        "89ef15dccbb36a772c7d1a5273cf5754", "rc_data", "SHA256SUMS.txt"),
    "rc_oii": DataArchive("rc_oii.tar.gz", 29954104,
        "b25f5b0ba92924d55dbbe683de5dd0e094b47e7112a0cdead893ad3fcfe8ab8f",
        "6d65cfa70b949f26046a6b07ac076be6", "rc_data", "rc_o_iii_SSB17/SHA256SUMS-SSB17.txt"),
}
SEQUENCE_FILES = {
    "hydrogenic_data": ("hydro_pcs.dat", "hydro_tpnl_n100.dat", "h_coll_str.dat",
                        "h_iso_recomb.dat", "HS_e1a.dat", "HS_e2a.dat"),
    "heliumlike_data": ("he1_case_b.dat", "he1_cs.dat", "he_iso_recomb.dat",
                        "he_transprob.dat", "helike_energies.dat", "helike_pcs_topbase.dat"),
}
_ROOTS = {}


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _safe_relative(name):
    p = PurePosixPath(name)
    if p.is_absolute() or not p.parts or ".." in p.parts or "\\" in name or ":" in name:
        raise ValueError(f"Unsafe data archive path: {name!r}")
    return p


def _verify_manifest(root, manifest, *, exact=True):
    file = root / manifest
    if not file.is_file():
        raise ValueError(f"Missing checksum manifest: {file}")
    seen = set()
    for line in file.read_text(encoding="utf-8").splitlines():
        m = re.fullmatch(r"([0-9a-f]{64})  (.+)", line)
        if m is None:
            raise ValueError(f"Invalid checksum manifest entry: {line!r}")
        p = file.parent.joinpath(*_safe_relative(m[2]).parts)
        if p in seen or p == file or p.is_symlink() or not p.is_file() or sha256(p) != m[1]:
            raise ValueError(f"Data manifest integrity failure: {p}")
        seen.add(p)
    if not seen:
        raise ValueError("Empty data manifest")
    if exact and seen != {p for p in root.rglob("*") if p.is_file() and p != file}:
        raise ValueError("Data manifest coverage mismatch")


def stage_archive(key, work, *, archive=None, url=None, downloader=None):
    """Authenticate exact archive bytes, extract only regular paths and verify all members."""
    spec = DATA_ARCHIVES[key]
    work = Path(work)
    # Snapshot caller-supplied bytes before hashing to avoid a separate read changing the source.
    source = work / spec.filename
    if archive is not None:
        shutil.copyfile(Path(archive).expanduser(), source)
    else:
        (downloader or io._download_with_progress)(url or spec.url, source, label=f"downloading {spec.filename}")
    if source.stat().st_size != spec.size or sha256(source) != spec.sha256:
        raise RuntimeError(f"Zenodo data {DATA_VERSION} archive integrity check failed: {spec.filename}")
    extract = work / "extracted"
    extract.mkdir()
    seen = set()
    with tarfile.open(source, "r:gz") as tar:
        for member in tar:
            path = _safe_relative(member.name)
            if path.parts[0] != spec.root or path in seen or not (member.isfile() or member.isdir()):
                raise ValueError(f"Unexpected or duplicate data archive member: {member.name}")
            seen.add(path)
            target = extract.joinpath(*path.parts)
            if member.isdir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with tar.extractfile(member) as src, target.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
    root = extract / spec.root
    _verify_manifest(root, spec.manifest)
    return root


def install_tree(staged, dest, work, *, overwrite=False):
    """Transactional merge: preserve unrelated external files; reject symlinks/conflicts."""
    staged, dest, work = Path(staged), Path(dest), Path(work)
    if dest.is_symlink() or (dest.exists() and not dest.is_dir()):
        raise ValueError(f"Invalid data destination: {dest}")
    if not dest.exists():
        staged.rename(dest)
        return
    for path in dest.rglob("*"):
        if path.is_symlink() or not (path.is_dir() or path.is_file()):
            raise ValueError(f"Unsafe existing data destination member: {path}")
    merged = work / "merged"
    shutil.copytree(dest, merged)
    for f in staged.rglob("*"):
        p = merged / f.relative_to(staged)
        if f.is_dir():
            p.mkdir(parents=True, exist_ok=True)
            continue
        if p.exists():
            if not p.is_file():
                raise ValueError(f"Data file/directory conflict: {p}")
            if sha256(p) == sha256(f):
                continue
            if not overwrite:
                raise ValueError(f"Existing data differ: {dest / f.relative_to(staged)}; use overwrite=True")
        p.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(f, p)
    backup = work / "previous"
    dest.rename(backup)
    try:
        merged.rename(dest)
    except BaseException:
        backup.rename(dest)
        raise


def _configured(key):
    if key in _ROOTS:
        return _ROOTS[key]
    env = os.environ.get("CHIANTI_TOOLS_" + key.upper())
    if env:
        return Path(env).expanduser()
    saved = io._read_datapath_entries().get(key)
    if saved and not io._is_pytest_temp_path(saved):
        return Path(saved).expanduser()
    return io.package_root() / key


def _verify_sequence(root, key, *, hashes=True):
    root = Path(root).expanduser().resolve()
    for name in SEQUENCE_FILES[key]:
        size, digest = CLOUDY_C25_FILES[name]
        p = root / name
        if p.is_symlink() or not p.is_file() or p.stat().st_size != size or (hashes and sha256(p) != digest):
            raise ValueError(f"Missing or incompatible {key}: {p}")
    return root


def _get_sequence(key, *, verify=True):
    # Legacy Cloudy configuration remains an accepted source of unchanged sequence tables.
    from .cloudy_data import _configured_root as legacy_root
    for root in (_configured(key), legacy_root()):
        try:
            return _verify_sequence(root, key, hashes=verify)
        except (OSError, ValueError):
            pass
    return None


def _set_sequence(root, key, *, persist=True):
    root = _verify_sequence(root, key)
    _ROOTS[key] = root
    if persist:
        io._write_datapath_entry(key, root)
    return root


def _download_sequence(key, *, dest=None, archive=None, overwrite=False):
    if dest is None and not overwrite and archive is None:
        existing = _get_sequence(key)
        if existing is not None:
            return existing
    if dest is None:
        dest = io._prompt_download_destination(key, _configured(key))
    dest = Path(dest).expanduser().absolute()
    if dest.is_symlink():
        raise ValueError(f"Data destination may not be a symlink: {dest}")
    if not overwrite and archive is None:
        try:
            return _set_sequence(dest, key)
        except (OSError, ValueError):
            pass
    dest.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".chianti_data_", dir=dest.parent) as work:
        staged = stage_archive(key, work, archive=archive)
        _verify_sequence(staged, key)
        install_tree(staged, dest, work, overwrite=overwrite)
    return _set_sequence(dest, key)


def download_hydrogenic_data(*, dest=None, archive=None, overwrite=False):
    """Install the six pinned hydrogenic tables; reuse compatible legacy Cloudy data."""
    return _download_sequence("hydrogenic_data", dest=dest, archive=archive, overwrite=overwrite)


def download_heliumlike_data(*, dest=None, archive=None, overwrite=False):
    """Install six helium-like reference tables; no new physical qualification implied."""
    return _download_sequence("heliumlike_data", dest=dest, archive=archive, overwrite=overwrite)


def get_hydrogenic_root(*, verify=True):
    """Return the verified hydrogenic directory, including a compatible old Cloudy root."""
    return _get_sequence("hydrogenic_data", verify=verify)


def get_heliumlike_root(*, verify=True):
    """Return the verified helium-like directory or None."""
    return _get_sequence("heliumlike_data", verify=verify)


def set_hydrogenic_root(root, *, persist=True):
    return _set_sequence(root, "hydrogenic_data", persist=persist)


def set_heliumlike_root(root, *, persist=True):
    return _set_sequence(root, "heliumlike_data", persist=persist)


def hydrogenic_data_path(name, *, root=None):
    return _sequence_path("hydrogenic_data", name, root)


def heliumlike_data_path(name, *, root=None):
    return _sequence_path("heliumlike_data", name, root)


def _sequence_path(key, name, root):
    if name not in SEQUENCE_FILES[key]:
        raise ValueError(f"Unregistered {key} member: {name!r}")
    checked = _verify_sequence(root, key) if root is not None else _get_sequence(key)
    if checked is None:
        raise FileNotFoundError(f"{key} unavailable; use download_{key}()")
    return checked / name


def prompt_download_hydrogenic_if_missing(*, enabled=None):
    """Optional interactive installation; default no, never fetch helium-like data implicitly."""
    existing = get_hydrogenic_root(verify=False)
    if existing is not None:
        return existing
    if enabled is None:
        enabled = io._interactive_download_prompts_enabled()
    if not enabled:
        return None
    try:
        answer = input("chianti-tools: optional hydrogenic RT data were not found. "
                       "Download Zenodo v1.0.0 (~11 MB)? [y/N] ").strip().lower()
    except (EOFError, KeyboardInterrupt):
        return None
    if answer not in {"y", "yes"}:
        return None
    try:
        return download_hydrogenic_data()
    except (OSError, ValueError, RuntimeError, tarfile.TarError) as exc:
        print(f"chianti-tools: optional hydrogenic download failed: {exc}")
        return None
