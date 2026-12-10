"""Version-pinned CHIANTI database discovery through Zenodo metadata.

No network requests are made at import time. The ``latest`` alias resolves
the Zenodo concept record on each request. Explicit versions remain pinned.
"""
from __future__ import annotations

from collections.abc import Mapping
from functools import lru_cache
from dataclasses import dataclass
import json
import re
import urllib.request
import urllib.parse

DEFAULT_CHIANTI_VERSION = "11.0.2"
ZENODO_CONCEPT_ID = 25104155
ZENODO_RECORDS = {
    "11.0.2": 25105774,
    "11.0.1": 25105742,
    "11.0.0": 25105698,
    "10.1.0": 25105658,
    "10.0.2": 25105602,
    "10.0.1": 25105551,
    "10.0.0": 25105516,
    "9.0.1": 25105034,
    "9.0.0": 25104986,
    "8.0.7": 25104669,
    "8.0.6": 25104607,
    "8.0.2": 25104545,
    "8.0.0": 25104453,
    "7.1.4": 25104367,
    "7.1.3": 25104324,
    "7.1.2": 25104298,
    "7.1.1": 25104278,
    "7.1.0": 25104245,
    "7.0.0": 25104170,
    "6.0.1": 25104156,
}
CHIANTI_VERSIONS = tuple(ZENODO_RECORDS)
CHIANTI_VERSION_ALIASES = {
    "latest": "latest",
    "11": "11.0.2",
    "10": "10.1.0",
    "9": "9.0.1",
    "8": "8.0.7",
    "7": "7.1.4",
    "6": "6.0.1",
    "6.01": "6.0.1",
    "7.0": "7.0.0",
    "7.1": "7.1.0",
    "8.0": "8.0.0",
    "9.0": "9.0.0",
    "10.0": "10.0.0",
    "10.1": "10.1.0",
    "11.0": "11.0.0",
}


@dataclass(frozen=True)
class ChiantiArchive:
    version: str
    record_id: int
    filename: str
    url: str
    size: int
    checksum: str


def _version_key(version=None):
    key = DEFAULT_CHIANTI_VERSION if version is None else str(version).strip()
    key = CHIANTI_VERSION_ALIASES.get(key, key)
    if key != "latest" and key not in CHIANTI_VERSIONS:
        raise ValueError(f"Unknown CHIANTI version {version!r}. Known versions: {', '.join(CHIANTI_VERSIONS)}")
    return key


def _get_json(url):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "chianti-tools/0.6.2"})
    with urllib.request.urlopen(req, timeout=30) as response:
        return json.load(response)


@lru_cache(maxsize=32)
def _record(record_id):
    return _get_json(f"https://zenodo.org/api/records/{record_id}")


def resolve_chianti_archive(version=None):
    """Resolve a pinned release or discover the current concept-record version."""
    key = _version_key(version)
    if key == "latest":
        # Do not cache the moving concept record. urllib follows redirects.
        record = _get_json(f"https://zenodo.org/api/records/{ZENODO_CONCEPT_ID}")
        key = record.get("metadata", {}).get("version", "")
        if not isinstance(key, str) or not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", key):
            raise RuntimeError("Invalid latest CHIANTI version in Zenodo metadata")
        try:
            rid = int(record["id"])
        except (KeyError, ValueError, TypeError) as exc:
            raise RuntimeError("Invalid latest CHIANTI record ID") from exc
        if rid <= 0 or rid == ZENODO_CONCEPT_ID or ZENODO_RECORDS.get(key, rid) != rid:
            raise RuntimeError("Unexpected latest CHIANTI record ID")
    else:
        rid = ZENODO_RECORDS[key]
        record = _record(rid)
    if (str(record.get("id")) != str(rid) or
            str(record.get("conceptrecid")) != str(ZENODO_CONCEPT_ID) or
            record.get("metadata", {}).get("version") != key):
        raise RuntimeError(f"Unexpected Zenodo record metadata for CHIANTI {key}")
    # Historical filenames may use the older abbreviated release spelling.
    spellings = [key] + [k for k, v in CHIANTI_VERSION_ALIASES.items()
                         if v == key and "." in k]
    pattern = re.compile(r"^chianti[_-]v?(?:" + "|".join(map(re.escape, spellings))
                         + r")(?:[_-]database)?\.tar\.gz$", re.I)
    files = [f for f in record.get("files", []) if pattern.fullmatch(f.get("key", ""))]
    if len(files) != 1:
        raise RuntimeError(f"Expected one CHIANTI {key} database archive on Zenodo; found {len(files)}")
    file = files[0]
    name, size, checksum = file["key"], int(file["size"]), file["checksum"]
    if size <= 0 or not re.fullmatch(r"(?:md5:[a-fA-F0-9]{32}|sha256:[a-fA-F0-9]{64})", checksum):
        raise RuntimeError(f"Invalid Zenodo size/checksum metadata for {name}")
    url = f"https://zenodo.org/records/{rid}/files/{urllib.parse.quote(name, safe='')}?download=1"
    return ChiantiArchive(key, rid, name, url, size, checksum)


def resolve_chianti_version(version=None):
    """Return ``(version, direct Zenodo download URL)``; requires network access."""
    archive = resolve_chianti_archive(version)
    return archive.version, archive.url


class _DatabaseURLs(Mapping):
    """Backwards-compatible version-to-URL mapping with lazy metadata lookup."""
    def __iter__(self):
        return iter(CHIANTI_VERSIONS)

    def __len__(self):
        return len(CHIANTI_VERSIONS)

    def __getitem__(self, version):
        if version not in CHIANTI_VERSIONS and version not in CHIANTI_VERSION_ALIASES:
            raise KeyError(version)
        return resolve_chianti_version(version)[1]

    def __contains__(self, version):
        return version in CHIANTI_VERSIONS or version in CHIANTI_VERSION_ALIASES


CHIANTI_DATABASE_URLS = _DatabaseURLs()
