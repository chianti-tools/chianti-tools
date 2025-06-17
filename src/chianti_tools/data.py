"""CHIANTI database download registry.

The URLs are official CHIANTI database tarballs listed at
https://download.chiantidatabase.org/ .
"""

from __future__ import annotations

from collections import OrderedDict

CHIANTI_DATABASE_URLS = OrderedDict([
    ("11.0.2", "https://download.chiantidatabase.org/CHIANTI_11.0.2_database.tar.gz"),
    ("11.0", "https://download.chiantidatabase.org/CHIANTI_11.0_database.tar.gz"),
    ("10.1", "https://download.chiantidatabase.org/CHIANTI_10.1_database.tar.gz"),
    ("10.0.2", "https://download.chiantidatabase.org/CHIANTI_10.0.2_database.tar.gz"),
    ("10.0.1", "https://download.chiantidatabase.org/CHIANTI_10.0.1_database.tar.gz"),
    ("10.0", "https://download.chiantidatabase.org/CHIANTI_10.0_database.tar.gz"),
    ("9.0.1", "https://download.chiantidatabase.org/CHIANTI_v9.0.1_database.tar.gz"),
    ("9.0", "https://download.chiantidatabase.org/CHIANTI_v9.0_database.tar.gz"),
    ("8.0.7", "https://download.chiantidatabase.org/CHIANTI_v8.0.7_database.tar.gz"),
    ("8.0.6", "https://download.chiantidatabase.org/CHIANTI_v8.0.6_database.tar.gz"),
    ("8.0.2", "https://download.chiantidatabase.org/CHIANTI_v8.0.2_database.tar.gz"),
    ("8.0", "https://download.chiantidatabase.org/CHIANTI_v8.0_database.tar.gz"),
    ("7.1.4", "https://download.chiantidatabase.org/CHIANTI_v7.1.4_database.tar.gz"),
    ("7.1.3", "https://download.chiantidatabase.org/CHIANTI_v7.1.3_database.tar.gz"),
    ("7.1.2", "https://download.chiantidatabase.org/CHIANTI_v7.1.2_database.tar.gz"),
    ("7.1.1", "https://download.chiantidatabase.org/CHIANTI_v7.1.1_database.tar.gz"),
    ("7.1", "https://download.chiantidatabase.org/CHIANTI_v7.1_database.tar.gz"),
    ("7.0", "https://download.chiantidatabase.org/CHIANTI_v7.0_database.tar.gz"),
    ("6.01", "https://download.chiantidatabase.org/CHIANTI_v6.01_database.tar.gz"),
])

# Aliases used by download_chianti(version=...).  Major versions resolve to the
# newest available release in that major series.
CHIANTI_VERSION_ALIASES = {
    "11": "11.0.2",
    "10": "10.1",
    "9": "9.0.1",
    "8": "8.0.7",
    "7": "7.1.4",
    "6": "6.01",
    "latest": "11.0.2",
}


def resolve_chianti_version(version: str | int | None = None) -> tuple[str, str]:
    """Resolve a CHIANTI version or alias to ``(version, url)``."""

    key = "latest" if version is None else str(version).strip()
    key = CHIANTI_VERSION_ALIASES.get(key, key)
    if key not in CHIANTI_DATABASE_URLS:
        known = ", ".join(CHIANTI_DATABASE_URLS.keys())
        aliases = ", ".join(f"{k}->{v}" for k, v in CHIANTI_VERSION_ALIASES.items())
        raise ValueError(f"Unknown CHIANTI version {version!r}. Known versions: {known}. Aliases: {aliases}.")
    return key, CHIANTI_DATABASE_URLS[key]
