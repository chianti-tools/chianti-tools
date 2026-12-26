#!/usr/bin/env python3
"""Verify compact historical receipts without replaying accepted physics."""
import argparse
import hashlib
import json
from pathlib import Path

def digest(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
        return h.hexdigest()

def verify(root, archive_dir=None):
    rows = []
    for directory in sorted((root / "frozen-references").iterdir()):
        if not directory.is_dir():
            continue
        manifest = directory / "SHA256SUMS.json"
        plain = directory / "SHA256SUMS"
        if manifest.is_file():
            expected = json.loads(manifest.read_text())
        elif plain.is_file():
            expected = dict((p, h) for h, p in (line.split(maxsplit=1) for line in plain.read_text().splitlines() if line.strip()))
        else:
            # Earlier receipts pin historical source/archive identity, not their
            # own directory. Do not compare changed present-day source to it.
            expected = {}
        mismatches = [p for p, h in expected.items()
                      if not (directory / p).is_file() or digest(directory / p) != h]
        rows.append(dict(reference=directory.name, manifest_entries=len(expected),
                         mismatches=mismatches,
                         status=("FAIL" if mismatches else "PASS" if expected else "HISTORICAL_RECEIPT_ONLY"),
                         files={str(p.relative_to(directory)): digest(p) for p in sorted(directory.rglob("*")) if p.is_file() and "__pycache__" not in p.parts}))
    archives = []
    pinned = []
    if archive_dir:
        available = {digest(p): p.name for p in archive_dir.glob("*.tar.gz") if p.is_file()}
        for directory in sorted((root / "frozen-references").iterdir()):
            receipt = directory / "ACCEPTANCE.json"
            if not receipt.is_file():
                continue
            data = json.loads(receipt.read_text())
            for key, value in data.items():
                if "archive" in key and key.endswith("sha256") and isinstance(value, str):
                    pinned.append(dict(reference=directory.name, field=key, sha256=value, matched_archive=available.get(value), status="PASS" if value in available else "EXTERNAL_NOT_PRESENT"))
            expected = data.get("archives", data.get("original_archives", {}))
            if not isinstance(expected, dict):
                continue
            for name, h in expected.items():
                if not isinstance(h, str) or len(h) != 64:
                    continue
                p = archive_dir / name
                archives.append(dict(reference=directory.name, archive=name,
                                     status=("PASS" if digest(p) == h else "FAIL") if p.is_file() else "EXTERNAL_NOT_PRESENT"))
    return dict(status="FAIL" if any(r["status"] == "FAIL" for r in rows + archives) else "PASS_AVAILABLE_MANIFESTS",
                references=rows, named_archives=archives, historical_archive_pins=pinned)

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[2])
    p.add_argument("--archive-dir", type=Path)
    a = p.parse_args()
    result = verify(a.root, a.archive_dir)
    print(json.dumps(result, indent=2))
    raise SystemExit(result["status"] == "FAIL")
