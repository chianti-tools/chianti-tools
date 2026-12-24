#!/usr/bin/env python3
"""Extract only authenticated reference inputs locally; never redistribute tables."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tarfile
import tempfile


def sha(path):
    with Path(path).open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
        return digest.hexdigest()


def manifest():
    return json.loads(Path(__file__).with_name("reference_inputs.json").read_text())


def verify_inputs(root):
    expected = {}
    for archive in manifest()["archives"].values():
        for member in archive["members"].values():
            expected[member["file"]] = member["sha256"]
    for file, expected_hash in expected.items():
        if sha(root / file) != expected_hash:
            raise ValueError(f"Input changed: {file}")
    return expected


def extract(archive_dir, output):
    if output.exists():
        raise FileExistsError(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(dir=output.parent, prefix=".bhw-inputs-"))
    try:
        for name, spec in manifest()["archives"].items():
            path = archive_dir / name
            if sha(path) != spec["sha256"]:
                raise ValueError(f"Archive changed: {name}")
            with tarfile.open(path, "r:gz") as tar:
                for key, member in spec["members"].items():
                    found = [m for m in tar.getmembers() if m.name == key]
                    if len(found) != 1 or not found[0].isfile():
                        raise ValueError(f"Missing or unsafe member: {key}")
                    target = tmp / member["file"]
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with tar.extractfile(found[0]) as source, target.open("xb") as dest:
                        shutil.copyfileobj(source, dest)
                    if sha(target) != member["sha256"]:
                        raise ValueError(f"Input changed: {key}")
        verify_inputs(tmp)
        tmp.rename(output)
    finally:
        if tmp.exists():
            shutil.rmtree(tmp)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive-dir", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    a = ap.parse_args()
    extract(a.archive_dir, a.out_dir)
    print("PASS: authenticated local input kit (no population or emissivity checkpoints)")
