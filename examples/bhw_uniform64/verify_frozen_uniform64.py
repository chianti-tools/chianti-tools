#!/usr/bin/env python3
"""Read-only authentication of the exact accepted workstation numerical run.

The compact freeze receipts are not a replacement for the workstation cubes.
Verify before copying or using those cubes as an adaptive-AMR reference.
"""
import argparse
import hashlib
import json
from pathlib import Path

EXT_SHA = "a866728af866191310ec9344bb53c061df9b11cb15d9fb193d8eb2840d923983"
STRICT_SHA = "e801ddeeedcadc2262718ba87386d7847a528b049abd4f7fe9fbaf4d11c24ec9"
RUN_SHA = "536e1edffbaf35d38f088a52869eacef3418120a7080c42d3efd21282db9823e"


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def checked(root, relative, expected):
    p = root / relative
    if not p.resolve().is_relative_to(root.resolve()) or not p.is_file():
        raise ValueError(f"missing or external file: {p}")
    if digest(p) != expected:
        raise ValueError(f"checksum mismatch: {p}")
    return p


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--strict", type=Path, required=True)
    p.add_argument("--extended", type=Path, required=True)
    p.add_argument("--inputs", type=Path, required=True)
    p.add_argument("--snapshot", type=Path)
    p.add_argument("--library", type=Path)
    p.add_argument("--manifest", type=Path, help="optional new inventory outside all run roots")
    a = p.parse_args()
    ext = json.loads(checked(a.extended, "REPORT.json", EXT_SHA).read_text())
    strict = json.loads(checked(a.strict, "REPORT.json", STRICT_SHA).read_text())
    run = json.loads(checked(a.strict, "run.json", RUN_SHA).read_text())
    identity = run["identity"]
    if ext["strict_run"] != strict["run"] or run["run"] != strict["run"]:
        raise ValueError("run identity mismatch")
    for rel, sha in identity["inputs"].items():
        checked(a.inputs, rel, sha)
    for rel, sha in ext["extended_ppv_sha256"].items():
        checked(a.extended, rel, sha)
    for rel, sha in ext["spectrum_sha256"].items():
        checked(a.extended, rel, sha)
    checked(a.extended, "coverage.csv", ext["coverage_csv_sha256"])
    for name, sha in ext["map_sha256"].items():
        checked(a.extended, "maps/" + name + ".npz", sha)
    checked(a.strict, "emitter_index.npz", strict["emitter_index_sha256"])
    checked(a.strict, "velocity_profiles.npz", strict["profiles_sha256"])
    for file, key in ((a.snapshot, "snapshot"), (a.library, "library")):
        if file is not None and digest(file) != identity[key]:
            raise ValueError(f"{key} checksum mismatch")
    print("PASS exact accepted reports, input receipts, extended numerical products, strict emitter/profile receipts")
    if a.manifest:
        roots = {"strict": a.strict, "extended": a.extended, "inputs": a.inputs}
        if any(a.manifest.resolve().is_relative_to(root.resolve()) for root in roots.values()):
            raise ValueError("manifest must be outside input and output roots")
        entries = {}
        for label, root in roots.items():
            for file in sorted(root.rglob("*")):
                if file.is_symlink():
                    raise ValueError(f"symlink requires explicit archival handling: {file}")
                if file.is_file():
                    entries[label + "/" + file.relative_to(root).as_posix()] = digest(file)
        with a.manifest.open("x") as f:
            json.dump({"strict_run": run["run"], "files": entries}, f, indent=2, sort_keys=True)
            f.write("\n")
        print(f"PASS inventoried {len(entries)} files (additional files are newly inventoried, not historical receipts)")


if __name__ == "__main__":
    main()
