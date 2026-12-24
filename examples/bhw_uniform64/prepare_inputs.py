#!/usr/bin/env python3
"""Extract only authenticated reference inputs locally; never redistribute tables."""
import argparse
import hashlib
import json
import math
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


BASE_FILES={"prepared.json","illumination.json","rate_report.json","electron_rates.npz","radiation.npz"}
ADVANCED_FILES={"xray_inventory.json","high_rr.json","xray_coefficients.json",
                "hydrogenic/manifest.json","hydrogenic/coefficients.json","hydrogenic_extension.json"}


def verify_inputs(root):
    receipt=root/"input_receipt.json"
    if receipt.is_file():
        rec=json.loads(receipt.read_text()); ref=manifest(); meta=ref["physical_input_metadata"]
        if (rec.get("schema")!="bhw-direct-inputs-v2" or rec.get("snapshot_sha256")!=ref["snapshot_sha256"]
            or rec.get("sed_sha256")!=meta["sed_sha256"] or rec.get("rate_inventory_sha256")!=meta["rate_inventory_sha256"]
            or rec.get("atomic_manifest_sha256")!=ref["restored_manifest_sha256"]):
            raise ValueError("invalid direct-input provenance; rebuild with build_inputs.py")
        L=rec.get("ionizing_luminosity_erg_s",0)
        if not isinstance(L,(int,float)) or not math.isfinite(L) or L<=0:
            raise ValueError("invalid ionizing luminosity")
        provenance=rec.get("line_coefficients",{})
        recipe=Path(__file__).with_name("line_support_recipe.json")
        if (sha(recipe)!=meta["line_support_recipe_sha256"] or
            provenance.get("recipe_sha256")!=sha(recipe) or provenance.get("generated") is not True):
            raise ValueError("invalid generated line coefficient provenance")
        if rec.get("line_set")!="advanced33":
            raise ValueError("full 33-line direct input inventory required")
        expected=rec["files"]
        actual={str(p.relative_to(root)) for p in root.rglob("*") if p.is_file()}
        if set(expected)!=BASE_FILES|ADVANCED_FILES or actual!=set(expected)|{"input_receipt.json"}:
            raise ValueError("unexpected or missing direct-input files")
        for file,h in expected.items():
            if sha(root/file)!=h:raise ValueError(f"Input changed: {file}")
        return dict(expected,**{"input_receipt.json":sha(receipt)})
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
