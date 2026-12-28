#!/usr/bin/env python3
"""Read-only identity verification of locally authorized atomic files."""
import argparse
import hashlib
import json
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("atomic_root",type=Path)
    p.add_argument("--sed",type=Path,help="Optional authorized original PG 1211+143 SED")
    a=p.parse_args()
    inv=json.loads((Path(__file__).resolve().parents[2]/"atomic/EXTERNAL-DATA-SHA256.json").read_text())
    errors=[]
    count=0
    for name,h in inv["files"].items():
        if name.startswith("atomic/"):
            file=a.atomic_root/Path(name).relative_to("atomic")
        elif a.sed is not None:
            file=a.sed
        else:
            continue
        if not file.is_file():
            errors.append(f"MISSING {name}")
        elif file.stat().st_size!=h["bytes"] or hashlib.sha256(file.read_bytes()).hexdigest()!=h["sha256"]:
            errors.append(f"MISMATCH {name}")
        else:
            count+=1
    for error in errors:
        print(error)
    print(f"Verified {count} exact identities, {len(errors)} missing/mismatched; no license determination.")
    return bool(errors)

if __name__=="__main__":
    raise SystemExit(main())
