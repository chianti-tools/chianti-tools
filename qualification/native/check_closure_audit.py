#!/usr/bin/env python3
"""Replay historical artifacts only; never claims same-version native closure."""
import argparse
import json
import shutil
import tempfile
from pathlib import Path
from audit_five_platform_closure import ROOT, BASELINE_SHA256, validate_platform

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--evidence-root", type=Path, default=ROOT, help="Root of extracted historical archive (contains qualification/)")
args=parser.parse_args()
p=args.evidence_root.resolve()/"qualification/native/evidence"
if not p.is_dir():
    parser.error(f"Historical evidence missing: {p}; extract the separate evidence archive first")
items=[
    ("native-linux-x86_64",p/"linux-x86-64-v0.3.129.2","0.3.129.2"),
    ("native-linux-arm64",p/"linux-arm64-v0.3.129.1-profiles/native-linux-arm64-default/qualification-results-linux-arm64","0.3.129.1"),
    ("native-macos-x86_64",p/"macos-v0.3.127.1/x86_64","0.3.127.1"),
    ("native-macos-arm64",p/"macos-v0.3.127.1/arm64","0.3.127.1"),
    ("native-windows-x86_64",p/"windows-x86-64-v0.3.128.1","0.3.128.1"),
]
for name,path,version in items:
    result=validate_platform(path,name,version)
    print(name,version,result["science"]["status"])
    try: validate_platform(path,name,"0.3.130")
    except ValueError: pass
    else: raise AssertionError("Historical evidence accepted as new version")
# Synthetic provenance test; never write to the historical evidence.
name,src,version=items[0]
with tempfile.TemporaryDirectory() as tmp:
    d=Path(tmp)/"fixture"
    shutil.copytree(src,d)
    provenance=dict(commit="test-only",run_id="test-only",run_attempt="1")
    record=dict(**provenance,version=version,platform="Linux",architecture="x86_64",baseline_sha256=BASELINE_SHA256,native_runner_status="EXIT_0")
    (d/"closure-provenance.json").write_text(json.dumps(record))
    assert validate_platform(d,name,version,provenance)["science"]["status"]=="PASS"
    record["run_attempt"]="2"
    (d/"closure-provenance.json").write_text(json.dumps(record))
    try: validate_platform(d,name,version,provenance)
    except ValueError: pass
    else: raise AssertionError("Mixed workflow attempt accepted")
print("PASS: five historical platform replays, stale-version and mixed-attempt rejection")
