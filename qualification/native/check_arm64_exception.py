#!/usr/bin/env python3
"""Offline verification of the narrowly authorized exception against archived native evidence."""
import argparse
import copy
import json
import tempfile
from pathlib import Path
from compare_linux_arm64_exception import compare,KNOWN

root=Path(__file__).resolve().parents[2]
base=root/"qualification/baseline/scientific-baseline-full.json"
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("--evidence-root", type=Path, default=root, help="Root of extracted historical archive (contains qualification/)")
args=parser.parse_args()
evidence=args.evidence_root.resolve()/"qualification/native/evidence/linux-arm64-v0.3.129.1-profiles"
profiles=sorted(evidence.glob("native-linux-arm64-*"))
if len(profiles)!=4:
    parser.error(f"Expected four historical profiles in {evidence}; extract the separate evidence archive first")
for profile in profiles:
    p=profile/"qualification-results-linux-arm64"
    a,b=[json.loads((p/f"science-{i}.json").read_text()) for i in (1,2)]
    assert a["science"]==b["science"]
    for i in (1,2):
        r=compare(base,p/f"science-{i}.json",p/"doctor.json")
        assert r["status"]=="PASS_WITH_AUTHORIZED_EXCEPTION"
        assert r["strict_passed"]==589 and r["strict_failed"]==7 and r["unapproved_failures"]==0
        assert {f["path"] for f in r["failures"]}==set(KNOWN)
p=evidence/"native-linux-arm64-default/qualification-results-linux-arm64"
a=json.loads((p/"science-1.json").read_text()); doctor=json.loads((p/"doctor.json").read_text())
with tempfile.TemporaryDirectory() as d:
    capture=Path(d)/"capture.json"; doc=Path(d)/"doctor.json"
    doc.write_text(json.dumps(doctor))
    def test(data,expected):
        capture.write_text(json.dumps(data))
        assert compare(base,capture,doc)["status"]==expected
    x=copy.deepcopy(a);x["science"]["cross_mc_numpy"][0]["samples"][7]=12345.
    test(x,"FAIL")
    x=copy.deepcopy(a);x["science"]["cross_mc_cpp"][0]["samples"][7]*=2
    test(x,"FAIL")
    x=copy.deepcopy(a);x["science"]["cross_mc_numpy"][0]["samples"][8]*=2
    test(x,"FAIL")
    x=copy.deepcopy(a);x["science"]=json.loads(base.read_text())["science"]
    test(x,"PASS")
    x=copy.deepcopy(a);x["science"]["cross_mc_numpy"][0]["samples"][7]=float("nan")
    capture.write_text(json.dumps(x))
    try: compare(base,capture,doc)
    except ValueError: pass
    else: raise AssertionError("NaN accepted")
    doctor["architecture"]="x86_64";doc.write_text(json.dumps(doctor));capture.write_text(json.dumps(a))
    try: compare(base,capture,doc)
    except ValueError: pass
    else: raise AssertionError("Non-ARM64 exception accepted")
print("PASS: eight native captures; known values only; new drift, NaN and wrong architecture rejected; strict pass preserved")
