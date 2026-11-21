#!/usr/bin/env python3
"""Independently audit five successful native jobs from one commit/run/attempt."""
import hashlib
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from compare_linux_arm64_exception import compare, BASELINE_SHA256

VERSION="0.3.130"
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/"qualification/baseline/scientific-baseline-full.json"
STRICT=ROOT/"qualification/baseline/compare_science.py"
PLATFORMS={
    "native-linux-x86_64": ("Linux","x86_64"),
    "native-linux-arm64": ("Linux","aarch64"),
    "native-macos-x86_64": ("Darwin","x86_64"),
    "native-macos-arm64": ("Darwin","arm64"),
    "native-windows-x86_64": ("Windows","AMD64"),
}

def require(ok,msg):
    if not ok: raise ValueError(msg)

def read(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))

def validate_platform(p, kind, version, provenance=None):
    system,arch=PLATFORMS[kind]
    doctor=read(p/"doctor.json")
    require(doctor["version"]==version and doctor["platform"]==system and doctor["architecture"]==arch and doctor["usable"],"Wrong version/host or unusable doctor")
    require(set(doctor["backends"])=={"cpp","f90","pie"} and all(x["usable"] for x in doctor["backends"].values()),"Missing backend")
    require(read(p/"abi-summary.json")=={"cpp":9,"f90":8,"pie":5},"Wrong ABI counts")
    require(not any(x["file_found"] for x in read(p/"doctor-clean.json")["backends"].values()),"Stale binaries")
    if system=="Windows":
        require(read(p/"dependency-resolution.json")["status"]=="PASS","DLL dependency resolution failed")
    hashes=(p/"sha256.txt").read_text().splitlines()
    require(len(hashes)==3 and all(len(s.split()[0])==64 for s in hashes),"Missing native hashes")
    cases=list(ET.parse(p/"pytest.xml").iter("testcase"))
    require(len(cases)>=361 and not any(c.find(t) is not None for c in cases for t in ("failure","error","skipped")),"Regression gate failed")
    a,b=[read(p/f"science-{i}.json") for i in (1,2)]
    require(a["version"]==b["version"]==version,"Science capture version mismatch")
    require(a["science"]==b["science"] and len(a["science"])==29 and sum("_mc_" in k for k in a["science"])==13,"Repeatability gate failed")
    require(all(all(d["backend_status"][k]["usable"] for k in ("cpp","f90","pie")) for d in (a,b)),"Capture missing native backend")
    results=[]
    for i in (1,2):
        cap=p/f"science-{i}.json"
        strict=subprocess.run([sys.executable,str(STRICT),str(BASE),str(cap)],capture_output=True,text=True)
        if kind=="native-linux-arm64":
            r=compare(BASE,cap,p/"doctor.json")
            require(r["status"] in ("PASS","PASS_WITH_AUTHORIZED_EXCEPTION"),"Unapproved ARM64 drift")
            require((strict.returncode==0)==(r["strict_status"]=="PASS"),"Strict/exception replay disagreement")
            if provenance is not None:
                require(read(p/f"exception-comparison-{i}.json")==r,"Native exception report differs from replay")
                require(int((p/f"strict-exit-{i}.txt").read_text())==strict.returncode,"Strict exit mismatch")
        else:
            require(strict.returncode==0,"Strict comparison failed: "+strict.stderr)
            report=json.loads(strict.stdout)
            require(report["numeric_leaves"]==596 and report["status"]=="PASS","Wrong strict count")
            require(read(p/f"comparison-{i}.json")==report,"Native strict report differs from replay")
            r=dict(status="PASS",strict_passed=596,strict_failed=0,authorized_exceptions=0,unapproved_failures=0)
        results.append(r)
    require(results[0]==results[1],"Replay dispositions differ")
    if provenance is not None:
        record=read(p/"closure-provenance.json")
        require(record==dict(**provenance,version=version,platform=system,architecture=arch,baseline_sha256=BASELINE_SHA256,native_runner_status="EXIT_0"),"Wrong commit/run/attempt or missing successful native gate")
    return dict(platform=system,architecture=arch,tests=len(cases),native_libraries=3,symbols=22,repeatability="exact",science=results[0])

def main():
    evidence,out=map(Path,sys.argv[1:3])
    summary=dict(version=VERSION,status="FAIL",platforms={},errors=[])
    try:
        require(hashlib.sha256(BASE.read_bytes()).hexdigest()==BASELINE_SHA256,"Frozen baseline changed")
        provenance=dict(commit=os.environ["GITHUB_SHA"],run_id=os.environ["GITHUB_RUN_ID"],run_attempt=os.environ["GITHUB_RUN_ATTEMPT"])
        summary.update(provenance)
        for job in ("LINUX_RESULT","MACOS_RESULT","WINDOWS_RESULT"):
            if os.environ.get(job)!="success": summary["errors"].append(job+"="+str(os.environ.get(job)))
        for kind in PLATFORMS:
            try: summary["platforms"][kind]=validate_platform(evidence/kind,kind,VERSION,provenance)
            except Exception as exc: summary["errors"].append(kind+": "+str(exc))
        if not summary["errors"] and len(summary["platforms"])==5:
            summary["status"]="PASS_WITH_AUTHORIZED_EXCEPTION" if any(p["science"]["authorized_exceptions"] for p in summary["platforms"].values()) else "PASS"
    except Exception as exc:
        summary["errors"].append(str(exc))
    out.write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary,indent=2))
    return 1 if summary["status"]=="FAIL" else 0

if __name__=="__main__": sys.exit(main())
