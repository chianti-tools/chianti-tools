#!/usr/bin/env python3
"""M3.4 authorized, fixture-specific exception. Never used on other platforms.
Strict comparator and frozen baseline remain unchanged. Replay requires the
native doctor evidence; the live qualification runner also verifies the host.
"""
import hashlib
import json
import math
import sys
from pathlib import Path

BASELINE_SHA256 = "e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2"
EXCEPTION_ID = "CT-M3.4-ARM64-NUMPY-001"
# Exact observed ARM64 branch values from all four v0.3.129.1 profiles.
# Only these values, within the original relative tolerance, may be waived.
KNOWN = {
    "/cross_mc_numpy/0/samples/7": 10775.999424287076,
    "/cross_mc_numpy/0/samples/15": 10770.578851578324,
    "/cross_mc_numpy/0/samples/25": 10797.709009290962,
    "/cross_mc_numpy/1/err_minus": 3079.368212372199,
    "/cross_mc_numpy/1/samples/7": 11464.11536244499,
    "/cross_mc_numpy/1/samples/15": 12137.619429633505,
    "/cross_mc_numpy/1/samples/25": 12148.983950655971,
}

def require(condition, message):
    if not condition:
        raise ValueError(message)

def close(actual, expected, atol=0.):
    return math.isfinite(actual) and math.isfinite(expected) and abs(actual-expected) <= atol+1e-10*abs(expected)

def compare(baseline_path, capture_path, doctor_path):
    require(hashlib.sha256(baseline_path.read_bytes()).hexdigest() == BASELINE_SHA256, "Unexpected frozen baseline")
    a, b, doctor = [json.loads(p.read_text()) for p in (baseline_path,capture_path,doctor_path)]
    require(doctor["platform"] == "Linux" and doctor["architecture"] == "aarch64" and doctor["usable"], "Linux aarch64 native doctor evidence required")
    require(b["version"] == doctor["version"], "Capture/doctor version mismatch")
    for k in ("cpp","f90","pie"):
        require(doctor["backends"][k]["usable"] and b["backend_status"][k]["usable"], "Required native backend unavailable: "+k)
    for d in (a,b):
        require(d["science"]["pie_cpp_eval_count"] > 0, "Native PIE not exercised")
    failures = []
    count = passed = 0
    def walk(x,y,path):
        nonlocal count,passed
        if isinstance(x,dict):
            require(isinstance(y,dict) and x.keys()==y.keys(), "Shape mismatch: "+path)
            for k in x: walk(x[k],y[k],path+"/"+k)
        elif isinstance(x,list):
            require(isinstance(y,list) and len(x)==len(y), "Shape mismatch: "+path)
            for i,(u,v) in enumerate(zip(x,y)): walk(u,v,path+"/"+str(i))
        elif isinstance(x,(int,float)):
            require(type(y) in (int,float) and math.isfinite(y), "Nonfinite/non-numeric: "+path)
            count += 1
            atol=1e-13 if path.startswith(("/population_","/pie_fractions_")) else 0.
            if path == "/pie_cpp_eval_count" or close(y,x,atol):
                passed += 1
            else:
                waived=path in KNOWN and close(y,KNOWN[path])
                failures.append(dict(path=path,reference=x,actual=y,strict_status="FAIL",authorized_exception=waived))
        else:
            require(type(x)==type(y) and x==y,"Value mismatch: "+path)
    walk(a["science"],b["science"],"")
    require(count==596,"Unexpected numeric count")
    rejected=sum(not item["authorized_exception"] for item in failures)
    return dict(status="FAIL" if rejected else "PASS_WITH_AUTHORIZED_EXCEPTION" if failures else "PASS",
                strict_status="FAIL" if failures else "PASS",exception_id=EXCEPTION_ID if any(f["authorized_exception"] for f in failures) else None,
                numeric_leaves=count,strict_passed=passed,strict_failed=len(failures),authorized_exceptions=len(failures)-rejected,
                unapproved_failures=rejected,failures=failures)

if __name__ == "__main__":
    try:
        result=compare(*map(Path,sys.argv[1:4]))
    except (ValueError,KeyError,TypeError,IndexError) as exc:
        result=dict(status="FAIL",error=str(exc))
    print(json.dumps(result,indent=2,allow_nan=False))
    sys.exit(1 if result["status"]=="FAIL" else 0)
