#!/usr/bin/env python3
"""Verify a same-run five-platform repaired wheel and consumer evidence set."""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "qualification/portable"))
import qualify_wheel as guard

TARGETS = {
    "linux-x86_64": ("Linux", "x86_64"),
    "linux-aarch64": ("Linux", "aarch64"),
    "macos-x86_64": ("Darwin", "x86_64"),
    "macos-arm64": ("Darwin", "arm64"),
    "windows-x86_64": ("Windows", "AMD64"),
}
RELEASE_LABELS = dict(zip(TARGETS, ("linux", "linux-arm64", "macos-x86_64", "macos-arm64", "windows")))

def wheel_folder(root, target, version):
    release = root / f"release-wheel-{RELEASE_LABELS[target]}-{version}"
    legacy = root / f"portable-wheel-{target}"
    assert not (release.exists() and legacy.exists()), target
    return release if release.exists() else legacy

BASE = ROOT / "qualification/baseline/scientific-baseline-full.json"


def verify(root, version, commit, run_id):
    assert hashlib.sha256(BASE.read_bytes()).hexdigest() == "e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2"
    results = {}
    for target, (system, machine) in TARGETS.items():
        wheel, = wheel_folder(root, target, version).glob("*.whl")
        summary, = (root / f"portable-evidence-{target}").rglob("summary.json")
        folder = summary.parent
        d = json.loads(summary.read_text())
        expected = dict(status="PASS", version=version, system=system, architecture=machine,
                        wheel=wheel.name, sha256=hashlib.sha256(wheel.read_bytes()).hexdigest(),
                        science_cases=0, qualification_scope="installed-backend-packaging-smoke", run_id=run_id, commit=commit)
        assert all(d[k] == v for k, v in expected.items()), (target, d)
        guard.SYSTEM, guard.MACHINE, guard.VERSION = system, machine, version
        pre, suf = {"Linux":("lib",".so"), "Darwin":("lib",".dylib"), "Windows":("",".dll")}[system]
        guard.LIBS = {f"chianti_tools/{folder}/{pre}{stem}{suf}" for folder,stem in
                      (("cpp","ctcel"),("cpp","ctpie"),("f90","ctcel_f90"))}
        payloads = guard.inspect(wheel)
        with zipfile.ZipFile(wheel) as z:
            dist, = {n.split("/")[0] for n in z.namelist() if n.endswith(".dist-info/METADATA")}
            prefix = dist + "/licenses/runtime/"
            for name in ("GPL-3.0.txt","LGPL-2.1.txt","LGPL-3.0.txt","GCC-Runtime-Library-Exception-3.1.txt","NOTICE.txt","provenance.json"):
                assert z.read(prefix + name), (target, name)
            prov = json.loads(z.read(prefix + "provenance.json"))
            assert prov["system"] == system and prov["architecture"] == machine
            assert prov["gcc_version"] and prov["runtime_packages"] and prov["gcc_upstream_source"]
        smoke = json.loads((folder / "smoke.json").read_text())
        doctor = json.loads((folder / "doctor.json").read_text())
        assert smoke["status"] == "PASS" and smoke["native"] and smoke["mode"] == "wheel"
        assert smoke["qualification_scope"] == "installed-backend-packaging-smoke" and smoke["science_cases"] == 0
        assert smoke["version"] == version and smoke["sha256"] == expected["sha256"] and smoke["distribution"] == wheel.name
        assert smoke["platform"] == system and smoke["architecture"] == machine
        assert smoke["commit"] == commit and smoke["run_id"] == run_id
        assert set(smoke["backend_status"]) == {"cpp","f90","pie"} and all(x["usable"] for x in smoke["backend_status"].values())
        assert doctor["usable"] and doctor["version"] == version and doctor["platform"] == system and doctor["architecture"] == machine
        deps = json.loads((folder / "dependencies.json").read_text())
        assert set(deps) == set(payloads) and all(deps.values())
        if system == "Linux":
            assert not any(json.loads((folder / "consumer-environment.json").read_text())["tools"].values())
        results[target] = {"wheel":wheel.name,"sha256":expected["sha256"],"binary_count":len(payloads),
                           "qualification_scope":"installed-backend-packaging-smoke","science_cases":0}
        print("PASS", target, wheel.name, flush=True)
    return {"status":"PASS","version":version,"commit":commit,"run_id":run_id,"platforms":results,
            "publication_authorized":False,"runtime_source_review":"pending before public distribution"}


if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("artifacts",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--version",required=True);p.add_argument("--commit",required=True);p.add_argument("--run-id",required=True)
    a=p.parse_args()
    report=verify(a.artifacts,a.version,a.commit,a.run_id)
    a.output.write_text(json.dumps(report,indent=2)+"\n")
