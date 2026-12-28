#!/usr/bin/env python3
"""Fail-closed assembly: stage exact tested bytes only; never publish."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from verify_portable_set import TARGETS, verify, wheel_folder

root, out = map(Path, sys.argv[1:3])
version, commit, run_id = sys.argv[3:6]
report = verify(root, version, commit, run_id)
compat = {}
for target,(system,machine) in TARGETS.items():
    for py in ("3.10","3.11","3.12","3.13"):
        label=f"{target}-py{py}"
        grouped = root/f"compatibility-{target}"/f"py{py}"/"compatibility.json"
        legacy = root/f"compatibility-{label}"/"compatibility.json"
        assert not (grouped.exists() and legacy.exists())
        d=json.loads((grouped if grouped.exists() else legacy).read_text())
        assert d["status"]=="PASS" and d["version"]==version and d["mode"]=="wheel"
        assert d["qualification_scope"]=="installed-backend-packaging-smoke" and d["science_cases"]==0
        assert d["platform"]==system and d["architecture"]==machine
        assert d["python"].startswith(py+".") and d["native"]
        assert d["commit"]==commit and d["run_id"]==run_id
        assert d["distribution"]==report["platforms"][target]["wheel"] and d["sha256"]==report["platforms"][target]["sha256"]
        assert set(d["backend_status"])=={"cpp","f90","pie"} and all(x["usable"] for x in d["backend_status"].values())
        compat[label]={k:d[k] for k in ("python","numpy","platform","architecture")}
source_dir=root/f"release-sdist-{version}"
assert not (source_dir.exists() and (root/"candidate-sdist").exists())
sdist,=(source_dir if source_dir.exists() else root/"candidate-sdist").glob("*.tar.gz")
source={}
for mode in ("source","off"):
    d=json.loads((root/"candidate-source-evidence"/f"{mode}.json").read_text())
    assert d["status"]=="PASS" and d["version"]==version and d["mode"]==mode
    assert d["qualification_scope"]=="installed-backend-packaging-smoke" and d["science_cases"]==0
    assert d["native"]==(mode=="source") and all(x["usable"]==(mode=="source") for x in d["backend_status"].values())
    assert d["commit"]==commit and d["run_id"]==run_id
    assert d["distribution"]==sdist.name and d["sha256"]==hashlib.sha256(sdist.read_bytes()).hexdigest()
    source[mode]=d
subprocess.run([sys.executable,str(Path(__file__).with_name("check_sdist.py")),version,str(sdist)],check=True)
dist=out/"dist"
dist.mkdir(parents=True)
for target,r in report["platforms"].items():
    shutil.copyfile(wheel_folder(root,target,version)/r["wheel"],dist/r["wheel"])
shutil.copyfile(sdist,dist/sdist.name)
assert len(list(dist.iterdir()))==6
hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(dist.iterdir())}
report.update(compatibility=compat,source_install=source,distributions_sha256=hashes)
(out/"qualification.json").write_text(json.dumps(report,indent=2)+"\n")
(out/"SHA256SUMS").write_text("".join(f"{h}  dist/{n}\n" for n,h in hashes.items()))
(out/"NOT_FOR_UPLOAD.txt").write_text("Qualification candidate only. No publication authorized. Exact runtime corresponding-source and redistribution review remains required.\n")
