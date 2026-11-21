"""Replay indexed scientific captures and require all 25 compatibility reports."""
import hashlib
import json
from pathlib import Path
import shutil
import sys
from verify_portable_set import TARGETS, RELEASE_LABELS, verify

def main(root,out,version,commit,run_id):
    approved=root/f"approved-testpypi-{version}"
    receipt=json.loads((approved/"approval.json").read_text())
    assert receipt["status"]=="PASS" and receipt["version"]==version and receipt["publication_target"]=="TestPyPI"
    hashes=receipt["distribution_hashes"]
    assert {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (approved/"dist").iterdir()}==hashes
    normalized=out/"evidence"
    normalized.mkdir()
    # Keep evidence even when later verification fails. No distribution duplication.
    for target,(system,machine) in TARGETS.items():
        for kind in ("science","compatibility"):
            label=f"testpypi-{kind}-{target}"
            if (root/label).is_dir():shutil.copytree(root/label,normalized/label)
    for target,(system,machine) in TARGETS.items():
        summary,=(normalized/f"testpypi-science-{target}").rglob("summary.json")
        s=json.loads(summary.read_text())
        assert s["sha256"]==hashes[s["wheel"]]
        dest=root/f"portable-wheel-{target}";dest.mkdir()
        shutil.copyfile(approved/"dist"/s["wheel"],dest/s["wheel"])
        shutil.copytree(normalized/f"testpypi-science-{target}",root/f"portable-evidence-{target}")
    report=verify(root,version,commit,run_id)
    compat={}
    for target,(system,machine) in TARGETS.items():
        for py in ("3.9","3.10","3.11","3.12","3.13"):
            d=json.loads((normalized/f"testpypi-compatibility-{target}"/f"py{py}"/"compatibility.json").read_text())
            assert d["status"]=="PASS" and d["version"]==version and d["mode"]=="wheel"
            assert d["platform"]==system and d["architecture"]==machine and d["python"].startswith(py+".")
            assert d["commit"]==commit and d["run_id"]==run_id and d["native"]
            assert d["distribution"]==report["platforms"][target]["wheel"] and d["sha256"]==report["platforms"][target]["sha256"]
            assert set(d["backend_status"])=={"cpp","pie","f90"} and all(x["usable"] for x in d["backend_status"].values())
            compat[f"{target}-py{py}"]={"python":d["python"],"numpy":d["numpy"],"sha256":d["sha256"]}
    report.update(compatibility=compat,index="TestPyPI",build_run_id=receipt["run_id"],source_distribution_hash_verified=True)
    (out/"qualification.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":main(Path(sys.argv[1]),Path(sys.argv[2]),*sys.argv[3:])
