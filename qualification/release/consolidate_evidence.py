"""Copy diagnostics, verify downloaded copy, then remove only redundant staging artifacts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

TARGETS = ("linux-x86_64", "linux-aarch64", "macos-x86_64", "macos-arm64", "windows-x86_64")
STAGING = {"portable-evidence-"+t for t in TARGETS} | {"compatibility-"+t for t in TARGETS} | {"candidate-source-evidence"}

def inventory(root):
    return {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in root.rglob("*") if p.is_file()}

def collect(root, out):
    out.mkdir(parents=True, exist_ok=False)
    for name in sorted(STAGING):
        source = root/name
        if source.is_dir():
            shutil.copytree(source, out/name)
    for source in root.glob("chianti-tools-*-pypi-release"):
        for name in ("qualification.json","runtime-audit.json","runtime-source-approval.template.json","SHA256SUMS","NOT_FOR_UPLOAD.txt"):
            if (source/name).is_file():
                shutil.copyfile(source/name,out/name)
    for name,value in (("job-results.json",os.environ.get("JOB_RESULTS","{}")),("commit.txt",os.environ.get("GITHUB_SHA","")),("run-id.txt",os.environ.get("GITHUB_RUN_ID",""))):
        (out/name).write_text(value+"\n")
    (out/"evidence-sha256.json").write_text(json.dumps(inventory(out),indent=2,sort_keys=True)+"\n")

def cleanup(root,out,verified):
    assert inventory(out)==inventory(verified), "Uploaded evidence differs; refusing deletion"
    assert all((root/name).is_dir() and inventory(root/name) and inventory(root/name)==inventory(verified/name) for name in STAGING), "Incomplete archived staging evidence"
    results=json.loads((verified/"job-results.json").read_text())
    required = {"portable", "python-compatibility", "source", "assemble"}
    assert set(results) in (required, required | {"release-version"}) and all(x["result"] == "success" for x in results.values())
    run=os.environ["GITHUB_RUN_ID"]; repo=os.environ["GITHUB_REPOSITORY"]
    assert (verified/"run-id.txt").read_text().strip()==run
    assert (verified/"commit.txt").read_text().strip()==os.environ["GITHUB_SHA"]
    api=f"repos/{repo}/actions/runs/{run}/artifacts"
    pages=subprocess.check_output(["gh","api","--paginate","--slurp",api+"?per_page=100"],text=True)
    artifacts=[a for page in json.loads(pages) for a in page["artifacts"] if a["name"] in STAGING]
    assert len(artifacts)==len(STAGING) and {a["name"] for a in artifacts}==STAGING
    for a in artifacts:
        assert not a["expired"] and int(a["workflow_run"]["id"])==int(run)
    for a in artifacts:
        subprocess.run(["gh","api","--method","DELETE",f"repos/{repo}/actions/artifacts/{int(a['id'])}"],check=True)
        print("Removed archived staging copy:",a["name"])

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path); parser.add_argument("out",type=Path)
    parser.add_argument("--cleanup",type=Path)
    a=parser.parse_args()
    if a.cleanup: cleanup(a.root,a.out,a.cleanup)
    else: collect(a.root,a.out)
