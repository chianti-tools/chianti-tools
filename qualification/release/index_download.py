"""Select the wheel via TestPyPI, then require exact approved bytes."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import urllib.request
from urllib.parse import urlsplit

INDEX="https://test.pypi.org/simple/"
def download(version, approved, out):
    hashes=json.loads(Path(approved).read_text())["distribution_hashes"]
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    assert not list(out.glob("*.whl")),out
    for i in range(6):
        result=subprocess.run([sys.executable,"-m","pip","--isolated","download","--no-cache-dir",
            "--index-url",INDEX,"--no-deps","--only-binary=:all:","--dest",str(out),"chianti-tools=="+version])
        if result.returncode==0:break
        if i==5:result.check_returncode()
        time.sleep(20)
    wheel,=out.glob("*.whl")
    assert wheel.name in hashes and hashlib.sha256(wheel.read_bytes()).hexdigest()==hashes[wheel.name]
    return wheel

def verify_index(version, approved):
    expected=json.loads(Path(approved).read_text())["distribution_hashes"]
    url=f"https://test.pypi.org/pypi/chianti-tools/{version}/json"
    for i in range(12):
        try:
            with urllib.request.urlopen(url,timeout=30) as r: d=json.load(r)
            assert d["info"]["version"]==version
            actual={x["filename"]:x["digests"]["sha256"] for x in d["urls"] if not x["yanked"]}
            assert actual==expected,(actual,expected)
            assert d["info"]["name"].lower().replace("_","-")=="chianti-tools"
            assert d["info"]["requires_python"] and d["info"]["description"]
            # Check the actual sdist bytes, not only the advertised digest.
            source, = [x for x in d["urls"] if x["filename"].endswith(".tar.gz")]
            assert urlsplit(source["url"]).scheme=="https"
            assert urlsplit(source["url"]).hostname in {"test-files.pythonhosted.org","files.pythonhosted.org"}
            with urllib.request.urlopen(source["url"],timeout=60) as r:
                assert hashlib.sha256(r.read()).hexdigest()==expected[source["filename"]]
            print("PASS TestPyPI six-file inventory and actual source archive",flush=True)
            return
        except (OSError,AssertionError):
            if i==11:raise
            time.sleep(15)

if __name__=="__main__":
    if sys.argv[1]=="inventory":verify_index(sys.argv[2],sys.argv[3])
    else:download(sys.argv[1],sys.argv[2],sys.argv[3])
