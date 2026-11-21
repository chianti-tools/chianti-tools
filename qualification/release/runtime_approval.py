"""Fail-closed review receipt bound to exact wheel bytes, not legal certification."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import urllib.request
from urllib.parse import urlsplit
from runtime_audit import audit

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def load(p):
    return json.loads(p.read_text(encoding="utf-8"))

def candidate(root):
    q=load(root/"qualification.json")
    assert q["status"]=="PASS" and q["publication_authorized"] is False
    assert len(q["platforms"])==5 and len(q["compatibility"])==25 and set(q["source_install"])=={"source","off"}
    dist=root/"dist"
    actual={p.name:digest(p) for p in dist.iterdir() if p.is_file()}
    assert len(actual)==6 and actual==q["distributions_sha256"]
    a=audit(dist)
    assert a==load(root/"runtime-audit.json")
    return q,a

def template(root):
    q,a=candidate(root)
    rows=[]
    for wheel,w in sorted(a["wheels"].items()):
        for member,b in sorted(w["binaries"].items()):
            rows.append(dict(wheel=wheel,member=member,binary_sha256=b["sha256"],
                             candidate_origins=b["origin_candidates"],origin_sha256="",package="",
                             source_ids=[],review_notes=""))
    return dict(status="PENDING",version=q["version"],run_id=q["run_id"],commit=q["commit"],
                distribution_hashes=q["distributions_sha256"],reviewer="",
                source_access_reviewed=False,notices_reviewed=False,lgpl_reviewed=False,
                publication_authorized=False,sources={},binaries=rows)

def fetch_hash(url):
    u=urlsplit(url)
    assert u.scheme=="https" and u.hostname and not u.username and not u.password and not u.fragment
    h=hashlib.sha256()
    size=0
    with urllib.request.urlopen(urllib.request.Request(url,headers={"User-Agent":"chianti-tools-runtime-review"}),timeout=90) as response:
        assert urlsplit(response.geturl()).scheme=="https"
        while True:
            b=response.read(1024*1024)
            if not b:break
            size+=len(b)
            assert size<=2*1024**3,"source archive too large for verification"
            h.update(b)
    assert size>0
    return h.hexdigest(),size

def verify(root,receipt,run_id,version,commit):
    expected=template(root)
    assert expected["version"]==version and expected["run_id"]==run_id and expected["commit"]==commit
    for k in ("version","run_id","commit","distribution_hashes"):
        assert receipt[k]==expected[k],k
    assert receipt["status"]=="APPROVED" and receipt["reviewer"].strip()
    for k in ("source_access_reviewed","notices_reviewed","lgpl_reviewed","publication_authorized"):
        assert receipt[k] is True,k
    keys=lambda x:(x["wheel"],x["member"])
    actual={keys(x):x for x in receipt["binaries"]}
    assert len(actual)==len(receipt["binaries"])==len(expected["binaries"])
    assert set(actual)=={keys(x) for x in expected["binaries"]}
    sources=receipt["sources"]
    used=set()
    for b in expected["binaries"]:
        row=actual[keys(b)]
        assert row["binary_sha256"]==b["binary_sha256"]
        assert row["origin_sha256"] in {x["sha256_before_repair"] for x in b["candidate_origins"]}
        assert row["package"].strip() and row["review_notes"].strip()
        assert row["source_ids"] and set(row["source_ids"])<=set(sources)
        used.update(row["source_ids"])
    assert used==set(sources) and sources
    verified={}
    for key,s in sources.items():
        assert re.fullmatch(r"[0-9a-f]{64}",s["sha256"])
        assert s["description"].strip() and s["source_and_patches_reviewed"] is True
        h,size=fetch_hash(s["url"])
        assert h==s["sha256"],key
        verified[key]=dict(url=s["url"],sha256=h,bytes=size)
    return dict(status="PASS",version=version,run_id=run_id,commit=commit,
                reviewer=receipt["reviewer"],distribution_hashes=expected["distribution_hashes"],
                source_downloads=verified,publication_target="TestPyPI",
                approval_sha256=hashlib.sha256(json.dumps(receipt,sort_keys=True).encode()).hexdigest())

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("mode",choices=("template","verify"));p.add_argument("root",type=Path);p.add_argument("output",type=Path)
    p.add_argument("--receipt",type=Path);p.add_argument("--run-id");p.add_argument("--version");p.add_argument("--commit")
    a=p.parse_args()
    d=template(a.root) if a.mode=="template" else verify(a.root,load(a.receipt),a.run_id,a.version,a.commit)
    a.output.write_text(json.dumps(d,indent=2)+"\n",encoding="utf-8")
