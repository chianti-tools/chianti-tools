#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.13.6-CANDIDATE-SHA256SUMS.json" ]] || { echo "Run from M12.13.6 working directory" >&2; exit 1; }
: "${LIB:?Set LIB to exact previously accepted workstation libctrt.so}"
W="$(mktemp -d "$ROOT/m12_13_6-workstation-XXXXXXXX")"
trap 'rc=$?; echo "M12.13.6 stopped ($rc) — preserve $W" >&2' ERR
export PYTHONPATH="$ROOT/src" CHIANTI_TOOLS_NO_PROMPT=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg PYTHONOPTIMIZE=0
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python - "$LIB" "$W" <<'PY'
import hashlib,json,sys
from pathlib import Path
root=Path.cwd();lib=Path(sys.argv[1]).resolve();w=Path(sys.argv[2])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def need(ok,msg):
    if not ok:raise SystemExit(msg)
m=root/"M12.13.6-CANDIDATE-SHA256SUMS.json";d=json.loads(m.read_text())
bad=[k for k,v in d.items() if not (root/k).is_file() or sha(root/k)!=v]
need(not bad,"candidate source mismatch: "+str(bad[:10]))
prior=root/"M12.13.5-FROZEN-SHA256SUMS.json"
need(sha(prior)=="1a0c952c8273cc50e892c0f5a3eda5b7db222ad445b8e711ff1f46a6885a2102","frozen predecessor manifest mismatch")
p=json.loads(prior.read_text());need(len(p)==1864,"predecessor size")
allowed={"CHANGELOG.md","src/chianti_tools/rt/__init__.py"}
need(all(k in d and (d[k]==v or k in allowed) for k,v in p.items()),"unexpected predecessor drift")
need(all(str(x.relative_to(root)) in d for x in (root/"src/chianti_tools").rglob("*.py")),"unmanifested package Python")
statuses=["PASS_SCOPED_M12131_CORRECTED_CII_BOUND_ONLY","ACCEPTED_M12132_SCOPED_ELECTRON_SLAB","ACCEPTED_M12133_STATIC_ISOLATED_RESONANCE","ACCEPTED_M12134_PRESCRIBED_NONCOHERENT_ENERGY","ACCEPTED_M12135_SCOPED_STATIC_FORCE"]
receipts={}
for i,status in enumerate(statuses,1):
    f=root/f"frozen-references/v0.6.13-M12.13.{i}";r=json.loads((f/"ACCEPTANCE.json").read_text())
    need(r["status"]==status,"prior acceptance status")
    need(all(sha(f/k)==v for k,v in json.loads((f/"SHA256SUMS.json").read_text()).items()),"prior receipt mismatch")
    need(sha(f/"workstation-review.tar.gz")==r["archive_sha256"],"prior archive identity")
    receipts[str(i)]=dict(status=status,acceptance_sha256=sha(f/"ACCEPTANCE.json"),archive_sha256=r["archive_sha256"])
need(lib.is_file() and sha(lib)==r["native_library_sha256"],"LIB is not exact accepted workstation library; do not rebuild")
(w/"source-identity.json").write_text(json.dumps(dict(status="PASS",entries=len(d),candidate_sha256=sha(m),frozen_prior_sha256=sha(prior),prior_receipts=receipts,native_library_sha256=sha(lib),prior_science_repeated=False,native_build_repeated=False),indent=2)+"\n")
print("PASS candidate and integrated M12.13.1–5 receipt chain; reused M12.13.5 accepted library",len(d),sha(m))
PY
cp M12.13.6-CANDIDATE-SHA256SUMS.json M12.13.6-SOURCE-DELTA.json "$W/"
export CHIANTI_M12136_LIBRARY="$LIB"
python -m unittest discover -s tests -p test_m12_13_6_slab_batch.py -v 2>&1 | tee "$W/focused.log"
if grep -qi 'skipped' "$W/focused.log"; then echo "New test skipped" >&2; exit 1; fi
python qualification/amr/qualify_m12_13_6.py --report "$W/report.json" --library "$LIB" 2>&1 | tee "$W/qualification.log"
python - "$W" <<'PY'
import sys,json
from pathlib import Path
p=Path(sys.argv[1]);r=json.loads((p/"report.json").read_text())
assert r["status"]=="PASS_M12136_SCOPED_INDEPENDENT_COLUMNS" and not r["prior_science_repeated"] and not r["native_build_repeated"]
assert len(r["convergence"])==3 and len(r["performance"]["rows"])==5 and len(r["production_proxy"]["rows"])==5 and r["restart"]["identical"]
assert "Ran 10 tests" in (p/"focused.log").read_text()
for k in ("performance","production_proxy"):
    print(k,"speedup_target_met",r[k]["speedup_target_met"],"fastest",r[k]["fastest"])
PY
# Include compact individual receipts, not the native binary or atomic data.
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS M12.13.6 workstation review: %s\n' "$W-review.tar.gz"
