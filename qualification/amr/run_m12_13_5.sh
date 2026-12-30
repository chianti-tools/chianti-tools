#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.13.5-CANDIDATE-SHA256SUMS.json" ]] || { echo "Run from M12.13.5 working directory" >&2; exit 1; }
: "${LIB:?Set LIB to exact previously accepted workstation libctrt.so}"
W="$(mktemp -d "$ROOT/m12_13_5-workstation-XXXXXXXX")"
trap 'rc=$?; echo "M12.13.5 stopped ($rc) — preserve $W" >&2' ERR
export PYTHONPATH="$ROOT/src" CHIANTI_TOOLS_NO_PROMPT=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python - "$LIB" "$W" <<'PY'
import hashlib,json,sys
from pathlib import Path
root=Path.cwd();lib=Path(sys.argv[1]).resolve();w=Path(sys.argv[2])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def need(ok,msg):
    if not ok:raise SystemExit(msg)
m=root/"M12.13.5-CANDIDATE-SHA256SUMS.json";d=json.loads(m.read_text())
bad=[k for k,v in d.items() if not (root/k).is_file() or sha(root/k)!=v]
need(not bad,"candidate source mismatch: "+str(bad[:10]))
prior=root/"M12.13.4-FROZEN-SHA256SUMS.json"
need(sha(prior)=="964edbb85958e10cb908aff473ff522f25668f34edf51f5ac439f807f4931668","frozen predecessor manifest mismatch")
p=json.loads(prior.read_text());need(len(p)==1845,"predecessor size")
allowed={"CHANGELOG.md","src/chianti_tools/rt/__init__.py"}
need(all(k in d and (d[k]==v or k in allowed) for k,v in p.items()),"unexpected predecessor drift")
f=root/"frozen-references/v0.6.13-M12.13.4";r=json.loads((f/"ACCEPTANCE.json").read_text())
need(r["status"]=="ACCEPTED_M12134_PRESCRIBED_NONCOHERENT_ENERGY","prior acceptance status")
need(all(sha(f/k)==v for k,v in json.loads((f/"SHA256SUMS.json").read_text()).items()),"prior receipt mismatch")
need(lib.is_file() and sha(lib)==r["native_library_sha256"],"LIB is not exact accepted workstation library; do not rebuild")
(w/"source-identity.json").write_text(json.dumps(dict(status="PASS",entries=len(d),candidate_sha256=sha(m),frozen_prior_sha256=sha(prior),accepted_prior_sha256=sha(f/"ACCEPTANCE.json"),native_library_sha256=sha(lib),prior_science_repeated=False,native_build_repeated=False),indent=2)+"\n")
print("PASS candidate and reused M12.13.4 accepted library",len(d),sha(m))
PY
cp M12.13.5-CANDIDATE-SHA256SUMS.json M12.13.5-SOURCE-DELTA.json "$W/"
export CHIANTI_M12135_LIBRARY="$LIB"
python -m unittest discover -s tests -p test_m12_13_5_radiation_force.py -v 2>&1 | tee "$W/focused.log"
if grep -qi 'skipped' "$W/focused.log"; then echo "New test skipped" >&2; exit 1; fi
python qualification/amr/qualify_m12_13_5.py --report "$W/report.json" --library "$LIB" 2>&1 | tee "$W/qualification.log"
python - "$W" <<'PY'
import sys,json
from pathlib import Path
p=Path(sys.argv[1]);r=json.loads((p/"report.json").read_text())
assert r["status"]=="PASS_M12135_SCOPED_STATIC_FORCE" and not r["prior_science_repeated"] and not r["native_build_repeated"] and len(r["cases"])==10
assert "Ran 10 tests" in (p/"focused.log").read_text()
PY
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS M12.13.5 workstation review: %s\n' "$W-review.tar.gz"
