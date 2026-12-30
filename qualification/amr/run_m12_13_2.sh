#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.13.2-CANDIDATE-SHA256SUMS.json" ]] || { echo "Run from M12.13.2 working directory" >&2; exit 1; }
: "${LIB:?Set LIB to exact previously accepted workstation libctrt.so}"
W="$(mktemp -d "$ROOT/m12_13_2-workstation-XXXXXXXX")"
trap 'rc=$?; echo "M12.13.2 stopped ($rc) — preserve $W" >&2' ERR
export PYTHONPATH="$ROOT/src" CHIANTI_TOOLS_NO_PROMPT=1 PYTHONDONTWRITEBYTECODE=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python - "$LIB" "$W" <<'PY'
import hashlib,json,sys
from pathlib import Path
root=Path.cwd();lib=Path(sys.argv[1]).resolve();w=Path(sys.argv[2])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
m=root/"M12.13.2-CANDIDATE-SHA256SUMS.json";d=json.loads(m.read_text())
bad=[k for k,v in d.items() if not (root/k).is_file() or sha(root/k)!=v]
if bad:raise SystemExit("candidate source mismatch: "+str(bad[:10]))
f=root/"frozen-references/v0.6.13-M12.13.1";r=json.loads((f/"physical-resume.json").read_text())
assert r["status"]=="PASS_M12131_CORRECTED_CII_BOUND_ONLY"
assert all(sha(f/k)==v for k,v in json.loads((f/"SHA256SUMS.json").read_text()).items())
if sha(lib)!=r["prior"]["library_sha256"]:raise SystemExit("LIB is not the exact accepted workstation library; do not rebuild")
(w/"source-identity.json").write_text(json.dumps(dict(status="PASS",entries=len(d),candidate_sha256=sha(m),accepted_prior_sha256=sha(f/"ACCEPTANCE.json"),native_library_sha256=sha(lib),prior_science_repeated=False,native_build_repeated=False),indent=2)+"\n")
print("PASS candidate and reused M12.13.1 accepted library",len(d),sha(m))
PY
cp M12.13.2-CANDIDATE-SHA256SUMS.json "$W/"
export CHIANTI_M12132_LIBRARY="$LIB"
python -m unittest discover -s tests -p test_m12_13_2_electron_scattering.py -v 2>&1 | tee "$W/focused.log"
if grep -qi 'skipped' "$W/focused.log"; then echo "New test skipped" >&2; exit 1; fi
python qualification/amr/qualify_m12_13_2.py --report "$W/report.json" --library "$LIB" 2>&1 | tee "$W/qualification.log"
python - "$W/report.json" <<'PY'
import sys,json
r=json.load(open(sys.argv[1]));assert r["status"]=="PASS_M12132_SCOPED_ELECTRON_SLAB" and not r["prior_science_repeated"]
PY
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS M12.13.2 workstation review: %s\n' "$W-review.tar.gz"
