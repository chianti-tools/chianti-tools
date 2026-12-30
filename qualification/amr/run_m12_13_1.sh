#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.13.1-CANDIDATE-SHA256SUMS.json" && -d "$ROOT/src/chianti_tools" ]] || { echo "Run from extracted v0.6.13 candidate" >&2; exit 1; }
W="$(mktemp -d "$(dirname "$ROOT")/m12_13_1-workstation-XXXXXXXX")"
trap 'rc=$?; echo "M12.13.1 stopped (status $rc), preserve evidence in $W" >&2' ERR
export PYTHONPATH="$ROOT/src" PYTHONDONTWRITEBYTECODE=1 CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
: "${CHIANTI:?Set CHIANTI to authorized CHIANTI 11.0.2 root}"
Z="${Z:-6}"; Q="${Q:-1}"; MASS_U="${MASS_U:-12.011}"
python - "$W" <<'PY'
import hashlib,json,sys
from pathlib import Path
root=Path.cwd();w=Path(sys.argv[1]);p=root/"M12.13.1-CANDIDATE-SHA256SUMS.json"
d=json.loads(p.read_text());sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
bad=[k for k,v in d.items() if not (root/k).is_file() or sha(root/k)!=v]
if bad:raise SystemExit("candidate source identity mismatch: "+str(bad[:20]))
(w/"source-identity.json").write_text(json.dumps(dict(status="PASS",entries=len(d),candidate_sha256=sha(p)),indent=2)+"\n")
print("PASS exact candidate",len(d),sha(p))
PY
cp M12.13.1-CANDIDATE-SHA256SUMS.json "$W/"
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1 2>&1 | tee "$W/build.log"
export CHIANTI_M12131_LIBRARY="$ROOT/src/chianti_tools/cpp/libctrt.so"
python -m unittest discover -s tests -p test_m12_13_1_absorber_levels.py -v 2>&1 | tee "$W/focused.log"
if grep -qi 'skipped' "$W/focused.log"; then echo "New focused test skipped" >&2; exit 1; fi
python qualification/amr/qualify_m12_13_1.py --report "$W/qualification.json" \
  --library "$CHIANTI_M12131_LIBRARY" --chianti-root "$CHIANTI" --ion "$Z" "$Q" --mass-u "$MASS_U" 2>&1 | tee "$W/qualification.log"
python - "$W/qualification.json" <<'PY'
import json,sys
r=json.load(open(sys.argv[1]))
assert r["status"]=="PASS_M12131_MANUFACTURED"
assert r["physical"]["status"]=="PASS_PINNED_CHIANTI_SELECTED_ION"
assert not r["previous_science_repeated"]
PY
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS workstation review: %s\n' "$W-review.tar.gz"
