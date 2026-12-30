#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.13.1-CORRECTED-SHA256SUMS.json" ]] || { echo "Run from corrected v0.6.13 source directory" >&2; exit 1; }
: "${PRIOR_W:?Set PRIOR_W to the original m12_13_1-workstation-UniFCAg7 directory}"
: "${LIB:?Set LIB to the original unmodified workstation libctrt.so}"
: "${CHIANTI:?Set CHIANTI to the original authorized CHIANTI 11.0.2 root}"
W="$(mktemp -d "$(dirname "$ROOT")/m12_13_1-cii-correction-XXXXXXXX")"
trap 'rc=$?; echo "M12.13.1 corrected physical gate stopped ($rc). Preserve $W and original $PRIOR_W" >&2' ERR
export PYTHONPATH="$ROOT/src" PYTHONDONTWRITEBYTECODE=1 CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Authenticate the corrected source and original evidence before the new tests.
python - "$PRIOR_W" "$LIB" "$W" <<'PY'
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path.cwd()/"qualification/amr"))
from resume_m12_13_1_cii import verify_source,validate_prior
w,lib,out=map(Path,sys.argv[1:])
r={"corrected_source":verify_source(),"prior":validate_prior(w,lib)}
(out/"preflight.json").write_text(json.dumps(r,indent=2)+"\n")
print("PASS corrected source and original receipts",r["corrected_source"]["entries"])
PY
cp M12.13.1-CORRECTED-SHA256SUMS.json M12.13.1-CORRECTION-SOURCE-DELTA.json "$W/"
# Only new correction regressions; no old tests, curves, or native build.
python -m unittest discover -s tests -p test_m12_13_1_bound_threshold_correction.py -v 2>&1 | tee "$W/focused-correction.log"
if grep -qi 'skipped' "$W/focused-correction.log"; then echo "Correction test skipped" >&2; exit 1; fi
python qualification/amr/resume_m12_13_1_cii.py --prior "$PRIOR_W" --library "$LIB" --chianti-root "$CHIANTI" --out-dir "$W" 2>&1 | tee "$W/physical-resume.log"
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS corrected physical review: %s\n' "$W-review.tar.gz"
