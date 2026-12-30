#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.14.1-CANDIDATE-SHA256SUMS.json" ]] || { echo 'Run from M12.14.1 candidate root' >&2; exit 1; }
export PYTHONPATH="$ROOT/src" PYTHONDONTWRITEBYTECODE=1 CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg PYTHONOPTIMIZE=0
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
BASE="${BASE:-$(dirname "$ROOT")}"
OLD10="${OLD10:-$BASE/chianti-tools-v0.6.10}"
OLD11="${OLD11:-$BASE/chianti-tools-v0.6.11}"
OLD12="${OLD12:-$BASE/chianti-tools-v0.6.12}"
SNAP="${SNAP:-$BASE/high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf}"
INPUTS="${INPUTS:-$OLD11/bhw-uniform64-full33-inputs}"
SHIELD="${SHIELD:-$OLD10/m12_10_8-shield}"
U64="${U64:-$SHIELD/u64_geometry.npz}"
A64="${A64:-$SHIELD/a64_geometry.npz}"
A128="${A128:-$OLD10/m12_10_1-a128/geometry.npz}"
STAGE="${STAGE:-$OLD11/m12_11_7-workstation/native8}"
: "${INTRINSIC:?Set INTRINSIC to original accepted M12.12.1 native512 output directory}"
LIB="${LIB:-$ROOT/src/chianti_tools/cpp/libctrt.so}"
CHIANTI="${CHIANTI:-$ROOT/chianti}"
ATOMIC="${ATOMIC:-$ROOT/atomic}"
W="$(mktemp -d "$ROOT/m12_14_1-workstation-XXXXXXXX")"
trap 'rc=$?; echo "M12.14.1 stopped ($rc); preserve $W" >&2' ERR
for f in "$SNAP" "$INPUTS/prepared.json" "$U64" "$A64" "$A128" "$STAGE/STAGE.json" "$INTRINSIC/REPORT.json" "$SHIELD/REPORT.json" "$SHIELD/final/state.npz" "$SHIELD/diagnostics.npz" "$LIB" "$CHIANTI/VERSION" "$ATOMIC/RESTORED-DATA-SHA256.json"; do
    [[ -f "$f" ]] || { echo "Missing accepted input: $f" >&2; exit 1; }
done
python -c 'import numpy, h5py, scipy, mpi4py' # existing physical provider imports MPI; no MPI launch
echo "2ebf26c836c6169f3dbf4d21917408e58ece4b2c8638e21e81a909cf31fac344  $LIB" | sha256sum -c -
cp M12.14.1-CANDIDATE-SHA256SUMS.json M12.14.1-SOURCE-DELTA.json "$W/"
python -m unittest discover -s tests -p test_m12_14_1_bhw_suite.py -v 2>&1 | tee "$W/focused.log"
! grep -qi skipped "$W/focused.log"
grep -q 'Ran 10 tests' "$W/focused.log"
# Separate measured gates; timeout retains partial output; no full-snapshot PIE or hydro scan.
timeout --signal=TERM --kill-after=30s 900s python -u qualification/amr/qualify_m12_14_1.py \
    --snapshot "$SNAP" --inputs "$INPUTS" --u64-geometry "$U64" --a64-geometry "$A64" --a128-geometry "$A128" \
    --stage "$STAGE" --intrinsic "$INTRINSIC" --out-dir "$W/suite" 2>&1 | tee "$W/suite.log"
timeout --signal=TERM --kill-after=30s 300s python -u examples/bhw_uniform64/production_m12_14_1.py \
    --suite "$W/suite" --stage "$STAGE" --inputs "$INPUTS" --shield "$SHIELD" --chianti-root "$CHIANTI" \
    --atomic-root "$ATOMIC" --library "$LIB" --out-dir "$W/agn-native512" 2>&1 | tee "$W/agn-native512.log"
python - "$W" <<'PY'
import hashlib,json,sys
from pathlib import Path
d=Path(sys.argv[1]); a=json.loads((d/'suite/REPORT.json').read_text()); b=json.loads((d/'agn-native512/REPORT.json').read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
if not (a['status']=='PASS_M12141_GEOMETRY_NATIVE_REFERENCE_PENDING_AGN_PILOT' and
        b['status']=='PASS_M12141_SCOPED_BHW_SUITE_PENDING_REVIEW' and
        b['source']==a['source'] and b['physical_suite_report_sha256']==sha(d/'suite/REPORT.json') and
        a['native']['raw_rows_verified']==512 and b['rows']==512 and b['actual_groups']==934 and
        a['peak_rss_bytes']<=1024**3 and b['peak_rss_bytes']<=1024**3 and a['wall_seconds']<900 and b['wall_seconds']<300):
    raise SystemExit('M12.14.1 resource or physical gate incomplete')
for name,expected in [('suite/production-33.csv',a['compact']['table_sha256']),
                      ('suite/matched-parent-hydro.npz',a['geometry']['product_sha256']),
                      ('suite/native512-projection-33.npz',a['native']['product_sha256']),
                      ('agn-native512/agn-native512-33.npz',b['product_sha256'])]:
    if sha(d/name)!=expected: raise SystemExit('corrupt product '+name)
print('PASS M12.14.1 integrated workstation gate; review pending')
PY
tar -czf "$W-review.tar.gz" -C "$W" .
sha256sum "$W-review.tar.gz"
printf 'PASS M12.14.1 workstation review: %s\n' "$W-review.tar.gz"
