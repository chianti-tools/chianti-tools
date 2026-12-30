#!/usr/bin/env bash
set -euo pipefail
ROOT="$(pwd -P)"
[[ -f "$ROOT/M12.14.2-CANDIDATE-SHA256SUMS.json" ]] || { echo 'Run from M12.14.2 candidate root' >&2; exit 1; }
export PYTHONPATH="$ROOT/src" PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0 CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
OUT="$(mktemp -d "$ROOT/m12_14_2-workstation-XXXXXXXX")"
finish() {
  rc=$?
  trap - EXIT
  printf '%s\n' "$rc" > "$OUT/exit-status.txt"
  local review="$OUT-review.tar.gz"
  tar -czf "$review" -C "$OUT" .
  sha256sum "$review"
  if ((rc==0)); then echo "PASS M12.14.2 workstation review pending: $review"; else echo "FAIL M12.14.2 (preserved evidence): $review" >&2; fi
  exit "$rc"
}
trap finish EXIT
cp M12.14.2-CANDIDATE-SHA256SUMS.json M12.14.2-SOURCE-DELTA.json "$OUT/"
: "${WORKSTATION:?Set WORKSTATION to exact retained superwind-1d-benchmark root}"
# ARCHIVE was an old mandatory input; only SECOND_BENCHMARK explicitly opts in.
if [[ -n "${ARCHIVE:-}" && -z "${SECOND_BENCHMARK:-}" ]]; then
  echo 'Legacy ARCHIVE variable ignored; running the single available pair.'
fi
LIB="${LIB:-$ROOT/src/chianti_tools/cpp/libctrt.so}"
ATOMIC="${ATOMIC:-$ROOT/atomic}"
D=runs/production/nei_pie_rt
SECOND=()
if [[ -n "${SECOND_BENCHMARK:-}" ]]; then
  SECOND=(--second-prim "$SECOND_BENCHMARK/$D/superwind.prim.00020.athdf" --second-uov "$SECOND_BENCHMARK/$D/superwind.uov.00020.athdf")
fi
python -m unittest discover -s tests -p test_m12_14_2_superwind.py -v 2>&1 | tee "$OUT/focused.log"
timeout 900s python -u qualification/amr/qualify_m12_14_2.py \
 --prim "$WORKSTATION/$D/superwind.prim.00020.athdf" --uov "$WORKSTATION/$D/superwind.uov.00020.athdf" \
 "${SECOND[@]}" \
 --input "$WORKSTATION/inputs/nei_pie_rt.in" --abundance "$WORKSTATION/atomic/abundances.dat" \
 --sed "$WORKSTATION/atomic/pie_rates/fixed_pie_sed_slice.spectrum1" --atomic-root "$ATOMIC" --library "$LIB" \
 --out-dir "$OUT/benchmark" 2>&1 | tee "$OUT/benchmark.log"
