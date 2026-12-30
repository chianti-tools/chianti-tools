#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$PWD
export PYTHONPATH="$ROOT/src" PYTHONDONTWRITEBYTECODE=1 CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg PYTHONOPTIMIZE=0
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
W=$(mktemp -d "$ROOT/m12_14_5-workstation-XXXXXXXX")
finish(){
  rc=$?; trap - EXIT
  printf '%s\n' "$rc" > "$W/exit-status.txt"
  tar -czf "$W-review.tar.gz" -C "$ROOT" "${W##*/}"
  sha256sum "$W-review.tar.gz"
  if ((rc==0)); then echo "M12.14.5 review pending: $W-review.tar.gz"; else echo "FAIL M12.14.5 preserved: $W-review.tar.gz"; fi
  exit "$rc"
}
trap finish EXIT
{
python -m unittest discover -s tests -p test_m12_14_5_resource.py -v
args=(); rebuilt=()
if [[ -n "${M12145_REBUILT_SHA256:-}" ]]; then rebuilt=(--rebuilt-library-sha256 "$M12145_REBUILT_SHA256"); fi
if [[ -n "${STAGE:-}" ]]; then args=(--stage "$STAGE"); fi
timeout 120s python -u qualification/amr/qualify_m12_14_5.py --out-dir "$W/plan" "${args[@]}" "${rebuilt[@]}"
if [[ "${M12145_RUN_PILOT:-0}" == 1 ]]; then
  : "${STAGE:?set exact retained weak-stage8}"
  : "${INPUTS:?set accepted BHW kit}"
  : "${SHIELD:?set accepted fixed global shield}"
  LIB="${LIB:-$ROOT/src/chianti_tools/cpp/libctrt.so}"
  CHIANTI="${CHIANTI:-$ROOT/chianti}"
  ATOMIC="${ATOMIC:-$ROOT/atomic}"
  timeout --signal=TERM --kill-after=15s 600s python -u examples/bhw_uniform64/production_m12_14_5.py --stage "$STAGE" --inputs "$INPUTS" --shield "$SHIELD" --chianti-root "$CHIANTI" --atomic-root "$ATOMIC" --library "$LIB" --out-dir "$W/native4096" "${rebuilt[@]}"
else
  echo 'PLAN ONLY — physical pilot not launched'
fi
} 2>&1 | tee "$W/workstation.log"
