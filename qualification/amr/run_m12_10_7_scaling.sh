#!/usr/bin/env bash
# Run from package root. For Open MPI optionally set MPIEXEC_FLAGS="--bind-to none".
# Do not share physical cores deliberately unless benchmarking oversubscription.
set -euo pipefail
: "${LIB:?set LIB to the newly built libctrt.so}"
: "${PERF_OUT:?set PERF_OUT to a fresh directory (or existing with RESUME=1)}"
: "${RESUME:=0}"
: "${WORKLOAD:=fixture}"
: "${STRONG_RAYS:=8192}"
: "${WEAK_RAYS:=1024}"
: "${REPEAT:=5}"
: "${MPIEXEC:=mpiexec}"
: "${PYTHON:=python}"
export OMP_DYNAMIC=FALSE OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Shell words used only for explicit launcher flags, not input paths.
read -ra launch_flags <<< "${MPIEXEC_FLAGS:-}"
if [[ "$RESUME" == 1 ]]; then
  [[ -d "$PERF_OUT" ]] || { echo "RESUME=1 requires an existing PERF_OUT" >&2; exit 1; }
elif [[ "$RESUME" == 0 ]]; then
  mkdir "$PERF_OUT"
else
  echo "RESUME must be 0 or 1" >&2; exit 1
fi
args=(--library "$LIB" --atomic-root "${ATOMIC_ROOT:-$PWD/atomic}" --workload "$WORKLOAD" --repeat "$REPEAT")
if [[ "$WORKLOAD" == bhw ]]; then
  : "${INPUTS:?set INPUTS}" "${EM:?set EM}" "${BF:?set BF}"
  args+=(--inputs "$INPUTS" --emission-reference "$EM" --bound-free-run "$BF")
fi
# Resume only completed compatible receipts. A partial directory is never
# overwritten; an earlier failed log without a directory is archived.
check_completed() {
  "$PYTHON" - "$1/REPORT.json" "$2" "$3" "$4" "$5" "$WORKLOAD" "$REPEAT" "$LIB" <<'PYCODE'
import hashlib,json,math,sys
from pathlib import Path
path,mode,ranks,threads,rays,workload,repeat,lib=sys.argv[1:]
ranks,threads,rays,repeat=map(int,(ranks,threads,rays,repeat))
x=json.loads(Path(path).read_text())
if (x['status']!='PASS_MATCHED_TRANSPORT' or
    (x['mode'],x['ranks'],x['threads'],x['rays'],x['workload'])!=(mode,ranks,threads,rays,workload) or
    x['observed_openmp_threads']!=[threads]*ranks or
    x['native_library']['library_sha256']!=hashlib.sha256(Path(lib).read_bytes()).hexdigest() or
    any(len(x['samples_seconds'][k])!=repeat or not all(math.isfinite(v) and v>0 for v in x['samples_seconds'][k]) for k in ('numpy','native')) or
    len(x['max_errors'])!=4 or any(not math.isfinite(v) or not 0<=v<=lim for v,lim in zip(x['max_errors'],(2e-10,2e-10,2e-10,2e-12)))):
    raise ValueError('incompatible completed receipt: '+path)
print('REUSE completed matched receipt:',path,flush=True)
PYCODE
}
archive_failed_log() {
  if [[ -e "$1.log" ]]; then
    local old
    old=$(mktemp "$1.failed.XXXXXX.log")
    mv "$1.log" "$old"
    echo "Preserved previous log: $old"
  fi
}
for pair in '1 1' '2 1' '4 1' '8 1' '4 2' '2 4' '1 8'; do
  read -r ranks threads <<< "$pair"
  d="$PERF_OUT/strong-${ranks}x${threads}"
  if [[ "$RESUME" == 1 && -e "$d" ]]; then
    check_completed "$d" strong "$ranks" "$threads" "$STRONG_RAYS" || exit 1
    continue
  fi
  if [[ "$RESUME" == 1 ]]; then archive_failed_log "$d"; fi
  ref=()
  if [[ "$pair" != '1 1' ]]; then ref=(--reference "$PERF_OUT/strong-1x1/REPORT.json"); fi
  OMP_NUM_THREADS="$threads" "$MPIEXEC" "${launch_flags[@]}" -n "$ranks" "$PYTHON" -u qualification/amr/benchmark_m12_10_7.py \
      "${args[@]}" "${ref[@]}" --mode strong --rays "$STRONG_RAYS" --threads "$threads" --out-dir "$d" 2>&1 | tee "$d.log"
done
for ranks in 1 2 4 8; do
  d="$PERF_OUT/weak-${ranks}x1"
  if [[ "$RESUME" == 1 && -e "$d" ]]; then
    check_completed "$d" weak "$ranks" 1 "$((WEAK_RAYS*ranks))" || exit 1
    continue
  fi
  if [[ "$RESUME" == 1 ]]; then archive_failed_log "$d"; fi
  OMP_NUM_THREADS=1 "$MPIEXEC" "${launch_flags[@]}" -n "$ranks" "$PYTHON" -u qualification/amr/benchmark_m12_10_7.py \
      "${args[@]}" --mode weak --rays "$WEAK_RAYS" --threads 1 --out-dir "$d" 2>&1 | tee "$d.log"
done
"$PYTHON" qualification/amr/summarize_m12_10_7.py --run-dir "$PERF_OUT"
