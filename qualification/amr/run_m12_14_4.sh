#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$PWD
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=$(mktemp -d "$ROOT/m12_14_4-workstation-XXXXXXXX")
ARCH="$D-review.tar.gz"
finish() {
    local rc=$?
    trap - EXIT
    printf '%s\n' "$rc" > "$D/exit-status.txt"
    tar -czf "$ARCH" -C "$ROOT" "${D##*/}"
    sha256sum "$ARCH"
    if ((rc==0)); then echo "M12.14.4 review pending: $ARCH"; else echo "FAIL M12.14.4 preserved: $ARCH"; fi
    exit "$rc"
}
trap finish EXIT
{
    python -m unittest discover -s tests -p test_m12_14_4_observables.py -v
    args=()
    if [[ "${M12144_ARCHIVE_ONLY:-0}" == 1 ]]; then args=(--archive-only); else args=(--stage "${STAGE:?set original accepted native8 stage directory}"); fi
    timeout 360 python -u qualification/amr/qualify_m12_14_4.py --out-dir "$D/results" "${args[@]}"
} 2>&1 | tee "$D/workstation.log"
