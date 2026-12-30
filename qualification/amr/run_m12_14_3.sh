#!/usr/bin/env bash
# Run only the new comparison campaign. No writes outside candidate directory.
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT=$PWD
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONDONTWRITEBYTECODE=1
D=$(mktemp -d "$ROOT/m12_14_3-workstation-XXXXXXXX")
ARCH="$D-review.tar.gz"
finish() {
    local code=$?
    trap - EXIT
    printf '%s\n' "$code" > "$D/exit-status.txt"
    tar -czf "$ARCH" -C "$ROOT" "${D##*/}"
    sha256sum "$ARCH"
    if ((code==0)); then echo "PASS M12.14.3 workstation review pending: $ARCH"; else echo "FAIL M12.14.3 (preserved evidence): $ARCH"; fi
    exit "$code"
}
trap finish EXIT
{
    python -m unittest discover -s tests -p test_m12_14_3_comparisons.py -v
    resume=()
    if [[ -n "${M12143_RESUME_REVIEW:-}" ]]; then resume=(--resume-review "$M12143_RESUME_REVIEW" --patched-xstar-sha256 "${M12143_PATCHED_XSTAR_SHA256:?set expected patched XSTAR SHA256}" --resolved32-review "${M12143_RESOLVED32_REVIEW:?set authenticated resolved32 review}"); fi
    timeout 1200 python -u qualification/amr/qualify_m12_14_3.py --out-dir "$D/results" \
        --cloudy-exe "${CLOUDY_EXE:?set CLOUDY_EXE}" --cloudy-data "${CLOUDY_DATA:?set CLOUDY_DATA}" \
        --cloudy-version "${CLOUDY_VERSION:-25.00}" --external-rss-mib "${M12143_EXTERNAL_RSS_MIB:-1024}" --headas "${HEADAS:?initialize HEASoft}" \
        --atomic-root "${ATOMIC:-$ROOT/atomic}" --library "${LIB:-$ROOT/src/chianti_tools/cpp/libctrt.so}" "${resume[@]}"
} 2>&1 | tee "$D/workstation.log"
