#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
${FC:-gfortran} ${FFLAGS:--O3 -fPIC -ffree-line-length-none} -shared -o libctpop_f90.so ct_populations.f90
echo "built $(pwd)/libctpop_f90.so"
