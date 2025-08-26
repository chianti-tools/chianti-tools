#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
${FC:-gfortran} ${FFLAGS:--O3 -fPIC} -shared -o libctpop_f90.so ct_populations_f90.f90
echo "built $(pwd)/libctpop_f90.so"
