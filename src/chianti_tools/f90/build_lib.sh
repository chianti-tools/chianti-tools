#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
${FC:-gfortran} ${FFLAGS:--O3 -fPIC -ffree-line-length-none} -shared -o libctcel_f90.so ct_cel_backend.f90
echo "built $(pwd)/libctcel_f90.so"
