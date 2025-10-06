#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${here}/libctcel.so"
compiler="${CXX:-g++}"
"${compiler}" -O3 -std=c++17 -fPIC -shared "${here}/ct_cel_backend.cpp" -o "${out}"
echo "Built ${out}"
