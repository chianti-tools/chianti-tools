#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
out="${here}/libctpop.so"
compiler="${CXX:-g++}"
"${compiler}" -O3 -std=c++11 -fPIC -shared "${here}/ct_populations.cpp" -o "${out}"
echo "Built ${out}"
