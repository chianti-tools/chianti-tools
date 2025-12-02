#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
compiler="${CXX:-g++}"

"${compiler}" -O3 -std=c++17 -fPIC -shared "${here}/ct_cel_backend.cpp" -o "${here}/libctcel.so"
echo "Built ${here}/libctcel.so"

"${compiler}" -O3 -std=c++17 -fPIC -shared "${here}/ct_pie_backend.cpp" -o "${here}/libctpie.so"
echo "Built ${here}/libctpie.so"
