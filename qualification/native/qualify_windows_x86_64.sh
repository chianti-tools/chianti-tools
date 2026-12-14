#!/usr/bin/env bash
# Native Windows CPython plus MSYS2 UCRT64 GNU compilers. Not an MSYS Python test.
set -Eeuo pipefail
cd "$(dirname "$0")/../.."
root="$PWD"
[[ "${MSYSTEM:-}" == UCRT64 && "${MINGW_PREFIX:-}" == /ucrt64 && "$(uname -m)" == x86_64 ]] || { echo "Native Windows MSYS2 UCRT64 x86-64 required" >&2; exit 2; }
case "$(uname -s)" in MSYS_NT*|MINGW64_NT*|UCRT64_NT*) ;; *) echo "Windows shell required" >&2; exit 2;; esac
# CT_PYTHON is an absolute native CPython executable, not /usr/bin/python.
py="$(cygpath -u "${CT_PYTHON:?set CT_PYTHON to the native Windows python.exe path}")"
[[ -x "$py" ]] || { echo "Python executable not found: $py" >&2; exit 2; }
# Disable MSYS argument conversion for native CPython and supply Windows paths explicitly.
run_py() { MSYS2_ARG_CONV_EXCL='*' "$py" "$@"; }
out="$(realpath -m "${1:?provide a new output directory}")"
[[ ! -e "$out" ]] || { echo "Output already exists: $out" >&2; exit 2; }
mkdir -p "$out"
out_win="$(cygpath -m "$out")"
root_win="$(cygpath -m "$root")"
ucrt_win="$(cygpath -m /ucrt64/bin)"
# A synchronous log avoids an empty/truncated MSYS process-substitution tee on failure.
exec 3>&1
exec > "$out/run.log" 2>&1
trap 'rc=$?; cat "$out/run.log" >&3; exit "$rc"' EXIT
trap 'echo "FAIL at line $LINENO (status $?)" >&2' ERR
export LC_ALL=C CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONUTF8=1 PYTHONIOENCODING=utf-8 PYTHONPATH="$root_win/src"
# Preserve Windows semicolon-separated paths instead of MSYS path conversion.
export MSYS2_ENV_CONV_EXCL='PYTHONPATH;CHIANTI_TOOLS_DLL_DIRS'
unset PYTHONOPTIMIZE CXXFLAGS FFLAGS LDFLAGS PIC_FLAGS SHLIB_LDFLAGS MAKEFLAGS MFLAGS GNUMAKEFLAGS
unset CHIANTI_TOOLS_CEL_CPP_LIB CHIANTI_TOOLS_CPP_LIB CHIANTI_TOOLS_CEL_F90_LIB CHIANTI_TOOLS_F90_LIB CHIANTI_TOOLS_PIE_CPP_LIB CHIANTI_TOOLS_PIE_LIB
unset CONDA_PREFIX
export CHIANTI_TOOLS_DLL_DIRS="$ucrt_win"
export CXX=/ucrt64/bin/g++ FC=/ucrt64/bin/gfortran
objdump=/ucrt64/bin/objdump
{
 uname -a
 printf 'MSYSTEM=%s\nMINGW_PREFIX=%s\n' "$MSYSTEM" "$MINGW_PREFIX"
 pacman -Q mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-binutils
 make --version
 "$CXX" --version
 "$FC" --version
 "$CXX" -dumpmachine
 "$FC" -dumpmachine
 "$objdump" --version
 run_py -c 'import sys,platform,struct,numpy,scipy,pytest; print(sys.executable,sys.version); print(platform.system(),platform.machine(),struct.calcsize("P")*8); assert sys.implementation.name=="cpython" and platform.python_compiler().startswith("MSC") and sys.platform=="win32" and platform.machine().lower() in ("amd64","x86_64") and struct.calcsize("P")==8; print("numpy",numpy.__version__,"scipy",scipy.__version__,"pytest",pytest.__version__)'
} > "$out/environment.txt"
[[ "$("$CXX" -dumpmachine)" == x86_64-w64-mingw32 && "$("$FC" -dumpmachine)" == x86_64-w64-mingw32 ]]
"$CXX" -dM -E -x c++ - < /dev/null > "$out/cxx-macros.txt"
grep -q '^#define __MINGW64__ ' "$out/cxx-macros.txt"
"$FC" --version > "$out/fortran-version.txt"
grep -q 'GNU Fortran' "$out/fortran-version.txt"
for dir in cpp f90; do
 make -C "src/chianti_tools/$dir" PLATFORM=windows print-config > "$out/$dir-config.txt"
 make -C "src/chianti_tools/$dir" PLATFORM=windows clean > "$out/$dir-clean.log" 2>&1
done
run_py -m chianti_tools.cli doctor --json > "$out/doctor-clean.json" && { echo "Unexpected usable libraries after clean"; exit 1; }
run_py - "$out_win/doctor-clean.json" <<'PY'
import json,sys
d=json.load(open(sys.argv[1],encoding="utf-8"))
assert not any(x["file_found"] for x in d["backends"].values()), d
PY
for dir in cpp f90; do
 make -C "src/chianti_tools/$dir" PLATFORM=windows -j"${JOBS:-2}" all > "$out/$dir-build.log" 2>&1
 grep -q -- '-ffp-contract=off' "$out/$dir-build.log"
done
for lib in src/chianti_tools/cpp/ctcel.dll src/chianti_tools/cpp/ctpie.dll src/chianti_tools/f90/ctcel_f90.dll; do
 name="$(basename "$lib" .dll)"
 "$objdump" -f "$lib" > "$out/$name-file.txt"
 grep -q 'pei-x86-64' "$out/$name-file.txt"
 "$objdump" -p "$lib" > "$out/$name-pe.txt"
 grep -i 'DLL Name:' "$out/$name-pe.txt" > "$out/$name-dependencies.txt"
 sha256sum "$lib" >> "$out/sha256.txt"
done
run_py -m chianti_tools.cli doctor --json > "$out/doctor.json"
run_py qualification/native/check_windows_abi.py "$out_win" "$ucrt_win"
run_py -m pytest -o addopts='' -q -ra --junitxml="$out_win/pytest.xml" > "$out/pytest.log" 2>&1 || {
   rc=$?
   cat "$out/pytest.log"
   echo "FAIL: pytest (status $rc)" >&2
   exit "$rc"
}
run_py - "$out_win/pytest.xml" <<'PY'
import sys,xml.etree.ElementTree as ET
cases=list(ET.parse(sys.argv[1]).iter("testcase"))
assert len(cases)>=361
assert not any(c.find(t) is not None for c in cases for t in ("failure","error","skipped"))
print(len(cases),"tests passed; no skips")
PY
export PYTHONPATH="$root_win/src;$root_win/tests"
comparison_failed=0
for run in 1 2; do
 run_py qualification/baseline/capture_science.py "$out_win/science-$run.json" > "$out/capture-$run.log" 2>&1
 run_py qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json "$out_win/science-$run.json" > "$out/comparison-$run.json" 2> "$out/comparison-$run.stderr" || {
   cat "$out/comparison-$run.stderr" >&2
   echo "Frozen science comparison $run FAILED" >&2
   comparison_failed=1
 }
done
run_py - "$out_win" <<'PY'
import json,sys
from pathlib import Path
out=Path(sys.argv[1])
a,b=(json.loads((out/f"science-{i}.json").read_text()) for i in (1,2))
assert a["science"]==b["science"]
keys=[k for k in a["science"] if "_mc_" in k]
assert len(keys)==13,keys
(out/"repeatability.json").write_text(json.dumps({"status":"PASS","exact":True,"cases":len(a["science"]),"mc_cases":keys},indent=2)+"\n")
PY
[[ "$comparison_failed" == 0 ]] || { echo "FAIL: frozen science comparison" >&2; exit 1; }
echo "PASS: Windows x86-64 UCRT64 native qualification"
