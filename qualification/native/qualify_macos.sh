#!/usr/bin/env bash
# Native macOS qualification; run in a native shell, not under Rosetta.
set -euo pipefail
cd "$(dirname "$0")/../.."
root="$PWD"
arch="${1:?provide x86_64 or arm64}"
case "$arch" in x86_64|arm64) ;; *) echo "Unsupported architecture: $arch" >&2; exit 2;; esac
[[ "$(uname -s)" == Darwin && "$(uname -m)" == "$arch" ]] || { echo "Native macOS $arch required" >&2; exit 2; }
[[ "$(sysctl -in sysctl.proc_translated 2>/dev/null || true)" != 1 ]] || { echo "Rosetta not accepted" >&2; exit 2; }
py="${PYTHON:-python3}"
out="$("$py" -c 'import pathlib,sys; print(pathlib.Path(sys.argv[1]).resolve())' "${2:?provide a new output directory}")"
[[ ! -e "$out" ]] || { echo "Output already exists: $out" >&2; exit 2; }
mkdir -p "$out"
exec > >(tee "$out/run.log") 2>&1
trap 'echo "FAIL at line $LINENO" >&2' ERR
export LC_ALL=C CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH="$root/src"
unset PYTHONOPTIMIZE
unset CXXFLAGS FFLAGS LDFLAGS PIC_FLAGS SHLIB_LDFLAGS MAKEFLAGS MFLAGS GNUMAKEFLAGS
export VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
# Prevent environment overrides from silently selecting unrelated libraries.
unset CHIANTI_TOOLS_CEL_CPP_LIB CHIANTI_TOOLS_CPP_LIB CHIANTI_TOOLS_CEL_F90_LIB CHIANTI_TOOLS_F90_LIB CHIANTI_TOOLS_PIE_CPP_LIB CHIANTI_TOOLS_PIE_LIB
export CXX="${CXX:-clang++}" FC="${FC:-gfortran}"
# Allow compiler commands including arguments (as GNU Make does).
read -r -a cxx_cmd <<< "$CXX"
read -r -a fc_cmd <<< "$FC"
{
 uname -a
 sw_vers
 sysctl -n hw.machine
 xcode-select -p
 "${MAKE:-make}" --version
 "${cxx_cmd[@]}" --version
 "${fc_cmd[@]}" --version
 "${cxx_cmd[@]}" -dumpmachine
 "${fc_cmd[@]}" -dumpmachine
 "$py" -c 'import sys, platform, struct, numpy, scipy, pytest; print(sys.version); print(platform.machine(), struct.calcsize("P")*8); assert struct.calcsize("P")==8; assert platform.system()=="Darwin" and platform.machine()==sys.argv[1]; print("numpy",numpy.__version__,"scipy",scipy.__version__,"pytest",pytest.__version__)' "$arch"
} > "$out/environment.txt"
# Ensure expected compiler families; Mach-O inspection checks targets.
"${cxx_cmd[@]}" -dM -E -x c++ /dev/null > "$out/cxx-macros.txt"
grep -q '^#define __clang__ ' "$out/cxx-macros.txt"
"${fc_cmd[@]}" --version > "$out/fortran-version.txt"
grep -q 'GNU Fortran' "$out/fortran-version.txt"
for dir in cpp f90; do
 "${MAKE:-make}" -C "src/chianti_tools/$dir" PLATFORM=macos print-config > "$out/$dir-config.txt"
 "${MAKE:-make}" -C "src/chianti_tools/$dir" PLATFORM=macos clean > "$out/$dir-clean.log" 2>&1
done
# Refuse stale package-root libraries and cwd PIE artifacts.
"$py" -m chianti_tools.cli doctor --json > "$out/doctor-clean.json" && { echo "Unexpected usable libraries after clean"; exit 1; }
"$py" - "$out/doctor-clean.json" <<'PY'
import json,sys
d=json.load(open(sys.argv[1]))
assert not any(x["file_found"] for x in d["backends"].values()), d
PY
for dir in cpp f90; do
 "${MAKE:-make}" -C "src/chianti_tools/$dir" PLATFORM=macos -j"${JOBS:-2}" all > "$out/$dir-build.log" 2>&1
done
for lib in src/chianti_tools/cpp/libctcel.dylib src/chianti_tools/cpp/libctpie.dylib src/chianti_tools/f90/libctcel_f90.dylib; do
 name="$(basename "$lib" .dylib)"
 file "$lib" > "$out/$name-file.txt"
 lipo -archs "$lib" > "$out/$name-arch.txt"
 [[ "$(cat "$out/$name-arch.txt")" == "$arch" ]]
 otool -hv "$lib" > "$out/$name-mach-header.txt"
 grep -Eq '(^|[[:space:]])(MH_)?DYLIB([[:space:]]|$)' "$out/$name-mach-header.txt"
 otool -D "$lib" > "$out/$name-install-name.txt"
 grep -Fxq "@rpath/$(basename "$lib")" "$out/$name-install-name.txt"
 otool -L "$lib" > "$out/$name-dependencies.txt"
 otool -l "$lib" > "$out/$name-load-commands.txt"
 nm -gU "$lib" > "$out/$name-exports.txt"
 shasum -a 256 "$lib" >> "$out/sha256.txt"
done
"$py" -m chianti_tools.cli doctor --json > "$out/doctor.json"
"$py" - "$out" "$arch" <<'PY'
import json,sys,ctypes,os
from pathlib import Path
from chianti_tools import cpp_backend,f90_backend
out=Path(sys.argv[1])
d=json.loads((out/"doctor.json").read_text())
assert d["platform"]=="Darwin" and d["architecture"]==sys.argv[2] and d["usable"]
expected={"cpp":"cpp/libctcel.dylib","f90":"f90/libctcel_f90.dylib","pie":"cpp/libctpie.dylib"}
assert set(d["backends"])==set(expected)
counts={}
for k,p in expected.items():
    s=d["backends"][k]
    assert s["usable"] and Path(s["path"]).resolve()==(Path("src/chianti_tools")/p).resolve()
    exports={line.split()[-1].removeprefix("_") for line in (out/(Path(p).stem+"-exports.txt")).read_text().splitlines() if line.strip()}
    assert set(s["required_symbols"]) <= exports
    # Eager dyld resolution; system dylibs can live in the shared cache.
    ctypes.CDLL(s["path"], mode=ctypes.RTLD_LOCAL | os.RTLD_NOW)
    counts[k]=len(s["required_symbols"])
cpp_backend.load_library()
f90_backend.load_library()
(out/"abi-summary.json").write_text(json.dumps(counts,indent=2)+"\n")
PY
"$py" -m pytest -o addopts='' -q -ra --junitxml="$out/pytest.xml" > "$out/pytest.log" 2>&1
"$py" - "$out/pytest.xml" <<'PY'
import sys,xml.etree.ElementTree as ET
cases=list(ET.parse(sys.argv[1]).iter("testcase"))
assert len(cases)>=361
assert not any(c.find(t) is not None for c in cases for t in ("failure","error","skipped"))
print(len(cases),"tests passed; no skips")
PY
comparison_failed=0
for run in 1 2; do
 PYTHONPATH="$root/src:$root/tests" "$py" qualification/baseline/capture_science.py "$out/science-$run.json" > "$out/capture-$run.log" 2>&1
 "$py" qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json "$out/science-$run.json" > "$out/comparison-$run.json" 2> "$out/comparison-$run.stderr" || {
   cat "$out/comparison-$run.stderr" >&2
   echo "Frozen science comparison $run FAILED" >&2
   comparison_failed=1
 }
done
# Same-host repeated fixed-input outputs must match exactly, not merely within tolerance.
"$py" - "$out" <<'PY'
import json,sys
from pathlib import Path
out=Path(sys.argv[1])
a,b=(json.loads((out/f"science-{i}.json").read_text()) for i in (1,2))
assert a["science"]==b["science"]
keys=[k for k in a["science"] if "_mc_" in k]
assert len(keys)==13, keys
(out/"repeatability.json").write_text(json.dumps({"status":"PASS","exact":True,"cases":len(a["science"]),"mc_cases":keys},indent=2)+"\n")
PY
[[ "$comparison_failed" == 0 ]] || { echo "FAIL: frozen science comparison" >&2; exit 1; }
echo "PASS: macOS $arch native qualification"
