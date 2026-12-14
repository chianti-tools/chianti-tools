#!/usr/bin/env bash
# Native reference qualification, not a wheel/conda build.
set -euo pipefail
cd "$(dirname "$0")/../.."
root="$PWD"
out="$(realpath -m "${1:?provide a new output directory}")"
[[ ! -e "$out" ]] || { echo "Output already exists: $out" >&2; exit 2; }
mkdir -p "$out"
exec > >(tee "$out/run.log") 2>&1
trap 'echo "FAIL at line $LINENO" >&2' ERR
export LC_ALL=C CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH="$root/src"
# Prevent environment overrides from silently selecting unrelated libraries.
unset CHIANTI_TOOLS_CEL_CPP_LIB CHIANTI_TOOLS_CPP_LIB CHIANTI_TOOLS_CEL_F90_LIB CHIANTI_TOOLS_F90_LIB CHIANTI_TOOLS_PIE_CPP_LIB CHIANTI_TOOLS_PIE_LIB
[[ "$(uname -s)" == Linux && "$(uname -m)" == x86_64 ]]
py="${PYTHON:-python}"
export CXX="${CXX:-g++}" FC="${FC:-gfortran}"
# Allow compiler commands including arguments (as GNU Make does).
read -r -a cxx_cmd <<< "$CXX"
read -r -a fc_cmd <<< "$FC"
{
 uname -a
 cat /etc/os-release
 make --version
 "${cxx_cmd[@]}" --version
 "${fc_cmd[@]}" --version
 "${cxx_cmd[@]}" -dumpmachine
 "${fc_cmd[@]}" -dumpmachine
 "$py" -c 'import sys, platform, struct, numpy, scipy, pytest; print(sys.version); print(platform.machine(), struct.calcsize("P")*8); assert struct.calcsize("P")==8; print("numpy",numpy.__version__,"scipy",scipy.__version__,"pytest",pytest.__version__)'
} > "$out/environment.txt"
# Ensure expected compilers are GNU and targets x86_64.
"${cxx_cmd[@]}" -dM -E -x c++ /dev/null > "$out/cxx-macros.txt"
grep -q '^#define __GNUC__ ' "$out/cxx-macros.txt"
if grep -q '^#define __clang__ ' "$out/cxx-macros.txt"; then echo "Clang not GCC"; exit 1; fi
"${fc_cmd[@]}" --version | grep 'GNU Fortran' > "$out/fortran-version.txt"
for dir in cpp f90; do
 make -C "src/chianti_tools/$dir" PLATFORM=linux print-config > "$out/$dir-config.txt"
 make -C "src/chianti_tools/$dir" PLATFORM=linux clean > "$out/$dir-clean.log" 2>&1
done
# Refuse stale package-root libraries and cwd PIE artifacts.
"$py" -m chianti_tools.cli doctor --json > "$out/doctor-clean.json" && { echo "Unexpected usable libraries after clean"; exit 1; }
"$py" - "$out/doctor-clean.json" <<'PY'
import json,sys
d=json.load(open(sys.argv[1]))
assert not any(x["file_found"] for x in d["backends"].values()), d
PY
for dir in cpp f90; do
 make -C "src/chianti_tools/$dir" PLATFORM=linux -j"${JOBS:-2}" all > "$out/$dir-build.log" 2>&1
done
for lib in src/chianti_tools/cpp/libctcel.so src/chianti_tools/cpp/libctpie.so src/chianti_tools/f90/libctcel_f90.so; do
 name="$(basename "$lib" .so)"
 file "$lib" > "$out/$name-file.txt"
 readelf -h "$lib" > "$out/$name-elf.txt"
 grep -Eq 'Class: *ELF64' "$out/$name-elf.txt"
 grep -Eq 'Type: *DYN' "$out/$name-elf.txt"
 grep -Eq 'Machine: *Advanced Micro Devices X86-64' "$out/$name-elf.txt"
 readelf -d "$lib" > "$out/$name-dynamic.txt"
 readelf --version-info "$lib" > "$out/$name-versions.txt"
 ldd -r "$lib" > "$out/$name-ldd.txt" 2>&1
 if grep -Ei 'not found|undefined symbol' "$out/$name-ldd.txt"; then exit 1; fi
 nm -D --defined-only "$lib" > "$out/$name-exports.txt"
 sha256sum "$lib" >> "$out/sha256.txt"
done
"$py" -m chianti_tools.cli doctor --json > "$out/doctor.json"
"$py" - "$out" <<'PY'
import json,sys
from pathlib import Path
from chianti_tools import cpp_backend,f90_backend
out=Path(sys.argv[1])
d=json.loads((out/"doctor.json").read_text())
assert d["platform"]=="Linux" and d["architecture"]=="x86_64" and d["usable"]
expected={"cpp":"cpp/libctcel.so","f90":"f90/libctcel_f90.so","pie":"cpp/libctpie.so"}
assert set(d["backends"])==set(expected)
counts={}
for k,p in expected.items():
    s=d["backends"][k]
    assert s["usable"] and Path(s["path"]).resolve()==(Path("src/chianti_tools")/p).resolve()
    exports={line.split()[-1] for line in (out/(Path(p).stem+"-exports.txt")).read_text().splitlines() if line.strip()}
    assert set(s["required_symbols"]) <= exports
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
for run in 1 2; do
 PYTHONPATH="$root/src:$root/tests" "$py" qualification/baseline/capture_science.py "$out/science-$run.json" > "$out/capture-$run.log" 2>&1
 "$py" qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json "$out/science-$run.json" > "$out/comparison-$run.json"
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
echo "PASS: Linux x86-64 native qualification"
