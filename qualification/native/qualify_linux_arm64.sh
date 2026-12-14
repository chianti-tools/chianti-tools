#!/usr/bin/env bash
# Native reference qualification, not a wheel/conda build.
set -Eeuo pipefail
cd "$(dirname "$0")/../.."
root="$PWD"
out="$(realpath -m "${1:?provide a new output directory}")"
[[ ! -e "$out" ]] || { echo "Output already exists: $out" >&2; exit 2; }
mkdir -p "$out"
exec 3>&1
exec > "$out/run.log" 2>&1
trap 'rc=$?; cat "$out/run.log" >&3; exit "$rc"' EXIT
trap 'echo "FAIL at line $LINENO" >&2' ERR
export LC_ALL=C CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
export PYTHONPATH="$root/src"
unset PYTHONOPTIMIZE CXXFLAGS FFLAGS LDFLAGS PIC_FLAGS SHLIB_LDFLAGS MAKEFLAGS MFLAGS GNUMAKEFLAGS SCIENCE_FP_FLAGS
export OMP_NUM_THREADS=1
# Canonical default NumPy/OpenBLAS runtime, not earlier diagnostic profiles.
unset OPENBLAS_CORETYPE NPY_DISABLE_CPU_FEATURES
# Prevent environment overrides from silently selecting unrelated libraries.
unset CHIANTI_TOOLS_CEL_CPP_LIB CHIANTI_TOOLS_CPP_LIB CHIANTI_TOOLS_CEL_F90_LIB CHIANTI_TOOLS_F90_LIB CHIANTI_TOOLS_PIE_CPP_LIB CHIANTI_TOOLS_PIE_LIB
[[ "$(uname -s)" == Linux && "$(uname -m)" == aarch64 ]]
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
 "$py" -c 'import sys, platform, struct, numpy, scipy, pytest; print(sys.version); print(platform.machine(), struct.calcsize("P")*8); assert struct.calcsize("P")==8 and platform.system()=="Linux" and platform.machine()=="aarch64"; print("numpy",numpy.__version__,"scipy",scipy.__version__,"pytest",pytest.__version__)'
} > "$out/environment.txt"
"$py" -c 'import os,numpy as np; print({k:os.environ.get(k) for k in ("OPENBLAS_CORETYPE","NPY_DISABLE_CPU_FEATURES","OPENBLAS_NUM_THREADS")}); np.show_config(); np.show_runtime()' > "$out/numpy-runtime.txt" 2>&1
# Ensure expected compilers are GNU and targets aarch64.
"${cxx_cmd[@]}" -dM -E -x c++ /dev/null > "$out/cxx-macros.txt"
grep -q '^#define __GNUC__ ' "$out/cxx-macros.txt"
if grep -q '^#define __clang__ ' "$out/cxx-macros.txt"; then echo "Clang not GCC"; exit 1; fi
"${fc_cmd[@]}" --version | grep 'GNU Fortran' > "$out/fortran-version.txt"
for target in "$("${cxx_cmd[@]}" -dumpmachine)" "$("${fc_cmd[@]}" -dumpmachine)"; do
 [[ "$target" == aarch64*linux* ]] || { echo "Unexpected compiler target: $target"; exit 1; }
done
for dir in cpp f90; do
 make -C "src/chianti_tools/$dir" PLATFORM=linux print-config > "$out/$dir-config.txt"
 grep -E "^(CXXFLAGS|FFLAGS)=.*-ffp-contract=off" "$out/$dir-config.txt"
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
 grep -Eq 'Machine: *AArch64' "$out/$name-elf.txt"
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
assert d["platform"]=="Linux" and d["architecture"]=="aarch64" and d["usable"]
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
"$py" -m pytest -o addopts='' -q -ra --junitxml="$out/pytest.xml" > "$out/pytest.log" 2>&1 || { cat "$out/pytest.log"; exit 1; }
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
 # Always preserve the original strict result (including expected failure traceback).
 strict_rc=0
 "$py" qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json "$out/science-$run.json" > "$out/comparison-$run.json" 2> "$out/comparison-$run.stderr" || strict_rc=$?
 printf '%s\n' "$strict_rc" > "$out/strict-exit-$run.txt"
 cat "$out/comparison-$run.stderr"
 "$py" qualification/native/compare_linux_arm64_exception.py qualification/baseline/scientific-baseline-full.json "$out/science-$run.json" "$out/doctor.json" > "$out/exception-comparison-$run.json" || comparison_failed=1
 cat "$out/exception-comparison-$run.json"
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
[[ "$comparison_failed" == 0 ]] || exit 1
"$py" - "$out" <<'PY2'
import json,sys
from pathlib import Path
p=Path(sys.argv[1])
a,b=[json.loads((p/f"exception-comparison-{i}.json").read_text()) for i in (1,2)]
assert a==b, "Qualification dispositions differ between repeats"
for i in (1,2):
    rc=int((p/f"strict-exit-{i}.txt").read_text())
    assert (rc==0)==(a["strict_status"]=="PASS"), "Strict comparator/audit disagreement"
print(a["status"] + ": Linux ARM64 native qualification; strict scientific failures:", a["strict_failed"])
PY2
