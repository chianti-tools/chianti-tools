#!/usr/bin/env python3
"""M4 local build/install qualification (not repaired PyPI wheels).

Install numpy/scipy/pytest/setuptools>=77/wheel in the invoking interpreter.
No downloaded CHIANTI/RC databases required. Run with a NEW output directory.
"""
from __future__ import annotations

import hashlib
import json
import os
import platform
import shutil
import subprocess
import struct
import re
import sys
import tarfile
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True)
ENV = dict(os.environ, SOURCE_DATE_EPOCH="1760000000", CHIANTI_TOOLS_NO_PROMPT="1",
           OPENBLAS_NUM_THREADS="1", MPLBACKEND="Agg", CHIANTI_TOOLS_NATIVE="required")
for k in ("PYTHONNOUSERSITE", "PYTHONPATH", "CHIANTI_TOOLS_SKIP_CEL_BACKEND", "CHIANTI_TOOLS_SKIP_BACKEND_BUILD",
          "CHIANTI_TOOLS_CEL_CPP_LIB", "CHIANTI_TOOLS_CPP_LIB",
          "CHIANTI_TOOLS_CEL_F90_LIB", "CHIANTI_TOOLS_F90_LIB",
          "CHIANTI_TOOLS_PIE_CPP_LIB", "CHIANTI_TOOLS_PIE_LIB"):
    ENV.pop(k, None)
PY = sys.executable
WORK = OUT / "work"
WORK.mkdir()
BASE = ROOT / "qualification/baseline/scientific-baseline-full.json"
SYSTEM = platform.system()
MAPPING = {"Linux": ("lib", ".so"), "Darwin": ("lib", ".dylib"), "Windows": ("", ".dll")}
prefix, suffix = MAPPING[SYSTEM]
LIBS = {f"chianti_tools/{folder}/{prefix}{stem}{suffix}" for folder, stem in
        (("cpp", "ctcel"), ("cpp", "ctpie"), ("f90", "ctcel_f90"))}


def run(label, args, cwd=WORK, env=None, expected=0):
    print(label, flush=True)
    with (OUT / (label + ".log")).open("w", encoding="utf-8") as f:
        result = subprocess.run([str(x) for x in args], cwd=cwd, env=ENV | (env or {}),
                                stdout=f, stderr=subprocess.STDOUT)
    if expected == 0:
        assert result.returncode == 0, f"{label} failed: see {OUT / (label + '.log')}"
    else:
        assert result.returncode != 0, f"{label} unexpectedly succeeded"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inspect_wheel(path, native):
    with zipfile.ZipFile(path) as z:
        names = set(z.namelist())
        libs = {n for n in names if n.endswith((".so", ".dylib", ".dll", ".mod", ".o", ".a"))}
        assert libs == (LIBS if native else set()), libs
        m = json.loads(z.read("chianti_tools/native_build.json"))
        assert m["native_built"] == native and m["package_version"] == "0.3.136.2"
        wheel = z.read(next(n for n in names if n.endswith(".dist-info/WHEEL"))).decode()
        metadata = z.read(next(n for n in names if n.endswith(".dist-info/METADATA"))).decode()
        assert "License-Expression: GPL-3.0-only" in metadata
        assert "Version: 0.3.136.2" in metadata
        assert "Tag: py3-none-" in wheel
        assert ("Root-Is-Purelib: false" if native else "Root-Is-Purelib: true") in wheel
        assert path.name.endswith("-any.whl") != native
        if native and SYSTEM == "Darwin":
            machine = platform.machine()
            assert re.fullmatch(r"chianti_tools-0\.3\.133\.1-py3-none-macosx_\d+_\d+_" + machine + r"\.whl", path.name), path.name
            assert re.search(r"^Tag: py3-none-macosx_\d+_\d+_" + machine + r"$", wheel, re.M), wheel
            expected_cpu = {"x86_64": 0x01000007, "arm64": 0x0100000C}[machine]
            for name in libs:
                header = z.read(name)[:16]
                assert header[:4] == b"\xcf\xfa\xed\xfe", (name, header.hex())
                cpu, _, filetype = struct.unpack_from("<III", header, 4)
                assert cpu == expected_cpu and filetype == 6, (name, cpu, filetype)
        assert "chianti_tools/atomic/auger/table2" in names
        assert not any("/rc_data/" in n or "/chianti/" in n for n in names)
    return digest(path)


def build_wheel(label, source, policy="required"):
    folder = OUT / label
    folder.mkdir()
    run(label, [PY, "-m", "pip", "wheel", "-v", "--no-deps", "--no-build-isolation",
                "--no-cache-dir", "-w", folder, source], env={"CHIANTI_TOOLS_NATIVE": policy})
    wheel, = folder.glob("*.whl")
    log = (OUT / (label + ".log")).read_text()
    for backend in ("cpp", "f90"):
        assert log.count(f"chianti-tools: building {backend} in isolated stage") == int(policy == "required")
    return wheel


def make_venv(label):
    folder = OUT / label
    run("venv-" + label, [PY, "-m", "venv", "--system-site-packages", folder])
    return folder / ("Scripts/python.exe" if SYSTEM == "Windows" else "bin/python")


SMOKE = r"""
import json, sys
from pathlib import Path
import numpy as np
import chianti_tools as ct
from chianti_tools import native_runtime, pie, cie
p = Path(ct.__file__).absolute().parent
assert ct.__version__ == "0.3.136.2"
m = json.loads((p / "native_build.json").read_text())
assert m["native_built"] == (sys.argv[1] == "required")
assert (p / "atomic/auger/table2").is_file()
assert cie.default_atomic_path().is_dir()
assert pie.load_atomic_rate_data() is not None
status = ct.compiled_backend_status()
for k,s in status.items():
    assert s["usable"] == m["native_built"], (k,s)
    if m["native_built"]:
        assert Path(s["path"]).parent.parent == p, (k,p,s)
    else:
        assert not s["file_found"], (k,s)
from chianti_tools.solver import _solve_populations_numpy_from_rates
x = _solve_populations_numpy_from_rates(np.array([[0.,2.,0.],[1.,0.,3.],[.5,4.,0.]]))
assert np.isclose(x.sum(),1.)
print(json.dumps({"package":str(p),"metadata":m,"status":status},indent=2))
"""


def smoke(label, py, policy):
    run(label, [py, "-c", SMOKE, policy])
    result = json.loads((OUT / (label + ".log")).read_text())
    pkg = Path(result["package"])
    assert pkg != ROOT / "src/chianti_tools"
    assert (OUT in pkg.parents), pkg


def capture(label, py):
    path = OUT / (label + ".json")
    run(label, [py, ROOT / "qualification/baseline/capture_science.py", path],
        env={"PYTHONPATH": str(ROOT / "tests")})
    run(label + "-strict", [py, ROOT / "qualification/baseline/compare_science.py", BASE, path],
        expected=1 if SYSTEM == "Linux" and platform.machine() == "aarch64" else 0)
    if SYSTEM == "Linux" and platform.machine() == "aarch64":
        doctor = OUT / (label + "-doctor.log")
        run(label + "-doctor", [py, "-m", "chianti_tools.cli", "doctor", "--json"])
        run(label + "-exception", [py, ROOT / "qualification/native/compare_linux_arm64_exception.py", BASE, path, doctor])
    return json.loads(path.read_text())["science"]


# Generate two source distributions; same payload and bytes at fixed timestamp.
sdists = []
for i in (1, 2):
    dest = OUT / f"sdist-{i}"
    dest.mkdir()
    run(f"sdist-{i}", [PY, "-c",
        "from setuptools.build_meta import build_sdist; import sys; print(build_sdist(sys.argv[1]))", dest], cwd=ROOT)
    sdist, = dest.glob("*.tar.gz")
    sdists.append(sdist)
assert digest(sdists[0]) == digest(sdists[1]), "sdist is not reproducible"
with tarfile.open(sdists[0]) as tar:
    names = tar.getnames()
    assert all(not n.endswith((".so", ".dll", ".dylib", ".o", ".mod")) for n in names)
    for required in ("build_support.py", "src/chianti_tools/cpp/Makefile",
                     "src/chianti_tools/f90/Makefile", "atomic/auger/table2"):
        assert any(n.endswith("/" + required) for n in names), required
    tar.extractall(WORK, filter="data")
source, = WORK.glob("chianti_tools-*")
# Deliberately inject multiple stale/foreign binaries and verify neither build consumes them.
for folder, names in (("cpp", ["libctcel.so", "ctpie.dll", "libctpie.dylib", "libctpop.so"]),
                      ("f90", ["libctcel_f90.so", "ctcel_f90.dll", "ct_cel_backend_f90_mod.mod"])):
    for name in names:
        (source / "src/chianti_tools" / folder / name).write_bytes(b"STALE")
stale = {p: digest(p) for p in (source / "src/chianti_tools").rglob("*")
         if p.is_file() and p.read_bytes() == b"STALE"}
dirty_dest = OUT / "sdist-dirty"
dirty_dest.mkdir()
run("sdist-dirty", [PY, "-c",
    "from setuptools.build_meta import build_sdist; import sys; print(build_sdist(sys.argv[1]))", dirty_dest], cwd=source)
with tarfile.open(next(dirty_dest.glob("*.tar.gz"))) as tar:
    assert not any(n.endswith((".so", ".dll", ".dylib", ".mod")) for n in tar.getnames())
w1 = build_wheel("native-1", source)
w2 = build_wheel("native-2", source)
assert inspect_wheel(w1, True) == inspect_wheel(w2, True)
off = build_wheel("off-1", source, "off")
off2 = build_wheel("off-2", source, "off")
assert inspect_wheel(off, False) == inspect_wheel(off2, False)
# Reuse exact output directory to catch cross-policy stale artifacts.
reuse = OUT / "reuse"
for policy in ("required", "off"):
    run("reuse-" + policy, [PY, "setup.py", "build_py", "--build-lib", reuse],
        cwd=source, env={"CHIANTI_TOOLS_NATIVE": policy})
    names = {p.relative_to(reuse).as_posix() for p in reuse.rglob("*")
             if p.is_file() and p.suffix in (".so", ".dll", ".dylib", ".mod")}
    assert names == (LIBS if policy == "required" else set())
# Build directly from the sdist archive to demonstrate its completeness.
from_sdist = build_wheel("from-sdist", sdists[0])
assert inspect_wheel(from_sdist, True) == inspect_wheel(w1, True)
py = make_venv("native-env")
run("install-native", [py, "-m", "pip", "install", "--no-deps", w1])
smoke("smoke-native", py, "required")
science = capture("science-native", py)
assert science == capture("science-native-repeat", py)
py_off = make_venv("off-env")
run("install-off", [py_off, "-m", "pip", "install", "--no-deps", off])
smoke("smoke-off", py_off, "off")
for policy in ("required", "off"):
    py_edit = make_venv("editable-" + policy)
    run("install-editable-" + policy, [py_edit, "-m", "pip", "install", "-v", "--no-deps",
        "--no-build-isolation", "--no-cache-dir", "-e", source], env={"CHIANTI_TOOLS_NATIVE": policy})
    smoke("smoke-editable-" + policy, py_edit, policy)
    if policy == "required":
        assert capture("science-editable", py_edit) == science
        # Verify edits to existing source Python files are visible in a fresh process.
        init = source / "src/chianti_tools/__init__.py"
        original = init.read_bytes()
        try:
            init.write_bytes(original + b"\n_m4_editable_probe = 131\n")
            run("editable-live-source", [py_edit, "-c", "import chianti_tools as c; assert c._m4_editable_probe == 131"])
        finally:
            init.write_bytes(original)
# Required failure must not silently issue a pure or broken wheel (including editable).
for editable in (False, True):
    cmd = [py_off, "-m", "pip", "install", "--force-reinstall", "--no-deps",
           "--no-build-isolation", "--no-cache-dir", *(["-e"] if editable else []), source]
    run("fail-required-" + str(editable), cmd, env={"CHIANTI_TOOLS_MAKE": str(WORK / "missing-make")}, expected=1)
    log = (OUT / ("fail-required-" + str(editable) + ".log")).read_text()
    assert "chianti-tools: GNU Make executable not found:" in log and "missing-make" in log, log
    # The prior Python-only install must survive either failed transaction.
    smoke("after-failed-install-" + str(editable), py_off, "off")
assert all(digest(p) == h for p,h in stale.items()), "source binaries modified"
summary = {"status": "PASS", "platform": SYSTEM, "machine": platform.machine(),
           "native_wheel_sha256": digest(w1), "off_wheel_sha256": digest(off),
           "sdist_sha256": digest(sdists[0]), "native_wheel": w1.name,
           "off_wheel": off.name, "science_cases": len(science),
           "science_repeated_exactly": True, "editable_science_exact": True,
           "source_stale_files_unchanged": len(stale),
           "python": sys.version, "commit": os.environ.get("GITHUB_SHA"),
           "run_id": os.environ.get("GITHUB_RUN_ID")}
(OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(summary)
