#!/usr/bin/env python3
"""Consumer-side gate: only the supplied repaired wheel, never the checkout."""
from __future__ import annotations
import base64
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import platform
import shutil
import struct
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[2]
SYSTEM = platform.system()
MACHINE = platform.machine()
sys.path.insert(0, str(ROOT / "qualification/release"))
from release_version import release_version
VERSION = release_version(ROOT)
BASE = ROOT / "qualification/baseline/scientific-baseline-full.json"
PREFIX, SUFFIX = {"Linux": ("lib", ".so"), "Darwin": ("lib", ".dylib"),
                  "Windows": ("", ".dll")}[SYSTEM]
LIBS = {f"chianti_tools/{folder}/{PREFIX}{stem}{SUFFIX}" for folder, stem in
        (("cpp", "ctcel"), ("cpp", "ctpie"), ("f90", "ctcel_f90"))}


def validate_macho(data, expected_cpu, *, allow_fat):
    """Accept thin dylibs and bounded FAT/FAT64 containers, never wrong slices."""
    magic = data[:4]
    if magic in (b"\xca\xfe\xba\xbe", b"\xca\xfe\xba\xbf",
                 b"\xbe\xba\xfe\xca", b"\xbf\xba\xfe\xca"):
        assert allow_fat, "Project backend must be thin"
        endian = ">" if magic[0] == 0xca else "<"
        wide = magic in (b"\xca\xfe\xba\xbf", b"\xbf\xba\xfe\xca")
        fmt = endian + ("IIQQII" if wide else "IIIII")
        n = struct.unpack_from(endian + "I", data, 4)[0]
        entry_size = struct.calcsize(fmt)
        assert 0 < n <= 32 and 8 + n * entry_size <= len(data)
        # A repaired wheel must supply a valid slice for its own architecture.
        slices = []
        for i in range(n):
            cpu, subtype, offset, size, align, *rest = struct.unpack_from(fmt, data, 8 + i * entry_size)
            assert offset >= 8 + n * entry_size and size >= 32 and offset + size <= len(data)
            header = data[offset:offset+size]
            validate_macho(header, cpu, allow_fat=False)
            if cpu == expected_cpu:
                slices.append(header)
        assert len(slices) == 1, "Expected exactly one matching Mach-O slice"
        return
    assert magic == b"\xcf\xfa\xed\xfe" and len(data) >= 32, "Expected 64-bit Mach-O"
    cpu, _, kind = struct.unpack_from("<III", data, 4)
    assert cpu == expected_cpu and kind == 6, (hex(cpu), hex(expected_cpu), kind)


def validate_binary(data, *, bundled=False):
    if SYSTEM == "Linux":
        assert data[:5] == b"\x7fELF\x02" and data[5] == 1
        assert struct.unpack_from("<H", data, 18)[0] == {"x86_64": 62, "aarch64": 183}[MACHINE]
    elif SYSTEM == "Darwin":
        validate_macho(data, {"x86_64": 0x01000007, "arm64": 0x0100000C}[MACHINE],
                       allow_fat=bundled)
    else:
        assert data[:2] == b"MZ"
        pos = struct.unpack_from("<I", data, 60)[0]
        assert data[pos:pos+4] == b"PE\0\0" and struct.unpack_from("<H", data, pos+4)[0] == 0x8664


def inspect(wheel):
    from packaging.utils import parse_wheel_filename
    _, version, _, tags = parse_wheel_filename(wheel.name)
    assert str(version) == VERSION, f"Wheel version {version} does not match source release {VERSION}: {wheel.name}"
    assert all(t.interpreter == "py3" and t.abi == "none" for t in tags), f"Expected py3-none platform tags: {tags}"
    plats = {t.platform for t in tags}
    if SYSTEM == "Linux":
        assert f"manylinux_2_28_{MACHINE}" in plats and all(p.startswith("manylinux") for p in plats)
    elif SYSTEM == "Darwin":
        assert plats == {f"macosx_15_0_{MACHINE}"}, plats
    else:
        assert plats == {"win_amd64"}, plats
    with zipfile.ZipFile(wheel) as z:
        names = set(z.namelist())
        assert len(names) == len(z.namelist())
        dist = next(n.rsplit("/", 1)[0] for n in names if n.endswith(".dist-info/WHEEL"))
        wheel_meta = z.read(dist + "/WHEEL").decode()
        assert "Root-Is-Purelib: false" in wheel_meta
        assert {line[5:].strip() for line in wheel_meta.splitlines() if line.startswith("Tag: ")} == {str(t) for t in tags}
        assert "License-Expression: GPL-3.0-only" in z.read(dist + "/METADATA").decode()
        provenance = json.loads(z.read(dist + "/licenses/runtime/provenance.json"))
        bundled = provenance["bundled_libraries_sha256"]
        assert any("libgfortran" in n.lower() for n in bundled)
        for n, h in bundled.items():
            assert hashlib.sha256(z.read(n)).hexdigest() == h
        native = {n for n in names if n.endswith((".so", ".dylib", ".dll")) or ".so." in n}
        assert native == LIBS | set(bundled), native
        for n in native:
            try:
                validate_binary(z.read(n), bundled=n in bundled)
            except (AssertionError, struct.error) as exc:
                raise AssertionError(f"{n}: invalid binary architecture: {exc}") from exc
        rows = list(csv.reader(io.StringIO(z.read(dist + "/RECORD").decode())))
        assert {r[0] for r in rows} == {n for n in names if not n.endswith("/")}
        for n, digest, size in rows:
            if n == dist + "/RECORD":
                assert not digest and not size
            else:
                data = z.read(n)
                assert size == str(len(data))
                assert digest == "sha256=" + base64.urlsafe_b64encode(hashlib.sha256(data).digest()).decode().rstrip("=")
    return sorted(native)


def run(args, env, cwd, log, expected=0):
    p = subprocess.run(list(map(str, args)), cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    log.write_bytes(p.stdout)
    if expected is not None:
        assert p.returncode == expected, f"{args}: {p.returncode}; see {log}"
    return p.returncode


def dependency_audit(paths, site, out, env):
    logs = {}
    for rel in paths:
        p = site / rel
        assert p.is_file()
        if SYSTEM == "Linux":
            result = subprocess.check_output(["ldd", str(p)], env=env, text=True)
            logs[rel] = result
            (out / "dependencies.json").write_text(json.dumps(logs, indent=2))
            assert "not found" not in result
            for line in result.splitlines():
                if "=>" not in line:
                    continue
                name, target = map(str.strip, line.split("=>", 1))
                resolved = Path(target.split(" (")[0]).resolve()
                if "libgfortran" in name or "libquadmath" in name:
                    assert resolved.is_relative_to(site), (name, resolved)
                elif not resolved.is_relative_to(site):
                    assert name in {"libc.so.6", "libm.so.6", "libgcc_s.so.1", "libstdc++.so.6",
                                    "libpthread.so.0", "librt.so.1", "libdl.so.2", "libutil.so.1",
                                    "libresolv.so.2", "libnsl.so.1", "libz.so.1"}, (name, resolved)
                    assert resolved.is_relative_to("/usr/lib") or resolved.is_relative_to("/lib") or resolved.is_relative_to("/lib64"), (name, resolved)
        elif SYSTEM == "Darwin":
            result = subprocess.check_output(["otool", "-arch", MACHINE, "-L", str(p)], env=env, text=True)
            logs[rel] = result
            (out / "dependencies.json").write_text(json.dumps(logs, indent=2))
            # First dependency can be LC_ID_DYLIB (not a dependency).
            ids = subprocess.check_output(["otool", "-arch", MACHINE, "-D", str(p)], env=env, text=True).splitlines()[1:]
            for line in result.splitlines()[1:]:
                dep = line.strip().split(" (")[0]
                if dep in {x.strip() for x in ids} or dep.startswith(("/usr/lib/", "/System/Library/")):
                    continue
                assert dep.startswith("@loader_path/"), (p, dep)
                q = (p.parent / dep.removeprefix("@loader_path/")).resolve()
                assert q.is_relative_to(site) and q.is_file(), (p, dep)
        else:
            import pefile
            pe = pefile.PE(str(p))
            imports = [e.dll.decode().lower() for attr in ("DIRECTORY_ENTRY_IMPORT", "DIRECTORY_ENTRY_DELAY_IMPORT")
                       for e in getattr(pe, attr, [])]
            result = "\n".join(imports)
            logs[rel] = result
            (out / "dependencies.json").write_text(json.dumps(logs, indent=2))
            names = {Path(n).name.lower() for n in paths}
            for dep in imports:
                if dep in names or dep.startswith(("api-ms-win-", "ext-ms-win-")):
                    continue
                assert (Path(os.environ["SystemRoot"]) / "System32" / dep).is_file(), (p, dep)
                assert not dep.startswith(("libgcc", "libgfortran", "libstdc++", "libquadmath", "libwinpthread")), dep
        logs[rel] = result
        (out / "dependencies.json").write_text(json.dumps(logs, indent=2))


def main():
    wheel, out = [Path(a).resolve() for a in sys.argv[1:3]]
    out.mkdir(parents=True)
    actual_hash = hashlib.sha256(BASE.read_bytes()).hexdigest()
    assert actual_hash == "e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2", (
        f"Frozen baseline SHA256 mismatch: {actual_hash}; checkout must preserve LF bytes")
    paths = inspect(wheel)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("CHIANTI_TOOLS_", "DYLD_", "LD_"))}
    for k in ("PYTHONPATH", "PYTHONHOME", "CONDA_PREFIX", "MINGW_PREFIX", "MSYSTEM", "CXX", "FC", "CC"):
        env.pop(k, None)
    # Only OS tools and this interpreter are accessible to consumer subprocesses.
    # On macOS /usr/bin compiler shims remain OS-provided; never invoked.
    base = Path(sys.executable).parent
    env["PATH"] = os.pathsep.join(map(str, [base, Path(os.environ["SystemRoot"]) / "System32"]
                       if SYSTEM == "Windows" else [base, "/usr/bin", "/bin"]))
    env.update(CHIANTI_TOOLS_NO_PROMPT="1", OPENBLAS_NUM_THREADS="1", PYTHONNOUSERSITE="1",
               MPLBACKEND="Agg", PYTHONUTF8="1")
    tools = {name: shutil.which(name, path=env["PATH"]) for name in ("make", "gcc", "g++", "gfortran")}
    if SYSTEM == "Linux":
        assert not any(tools.values()), tools
    (out / "consumer-environment.json").write_text(json.dumps(
        {"os": platform.platform(), "python": sys.version, "PATH": env["PATH"], "tools": tools}, indent=2))
    with tempfile.TemporaryDirectory(prefix="ct-consumer-") as tmp:
        cwd = Path(tmp)
        py = Path(sys.executable)
        # Caller supplies clean venv or compiler-free container; never compile.
        run([py, "-m", "pip", "install", "--no-deps", "--only-binary=:all:", wheel],
            env, cwd, out / "install.log")
        probe = """import chianti_tools as c, json, pathlib, sys
from chianti_tools import pie, cie
p = pathlib.Path(c.__file__).absolute().parent
assert c.__version__ == sys.argv[1]
assert pathlib.Path(sys.prefix) in p.parents
assert (p / 'atomic/auger/table2').is_file()
assert pie.load_atomic_rate_data() is not None and cie.default_atomic_path().is_dir()
s = c.compiled_backend_status()
assert all(x['usable'] and pathlib.Path(x['path']).is_relative_to(p) for x in s.values()), s
print(json.dumps({'package': str(p), 'status': s}, indent=2))
"""
        run([py, "-c", probe, VERSION], env, cwd, out / "smoke.json")
        info = json.loads((out / "smoke.json").read_text())
        site = Path(info["package"]).parent
        dependency_audit(paths, site, out, env)
        run([py, "-m", "chianti_tools.cli", "doctor", "--json"], env, cwd, out / "doctor.json")
        # Copy the unchanged frozen capture and fixtures, and use the wheel's
        # installed atomic tables rather than the checkout's copies.
        fixture = cwd / "fixture"
        scripts = fixture / "qualification/baseline"
        scripts.mkdir(parents=True)
        shutil.copyfile(ROOT / "qualification/baseline/capture_science.py", scripts / "capture_science.py")
        shutil.copytree(ROOT / "tests", fixture / "tests")
        shutil.copytree(Path(info["package"]) / "atomic", fixture / "atomic")
        captures = []
        for i in (1, 2):
            capture = out / f"science-{i}.json"
            run([py, scripts / "capture_science.py", capture],
                env | {"PYTHONPATH": str(fixture / "tests")}, cwd, out / f"capture-{i}.log")
            code = run([py, ROOT / "qualification/baseline/compare_science.py", BASE, capture],
                       env, cwd, out / f"strict-{i}.log", expected=None)
            if SYSTEM == "Linux" and MACHINE == "aarch64":
                run([py, ROOT / "qualification/native/compare_linux_arm64_exception.py", BASE, capture, out / "doctor.json"],
                    env, cwd, out / f"exception-{i}.json")
            else:
                assert code == 0, "Strict comparison failed"
            data = json.loads(capture.read_text())
            assert data["version"] == VERSION
            assert all(s["usable"] for s in data["backend_status"].values())
            captures.append(data["science"])
        assert captures[0] == captures[1] and len(captures[0]) == 29
    (out / "summary.json").write_text(json.dumps(dict(status="PASS", version=VERSION, system=SYSTEM,
        architecture=MACHINE, wheel=wheel.name, sha256=hashlib.sha256(wheel.read_bytes()).hexdigest(),
        science_cases=29, exact_repeat=True, run_id=os.getenv("GITHUB_RUN_ID"), commit=os.getenv("GITHUB_SHA")), indent=2))


if __name__ == "__main__":
    main()
