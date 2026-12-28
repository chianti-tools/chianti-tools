"""Isolated GNU Make packaging hooks for the qualified ctypes backends."""
from __future__ import annotations

import gzip
import json
import tarfile
import os
import platform
import re
import struct
import shutil
import subprocess
import tempfile
from pathlib import Path

from setuptools import Distribution
from setuptools.command.build_py import build_py
from setuptools.command.bdist_wheel import bdist_wheel
from setuptools.command.editable_wheel import editable_wheel
from setuptools.command.sdist import sdist

ROOT = Path(__file__).resolve().parent
PLATFORMS = {"Linux": ("linux", "lib", ".so"),
             "Darwin": ("macos", "lib", ".dylib"),
             "Windows": ("windows", "", ".dll")}
SOURCES = {"cpp": ("Makefile", "ct_cel_backend.cpp", "ct_pie_backend.cpp"),
           "f90": ("Makefile", "ct_cel_backend.f90")}
STEMS = {"cpp": ("ctcel", "ctpie"), "f90": ("ctcel_f90",)}
LEGACY = ("CHIANTI_TOOLS_SKIP_CEL_BACKEND", "CHIANTI_TOOLS_SKIP_BACKEND_BUILD")
META = "native_build.json"
# Explicit restored atomic inventory: never include downloaded database trees.
ATOMIC_FILES = (
    'README.md',
    'RESTORED-DATA-SHA256.json',
    'auger/README.md',
    'auger/ReadMe',
    'auger/table2',
    'auger/table3',
    'col/README.md',
    'col/cfit.dat',
    'col/cfit.f',
    'col/cfit.txt',
    'col/high_temperature_scaling.dat',
    'compton/README.md',
    'compton/coheat.dat',
    'cooling/README.md',
    'cooling/ReadMe',
    'cooling/datafile1A.txt',
    'cooling/datafile1AA.txt',
    'cooling/datafile1AB.txt',
    'cooling/datafile1AC.txt',
    'cooling/datafile1AD.txt',
    'cooling/datafile1B.txt',
    'cooling/datafile1C.txt',
    'cooling/datafile1D.txt',
    'cooling/datafile1E.txt',
    'cooling/datafile1F.txt',
    'cooling/datafile1G.txt',
    'cooling/datafile1H.txt',
    'cooling/datafile1I.txt',
    'cooling/datafile1J.txt',
    'cooling/datafile1K.txt',
    'cooling/datafile1L.txt',
    'cooling/datafile1M.txt',
    'cooling/datafile1N.txt',
    'cooling/datafile1O.txt',
    'cooling/datafile1P.txt',
    'cooling/datafile1Q.txt',
    'cooling/datafile1R.txt',
    'cooling/datafile1S.txt',
    'cooling/datafile1T.txt',
    'cooling/datafile1U.txt',
    'cooling/datafile1V.txt',
    'cooling/datafile1W.txt',
    'cooling/datafile1X.txt',
    'cooling/datafile1Y.txt',
    'cooling/datafile1Z.txt',
    'cx/CHXDAT.txt',
    'cx/README.md',
    'die/README.md',
    'die/badnell_dr_2023.dat',
    'die/hdr.dat',
    'die/hdr.txt',
    'die/ldr.dat',
    'die/ldr.txt',
    'manifests/README.md',
    'manifests/high_temperature_v1.json',
    'photo/README.md',
    'photo/verner95/README.md',
    'photo/verner95/table1.dat',
    'photo/verner95/table1.txt',
    'photo/verner96/README.md',
    'photo/verner96/photo.dat',
    'photo/verner96/photo.txt',
    'rec/README.md',
    'rec/ReadMe.txt',
    'rec/badnell_rr_2023.dat',
    'rec/table1.dat',
    'sec/README.md',
    'sec/elec_interp.c',
    'sec/elec_interp.h',
    'sec/x_int_tables/README.md',
    'sec/x_int_tables/log_xi_-1.0.dat',
    'sec/x_int_tables/log_xi_-1.3.dat',
    'sec/x_int_tables/log_xi_-1.6.dat',
    'sec/x_int_tables/log_xi_-2.0.dat',
    'sec/x_int_tables/log_xi_-2.3.dat',
    'sec/x_int_tables/log_xi_-2.6.dat',
    'sec/x_int_tables/log_xi_-3.0.dat',
    'sec/x_int_tables/log_xi_-3.3.dat',
    'sec/x_int_tables/log_xi_-3.6.dat',
    'sec/x_int_tables/log_xi_-4.0.dat',
    'sec/x_int_tables/xi_0.500.dat',
    'sec/x_int_tables/xi_0.900.dat',
    'sec/x_int_tables/xi_0.990.dat',
    'sec/x_int_tables/xi_0.999.dat',
    'sec/xray_interp.c',
)


def native_policy():
    value = os.environ.get("CHIANTI_TOOLS_NATIVE")
    skip = any(os.environ.get(key, "").strip().lower() in {"1", "true", "yes", "on"}
               for key in LEGACY)
    if value is None:
        return "off" if skip else "required"
    value = value.strip().lower()
    if value not in {"required", "off"}:
        raise RuntimeError("CHIANTI_TOOLS_NATIVE must be required or off")
    if skip and value == "required":
        raise RuntimeError("Conflicting CHIANTI_TOOLS_NATIVE=required and legacy skip flag")
    return value


def artifact_paths(system=None):
    system = system or platform.system()
    if system not in PLATFORMS:
        raise RuntimeError(f"Unsupported native platform: {system}; use CHIANTI_TOOLS_NATIVE=off")
    _, prefix, suffix = PLATFORMS[system]
    return tuple(f"{folder}/{prefix}{stem}{suffix}"
                 for folder, stems in STEMS.items() for stem in stems)


def is_generated(path):
    name = path.name.lower()
    return (name.endswith((".so", ".dylib", ".dll", ".dll.a", ".a", ".o",
                           ".obj", ".mod", ".pyd", ".lib", ".exe", ".smod"))
            or ".so." in name or name == META)


def macos_native_tag(plat, machine):
    """A host-native build must never inherit the CPython universal2 tag."""
    match = re.fullmatch(r"macosx_(\d+)_(\d+)_.+", plat)
    if match is None or machine not in {"x86_64", "arm64"}:
        raise RuntimeError(f"Unsupported macOS native wheel tag: {plat}, {machine}")
    return f"macosx_{match[1]}_{match[2]}_{machine}"


def validate_macos_library(path, machine):
    """Require a thin 64-bit Mach-O dylib matching the native interpreter."""
    expected = {"x86_64": 0x01000007, "arm64": 0x0100000C}.get(machine)
    with path.open("rb") as f:
        header = f.read(16)
    if len(header) != 16 or header[:4] not in (b"\xcf\xfa\xed\xfe", b"\xfe\xed\xfa\xcf"):
        raise RuntimeError(f"Expected a thin 64-bit Mach-O dylib: {path}")
    endian = "<" if header[:4] == b"\xcf\xfa\xed\xfe" else ">"
    cpu, _, filetype = struct.unpack_from(endian + "III", header, 4)
    if expected is None or cpu != expected or filetype != 6:
        raise RuntimeError(f"Mach-O dylib architecture mismatch: {path}, expected {machine}, CPU={cpu:#x}")


def build_native(destination, version):
    """Copy only explicit sources to a fresh stage; one Make call per directory."""
    destination = Path(destination)
    policy = native_policy()
    system = platform.system()
    artifacts = artifact_paths(system) if policy == "required" else ()
    if artifacts:
        make = os.environ.get("CHIANTI_TOOLS_MAKE") or shutil.which("make")
        if not make:
            raise RuntimeError("GNU Make is required; install Make, C++ and GNU Fortran, or explicitly use CHIANTI_TOOLS_NATIVE=off")
        try:
            jobs = int(os.environ.get("CHIANTI_TOOLS_NATIVE_JOBS", "2"))
            if jobs < 1:
                raise ValueError
        except ValueError as exc:
            raise RuntimeError("CHIANTI_TOOLS_NATIVE_JOBS must be a positive integer") from exc
        env = os.environ.copy()
        # PE/COFF timestamps are not numerical state. Suppress them for
        # deterministic Windows archives when reproducible builds are requested.
        if system == "Windows" and "SOURCE_DATE_EPOCH" in env:
            env["LDFLAGS"] = (env.get("LDFLAGS", "") + " -Wl,--no-insert-timestamp").strip()
        # Do not inherit recursive make options or a caller's makefile injection.
        for key in ("MAKEFLAGS", "MFLAGS", "MAKEOVERRIDES", "MAKEFILES", "GNUMAKEFLAGS"):
            env.pop(key, None)
        with tempfile.TemporaryDirectory(prefix="chianti-native-") as tmp:
            stage = Path(tmp)
            for folder, files in SOURCES.items():
                target = stage / folder
                target.mkdir()
                for filename in files:
                    shutil.copyfile(ROOT / "src" / "chianti_tools" / folder / filename,
                                    target / filename)
                print(f"chianti-tools: building {folder} in isolated stage", flush=True)
                try:
                    subprocess.run([make, f"PLATFORM={PLATFORMS[system][0]}", f"-j{jobs}", "all"],
                                   cwd=target, env=env, check=True)
                except FileNotFoundError as exc:
                    # WinError 2 may not include the requested executable.
                    raise RuntimeError(f"chianti-tools: GNU Make executable not found: {make}") from exc
            for rel in artifacts:
                if not (stage / rel).is_file():
                    raise RuntimeError(f"Native build did not produce {rel}")
                if system == "Darwin":
                    validate_macos_library(stage / rel, platform.machine())
            for rel in artifacts:
                target = destination / rel
                target.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(stage / rel, target)
    destination.mkdir(parents=True, exist_ok=True)
    metadata = {"schema": 1, "package_version": version, "policy": policy,
                "native_built": bool(artifacts), "artifacts": list(artifacts)}
    if artifacts:
        metadata.update(system=system, machine=platform.machine())
    (destination / META).write_text(json.dumps(metadata, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    return (*artifacts, META)


class ChiantiSdist(sdist):
    """Normalize gzip/tar metadata when SOURCE_DATE_EPOCH is supplied."""
    def make_archive(self, base_name, format, root_dir=None, base_dir=None,
                     owner=None, group=None):
        epoch = os.environ.get("SOURCE_DATE_EPOCH")
        if format != "gztar" or epoch is None:
            return super().make_archive(base_name, format, root_dir, base_dir, owner, group)
        epoch = int(epoch)
        source = Path(root_dir or ".") / (base_dir or ".")
        filename = str(base_name) + ".tar.gz"
        with open(filename, "wb") as raw:
            with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=epoch) as gz:
                with tarfile.open(fileobj=gz, mode="w", format=tarfile.PAX_FORMAT) as archive:
                    for path in (source, *sorted(source.rglob("*"))):
                        info = archive.gettarinfo(str(path), arcname=str(Path(base_dir or ".") / path.relative_to(source)))
                        info.uid = info.gid = 0
                        info.uname = info.gname = ""
                        info.mtime = epoch
                        info.mode = 0o755 if info.isdir() or info.mode & 0o111 else 0o644
                        if info.isfile():
                            with path.open("rb") as f:
                                archive.addfile(info, f)
                        else:
                            archive.addfile(info)
        return filename


class ChiantiDistribution(Distribution):
    def has_ext_modules(self):
        return native_policy() == "required"


class ChiantiWheel(bdist_wheel):
    def get_tag(self):
        python, abi, plat = super().get_tag()
        # The three libraries use ctypes, not the CPython C ABI.
        if native_policy() == "required":
            if platform.system() == "Darwin":
                plat = macos_native_tag(plat, platform.machine())
            return "py3", "none", plat
        return python, abi, plat


class ChiantiBuildPy(build_py):
    def run(self):
        target = Path(self.build_lib) / "chianti_tools"
        # A reused build directory must not leak old binaries, even in off mode.
        if target.exists():
            for path in target.rglob("*"):
                if path.is_file() and is_generated(path):
                    path.unlink()
        super().run()
        self._generated = build_native(target, self.distribution.metadata.version)
        for rel in ATOMIC_FILES:
            dest = target / "atomic" / rel
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT / "atomic" / rel, dest)
        self._generated += tuple("atomic/" + rel for rel in ATOMIC_FILES)

    def get_outputs(self, include_bytecode=1):
        outputs = super().get_outputs(include_bytecode)
        # Strict editable links source modules and copies generated native data.
        generated = getattr(self, "_generated", ())
        return outputs + [str(Path(self.build_lib) / "chianti_tools" / p) for p in generated]


class ChiantiEditableWheel(editable_wheel):
    """Use setuptools' strict link tree so checkout binaries are never used."""
    def finalize_options(self):
        if self.mode not in (None, "strict"):
            raise RuntimeError("chianti-tools editable installs require editable_mode=strict")
        self.mode = "strict"
        super().finalize_options()

    def _safely_run(self, cmd_name):
        # Setuptools' compatibility fallback can swallow build_py errors.
        # Native-required editable builds must fail rather than silently degrade.
        self.run_command(cmd_name)
