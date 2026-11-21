#!/usr/bin/env python3
"""Repair a native ctypes wheel, then record bundled runtime provenance.

Run in the build environment, never in the consumer environment.
"""
from __future__ import annotations
import hashlib
import json
import os
import platform
import re
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile
from wheel.wheelfile import WheelFile
from macos_toolchain import installed_keg

ROOT = Path(__file__).resolve().parents[2]
HERE = Path(__file__).resolve().parent


def command(args):
    print("+", *map(str, args), flush=True)
    subprocess.run(list(map(str, args)), check=True)


def output(args):
    return subprocess.check_output(args, text=True, errors="replace").strip()


def runtime_payload(name):
    n = name.lower()
    return (n.endswith((".dll", ".dylib", ".so")) or ".so." in n) and not n.startswith(
        ("chianti_tools/cpp/", "chianti_tools/f90/"))


def runtime_origin_candidates(libs, system, compiler):
    """Record candidate unmodified files and package owners, not a source certification."""
    roots = []
    if system == "Linux":
        roots = [Path("/usr/lib64"), Path("/lib64")]
        try:
            roots.append(Path(output([compiler, "-print-file-name=libgfortran.so"])).resolve().parent)
        except (OSError, subprocess.CalledProcessError):
            pass
    elif system == "Darwin":
        keg = installed_keg(compiler)
        roots = [keg / "lib/gcc/current"]
        roots += list((keg / "lib/gcc").glob("*"))
        roots += [Path(output([compiler, "-print-file-name=libgfortran.dylib"])).resolve().parent]
    else:
        roots = [Path(os.environ["CHIANTI_WHEEL_DLL_DIR"])]
    results = {}
    for member in libs:
        name = Path(member).name
        # auditwheel and delvewheel append content-derived hashes to names.
        unmodified = re.sub(r"-[0-9a-f]{8,64}(?=\.so|\.dll)", "", name, flags=re.I)
        paths = set()
        for root in roots:
            if (root / unmodified).is_file():
                paths.add((root / unmodified).resolve())
        if system in ("Linux", "Darwin"):
            try:
                candidate = Path(output([compiler, "-print-file-name="+unmodified]))
                if candidate.is_absolute() and candidate.is_file():
                    paths.add(candidate.resolve())
            except (OSError, subprocess.CalledProcessError):
                pass
        rows = []
        for path in sorted(paths):
            row = {"path":str(path),"sha256_before_repair":hashlib.sha256(path.read_bytes()).hexdigest()}
            try:
                if system == "Linux":
                    row["package_owner"] = output(["rpm","-qf","--qf","%{NAME} %{VERSION}-%{RELEASE} %{SOURCERPM}",str(path)])
                elif system == "Windows":
                    posix = output(["cygpath.exe","-u",str(path)])
                    row["package_owner"] = output(["pacman.exe","-Qo",posix])
                else:
                    row["package_owner"] = f"Homebrew {installed_keg(compiler).parent.name} {installed_keg(compiler).name} candidate; verify receipt and exact source"
            except (OSError, subprocess.CalledProcessError):
                row["package_owner"] = None
            rows.append(row)
        results[member] = rows
    return results


def finalize(source, destination, system):
    """Add runtime inventory and license texts; WheelFile regenerates RECORD."""
    with zipfile.ZipFile(source) as z:
        names = z.namelist()
        dist = next(n.rsplit("/", 1)[0] for n in names if n.endswith(".dist-info/WHEEL"))
        libs = {n: hashlib.sha256(z.read(n)).hexdigest() for n in names if runtime_payload(n)}
        # Fortran runtime must actually be vendored, not resolved from the builder.
        assert any("libgfortran" in n.lower() for n in libs), libs
        compiler = os.environ.get("FC", "gfortran")
        version = output([compiler, "-dumpfullversion"])
        provenance = {
            "system": system, "architecture": platform.machine(),
            "gcc_version": version, "fortran_compiler": output([compiler, "--version"]),
            "gcc_upstream_source": f"https://gcc.gnu.org/pub/gcc/releases/gcc-{version}/",
            "bundled_libraries_sha256": libs,
            "runtime_origin_candidates": runtime_origin_candidates(libs, system, compiler),
            "distribution": platform.platform(),
        }
        if system == "Linux":
            provenance["runtime_packages"] = output(["rpm", "-qa", "--qf", "%{NAME} %{VERSION}-%{RELEASE} %{SOURCERPM}\n"])
        elif system == "Darwin":
            keg = installed_keg(compiler)
            provenance["runtime_packages"] = {
                "formula": keg.parent.name, "installed_version": keg.name,
                "receipt": json.loads((keg / "INSTALL_RECEIPT.json").read_text()),
                "formula_snapshots": {p.name: p.read_text(errors="replace")
                                      for p in (keg / ".brew").glob("*.rb")},
            }
            provenance["packaging_source"] = "https://github.com/Homebrew/homebrew-core"
        else:
            provenance["runtime_packages"] = output(["pacman.exe", "-Q"])
            provenance["packaging_source"] = "https://github.com/msys2/MINGW-packages"
            provenance["runtime_package_repository"] = "https://packages.msys2.org/"
        prefix = dist + "/licenses/runtime/"
        extras = {prefix + p.name: p.read_bytes() for p in (HERE / "licenses").glob("*.txt")}
        extras[prefix + "GPL-3.0.txt"] = (ROOT / "LICENSE").read_bytes()
        extras[prefix + "NOTICE.txt"] = (HERE / "RUNTIME_NOTICE.txt").read_bytes()
        extras[prefix + "provenance.json"] = json.dumps(provenance, indent=2).encode()
        # Collect distributor-provided copyright and license texts where installed.
        vendor = []
        if system == "Linux":
            for directory in Path("/usr/share/licenses").glob("*"):
                if any(k in directory.name.lower() for k in ("gcc", "gfortran", "quadmath", "stdc++")):
                    vendor.extend(p for p in directory.rglob("*") if p.is_file())
        elif system == "Darwin":
            prefix_path = installed_keg(compiler)
            vendor.extend(p for pattern in ("COPYING*", "LICENSE*") for p in prefix_path.glob(pattern) if p.is_file())
        else:
            licenses = Path(os.environ["CHIANTI_WHEEL_DLL_DIR"]).parent / "share" / "licenses"
            for directory in licenses.glob("*"):
                if any(k in directory.name.lower() for k in ("gcc", "winpthread", "quadmath")):
                    vendor.extend(p for p in directory.rglob("*") if p.is_file())
        for p in vendor:
            extras[prefix + "vendor-" + p.parent.name + "-" + p.name] = p.read_bytes()
        # Preserve upstream winpthread copyright/license as supplied by MSYS2.
        if system == "Windows" and any("winpthread" in n.lower() for n in libs):
            dll_dir = Path(os.environ["CHIANTI_WHEEL_DLL_DIR"])
            candidates = list((dll_dir.parent / "share" / "licenses").glob("*winpthread*/*"))
            assert candidates, "MSYS2 winpthread license files unavailable"
            for p in candidates:
                if p.is_file():
                    extras[prefix + p.parent.name + "-" + p.name] = p.read_bytes()
        # Keep license files in the standard dist-info/licenses tree.
        assert not set(names) & set(extras)
        with WheelFile(destination / source.name, "w") as w:
            for info in z.infolist():
                if not info.is_dir() and not info.filename.endswith(".dist-info/RECORD"):
                    w.writestr(info, z.read(info))
            for n, data in sorted(extras.items()):
                w.writestr(n, data)
    print(json.dumps(provenance, indent=2), flush=True)


def main():
    wheel, dest = map(lambda x: Path(x).resolve(), sys.argv[1:3])
    dest.mkdir(parents=True, exist_ok=True)
    system = platform.system()
    with tempfile.TemporaryDirectory(prefix="ct-repair-") as tmp:
        if system == "Linux":
            command(["auditwheel", "show", wheel])
            command(["auditwheel", "repair", "--plat", "manylinux_2_28_" + platform.machine(), "-w", tmp, wheel])
        elif system == "Darwin":
            command(["delocate-wheel", "--require-archs", platform.machine(), "-w", tmp, "-v", wheel])
        elif system == "Windows":
            command([sys.executable, "-m", "delvewheel", "repair", "--ignore-existing",
                     "--analyze-existing", "--add-path", os.environ["CHIANTI_WHEEL_DLL_DIR"],
                     "-w", tmp, "-v", wheel])
        else:
            raise RuntimeError(system)
        repaired, = Path(tmp).glob("*.whl")
        finalize(repaired, dest, system)
        if system == "Linux":
            command(["auditwheel", "show", dest / repaired.name])


if __name__ == "__main__":
    main()
