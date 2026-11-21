"""Select an installed Homebrew Fortran compiler without invoking Homebrew.

The CI images include versioned GCC installations. Fail fast if none is
usable; never bootstrap GCC or silently change the runtime distributor.
"""
from pathlib import Path
import json
import os
import platform
import shutil
import subprocess
import tempfile


def installed_keg(compiler):
    resolved = Path(compiler).resolve(strict=True)
    for parent in resolved.parents:
        receipt = parent / "INSTALL_RECEIPT.json"
        if receipt.is_file() and parent.parent.parent.name == "Cellar":
            if parent.parent.name == "gcc" or parent.parent.name.startswith("gcc@"):
                return parent
    raise ValueError(f"No installed Homebrew GCC receipt for {resolved}")


def output(args):
    return subprocess.check_output(list(map(str, args)), text=True,
                                   stderr=subprocess.STDOUT, timeout=20).strip()


def candidates():
    for name in ("gfortran-15", "gfortran-14", "gfortran-13", "gfortran", "gfortran-16"):
        path = shutil.which(name)
        if path:
            yield Path(path)
    root = Path("/opt/homebrew" if platform.machine() == "arm64" else "/usr/local")
    yield from sorted(root.glob("Cellar/gcc*/*/bin/gfortran*"), reverse=True)


def select():
    arch = platform.machine()
    if platform.system() != "Darwin" or arch not in ("x86_64", "arm64"):
        raise RuntimeError("Expected native macOS Intel or Apple Silicon")
    seen = set()
    for candidate in candidates():
        try:
            compiler = candidate.resolve(strict=True)
            if compiler in seen:
                continue
            seen.add(compiler)
            keg = installed_keg(compiler)
            json.loads((keg / "INSTALL_RECEIPT.json").read_text())
            runtime = Path(output([compiler, "-print-file-name=libgfortran.dylib"]))
            if not runtime.is_absolute() or not runtime.is_file():
                raise ValueError("Missing GNU Fortran runtime")
            with tempfile.TemporaryDirectory() as tmp:
                source = Path(tmp) / "probe.f90"
                binary = Path(tmp) / "probe"
                source.write_text("program probe\nprint *, 42\nend program probe\n")
                output([compiler, source, "-o", binary])
                if arch not in output(["lipo", "-archs", binary]).split():
                    raise ValueError("Wrong compiler target architecture")
                if output([binary]) != "42":
                    raise ValueError("Fortran probe failed")
            print(f"Using {compiler} from {keg}", flush=True)
            print(output([compiler, "--version"]), flush=True)
            return compiler
        except (OSError, ValueError, subprocess.SubprocessError) as exc:
            print(f"Skipping {candidate}: {exc}", flush=True)
    raise RuntimeError("No usable preinstalled Homebrew GNU Fortran found. "
                       "Use a runner with a binary toolchain; source builds are disabled.")


if __name__ == "__main__":
    compiler = select()
    with open(os.environ["GITHUB_ENV"], "a") as stream:
        stream.write(f"FC={compiler}\n")
