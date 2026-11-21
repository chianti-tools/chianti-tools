#!/usr/bin/env python3
"""Check GNU Make platform contracts without requiring foreign compilers."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2] / "src" / "chianti_tools"
MAKE = shutil.which("make")
assert MAKE, "GNU Make required"
# Avoid external compiler flags or MAKEFLAGS altering the test cases.
base_env = dict(os.environ)
for key in ("PLATFORM", "OS", "CXX", "FC", "CXXFLAGS", "FFLAGS", "LDFLAGS",
            "PIC_FLAGS", "SHLIB_LDFLAGS", "MAKEFLAGS", "MFLAGS", "MAKEOVERRIDES"):
    base_env.pop(key, None)

def run(directory, *args, env=None, ok=True):
    result = subprocess.run([MAKE, "--no-print-directory", "-C", str(directory), *args],
                            env=base_env if env is None else env, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert (result.returncode == 0) == ok, result.stdout
    return result.stdout

def config(directory, *args, env=None):
    return dict(line.split("=", 1) for line in
                run(directory, *args, "print-config", env=env).splitlines())

with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    for backend, names in (("cpp", ["ctcel", "ctpie"]), ("f90", ["ctcel_f90"])):
        directory = root / backend
        directory.mkdir()
        for f in (ROOT / backend).iterdir():
            if f.name == "Makefile" or f.suffix in (".cpp", ".f90"):
                shutil.copyfile(f, directory / f.name)
        flags = "CXXFLAGS" if backend == "cpp" else "FFLAGS"
        compiler = "CXX" if backend == "cpp" else "FC"
        for platform, ext, prefix, link in (("linux", ".so", "lib", "-shared"),
                                            ("macos", ".dylib", "lib", "-dynamiclib"),
                                            ("windows", ".dll", "", "-shared")):
            cfg = config(directory, "PLATFORM=" + platform)
            assert cfg["PLATFORM"] == platform
            assert cfg["SHLIB_EXT"] == ext
            assert cfg["SHLIB_PREFIX"] == prefix
            assert link in cfg["SHLIB_LDFLAGS"]
            assert ("-fPIC" in cfg[flags]) == (platform != "windows")
            assert ("-ffp-contract=off" in cfg[flags]) == (platform in ("macos", "windows"))
            assert cfg[compiler] == ("clang++" if backend == "cpp" and platform == "macos" else "g++" if backend == "cpp" else "gfortran")
            dry = run(directory, "PLATFORM=" + platform, "-n", "-j2", "all")
            for name in names:
                target = prefix + name + ext
                assert "-o " + target in dry
                if platform == "macos":
                    assert "-Wl,-install_name,@rpath/" + target in dry
                if platform == "windows":
                    assert "-Wl,--export-all-symbols" in dry
                # Create dummy artifacts only in the disposable directory.
                (directory / target).touch()
            env = dict(base_env, **{compiler: "custom-driver", flags: "-O2 -g", "LDFLAGS": "-L/custom"})
            cfg = config(directory, "PLATFORM=" + platform, env=env)
            assert (cfg[compiler], cfg[flags], cfg["LDFLAGS"]) == ("custom-driver", "-O2 -g", "-L/custom")
            dry = run(directory, "PLATFORM=" + platform, "-Bn", "all", env=env)
            assert "custom-driver -O2 -g" in dry and "-L/custom" in dry and link in dry
            cfg = config(directory, "PLATFORM=" + platform, compiler + "=cli-driver",
                         flags + "=-O1", "LDFLAGS=-L/cli", env=env)
            assert (cfg[compiler], cfg[flags], cfg["LDFLAGS"]) == ("cli-driver", "-O1", "-L/cli")
            print(f"PASS {backend} {platform}: names, flags, compiler defaults, environment and CLI overrides")
        # Simulate uname and Windows OS detection without touching system files.
        bin_dir = root / "bin"
        bin_dir.mkdir(exist_ok=True)
        uname = bin_dir / "uname"
        for host, expected in (("Linux", "linux"), ("Darwin", "macos"), ("MINGW64_NT-10.0", "windows")):
            uname.write_text(f"#!/bin/sh\nprintf '%s\\n' '{host}'\n")
            uname.chmod(0o755)
            env = dict(base_env, PATH=str(bin_dir) + os.pathsep + base_env["PATH"], PLATFORM="unrelated")
            assert config(directory, env=env)["PLATFORM"] == expected
            assert config(directory, "PLATFORM=linux", env=env)["PLATFORM"] == "linux"
        assert config(directory, env=dict(base_env, OS="Windows_NT"))["PLATFORM"] == "windows"
        assert "unsupported PLATFORM" in run(directory, "PLATFORM=invalid", "all", ok=False)
        sentinel = directory / "do-not-delete.txt"
        sentinel.touch()
        run(directory, "PLATFORM=linux", "clean")
        assert sentinel.exists()
        for name in names:
            for suffix in (".so", ".dylib", ".dll"):
                for prefix in ("", "lib") if suffix == ".dll" else ("lib",):
                    assert not (directory / (prefix + name + suffix)).exists()
        print(f"PASS {backend}: automatic/explicit detection, invalid-platform rejection, all-platform cleanup")
print("PASS: all GNU Make configuration checks")
