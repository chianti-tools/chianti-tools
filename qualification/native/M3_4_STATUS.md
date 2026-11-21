# v0.3.129 — M3.4 Linux ARM64 native qualification
Date: 2026-12-09. Based on accepted v0.3.128.1. Native Linux ARM64 pending.

Default C++/Fortran GNU Make flags disable FP contraction on Linux hosts
whose uname -m is aarch64 or arm64, preserving the rounding behavior
investigated in v0.3.127.1. Linux x86-64, macOS and Windows default flags
unchanged. External flags still override defaults; custom builds qualify
separately. This is native host detection, not a cross-compilation recipe.

Run the manual GitHub Actions workflow "Native Linux ARM64 qualification"
on ubuntu-24.04-arm. It installs native GCC/GFortran and Python 3.12 with
NumPy 2.3.5, SciPy 1.17.0 and pytest 9.2.0; uploads native-linux-arm64.zip
even if qualification fails. Alternatively from a native ARM64 Linux host:
```bash
python -m pip install numpy==2.3.5 scipy==1.17.0 pytest==9.2.0
bash qualification/native/qualify_linux_arm64.sh /tmp/chianti-v0.3.129-arm64
```
Output directory must not exist. Install make, g++, gfortran, binutils, file.
The runner requires native aarch64 Linux and compiler targets, 64-bit Python,
default FP contraction off, clean ELF64 DYN AArch64 libraries, resolved
dynamic dependencies, 22 required symbols, all three backends usable,
all 361 tests with no skips, two 596-leaf original frozen comparisons and
exact repeated science in 29 cases (13 MC). No external database necessary.
No CMake/Ninja, GPL-3.0-only. Full database not rerun here.

## Local verification
Linux x86-64 clean native qualification PASS: all three binaries have
identical SHA-256 to v0.3.128.1, 361 tests no skips, two exact 596-leaf
comparisons (max relative difference 0), exact repeatability of 29 cases
including 13 MC. ARM64 Make config simulated with HOST_UNAME_M=aarch64;
both flags include -ffp-contract=off; macOS/Windows and Linux x86-64
defaults unchanged. Bash syntax passed; wrong-host invocation rejected.
No ARM64 host in sandbox; native execution is not yet qualified.
