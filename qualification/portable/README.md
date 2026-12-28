# v0.6.12 portable release gate

See ../release/README.md. The current gate verifies binary/RECORD/dependencies and manufactured native ABI smoke without external data or a scientific replay. The 29-case captured comparator described below is historical, not a claim of new wheel equivalence. The old packaging development harness is archived privately.

## Historical record

# M5 portable wheel distribution (v0.3.132.1)

Accepted development base: v0.3.131.1, Git commit
997b82650146a80a9a48550f4a0c010dd026e42d (M4 action 48421962098).
Frozen science: v0.3.122, unchanged baseline SHA256
e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2.

Run **PyPI cross-platform release** from Actions (workflow_dispatch).
The M5 build and consumer qualification jobs are integrated directly into
`.github/workflows/pypi-release.yml`; no separate workflow is needed.
Download the five versioned `release-wheel-*` artifacts and the consolidated
`release-qualification-<version>` evidence. Require all five consumer
summary.json files to report PASS from the same commit/run. Individual
`portable-evidence-*` artifacts are retained if qualification fails. Raw
platform wheels are never uploaded as release-wheel artifacts.

* Linux: cibuildwheel, native x86_64/aarch64 manylinux_2_28 containers,
  auditwheel repair with explicit policy; consumer Python 3.12 slim
  Debian Bookworm container verifies no GNU Make/GCC/GFortran in PATH.
* macOS: native Clang/Homebrew GNU Fortran on macOS 15 Intel/ARM64.
  Target 15.0 initially (no older OS compatibility claim).
  delocate repair checks required architecture and minimum deployment target.
* Windows: native UCRT64 GNU Make and MinGW-w64 gcc/gfortran, official
  CPython. delvewheel analyzes existing DLLs because these are ctypes
  libraries, not Python extensions. Consumer is a separate Windows job.
* Repaired wheels use py3-none because none of the three libraries
  links against the Python ABI. The frozen scientific consumer qualification
  uses Python 3.12; the integrated release workflow additionally smoke-tests
  CPython 3.10–3.13 on all five platforms.

Consumer gates: filename and WHEEL tag agreement, wheel RECORD hashes,
native and vendored binary architecture checks, inventory hashes, installed
native symbol checks, dependency audit (no non-system external runtime),
installed compact atomic data, two independent fixture captures with exact
same-host repeatability and frozen comparator (596 numerical leaves).
Linux ARM64 may use only CT-M3.4-ARM64-NUMPY-001; strict results are retained.
Mac/Windows consumer hosts may have OS-provided developer tools installed,
but the test uses no build setup and strips toolchain and library overrides.
Only Linux explicitly demonstrates OS image without compilers. An actual
macOS/Windows machine without toolchains is an additional release check.

The project remains GPL-3.0-only. Repaired wheels record bundled runtime
binary hashes, toolchain version, installed package inventory, upstream source
references and license texts (GPL, LGPL, GCC exception, and MSYS2 winpthread
license when bundled). This is not a certification of redistribution
compliance. Before public upload, audit exact licenses/copyright notices for
the actual bundled binaries, archive and make available corresponding source
including distribution patches/build scripts as applicable. Do not publish
qualification wheels automatically. The manylinux system-library allowlist
(e.g. libc, libstdc++, libgcc_s) is not vendored; auditwheel enforces policy.

The release workflow qualifies native and explicit Python-only native-off
source installations. The separate M4 development workflow is no longer
part of the public workflow set; its editable and other development
qualification checks remain available through the scripts in
`qualification/packaging/`. No CMake or Ninja. No scientific code or
Makefile changes.

### v0.3.132.1 consumer-gate correction

The v0.3.132 CI run produced all five repaired wheel artifacts; Linux
install/symbol smoke tests passed but the local dependency allowlist omitted
system zlib (libz.so.1). The macOS bundled libgcc_s.1.1.dylib files are
single-slice FAT containers, not thin binaries: validate the selected slice
and inspect dependencies with otool -arch. The project dylibs must remain
thin. Windows consumer checkout now preserves the frozen baseline byte hash
via .gitattributes and pre-checkout core.autocrlf=input. The baseline SHA256
and scientific algorithms/tolerances are unchanged.

## macOS compiler selection (v0.3.136.1)

CI uses the preinstalled versioned GNU Fortran compiler, verifies a native
probe executable, and records the exact installed Homebrew GCC receipt.
No Homebrew installation or upgrade is attempted. If the runner has no usable
compiler, the job fails promptly rather than bootstrapping GCC. Apple Clang
remains the C++ compiler. Runtime redistribution review is still mandatory.
