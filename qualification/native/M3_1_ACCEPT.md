# v0.3.126 — M3.1 Linux x86-64 native qualification
Date: 2026-12-09. Disposition: **ACCEPT** for native Linux x86-64 on the tested reference host.

## Scope
Based on v0.3.125. No changes to scientific calculations, solver selection, native C++/Fortran source, Makefiles, ctypes runtime, atomic data, or existing tests. Only version metadata, release documentation, Linux qualification runner and evidence added. GPL-3.0-only. This is native source qualification, not wheel/conda or manylinux portability qualification.

## Host and build
Debian 13.7 x86-64; GCC/G++ and GNU Fortran 14.2.0; target x86_64-linux-gnu; GNU Make 4.4.1; Python 3.12.16 (64-bit), NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. GFortran supplied by a locally extracted Debian toolchain with explicit compiler search paths. Default native Makefile optimization flags maintained. Cleaned both native build folders and verified doctor finds no libraries before building. Fresh explicit PLATFORM=linux builds succeeded; all three binaries byte-identical to the original v0.3.122 sandbox builds (cmp and recorded SHA-256). No CMake/Ninja.

## Acceptance gates
| Gate | Evidence | Result |
|---|---|---|
| Clean compilation | cpp/f90 clean and build logs, print-config | PASS |
| Binary architecture | file, readelf -h | ELF64 DYN x86-64, all three PASS |
| Dependencies | readelf -d, --version-info, ldd -r | All resolved, no undefined symbols |
| Native exported symbols | nm -D --defined-only and required symbol subset | 9 CEL C++, 5 PIE C++, 8 Fortran CEL, 22/22 |
| Python native loading | doctor JSON; CEL ctypes wrappers; PIE execution counter | PASS, 3/3 |
| Regression tests | pytest XML and text | 361 passed, no skips, one third-party warning |
| Deterministic science | 52 numerical leaves | All exact |
| Fixed-input MC | 13 cases, 543 numerical leaves | All exact |
| Native PIE execution counter | 1 numeric leaf | Exact, positive |
| Comparison to v0.3.122 | two independent captures | 596/596 exact in each, max relative difference 0 |
| Repeatability | complete science dictionaries compared | 29 entries identical across two processes |

Frozen capture: CEL MC uses 32 samples and random seed 123; PIE MC uses 20 samples and seed 123, calibration 8. No relaxation of accepted tolerances. Population and PIE fractions retain atol=1e-13, other numerical fields atol=0, rtol=1e-10. Same-host exact equality additionally verified. Scientific capture includes NumPy reference plus both CEL native implementations and C++ PIE. Timings recorded, not pass/fail gates.

## External data limitation
The sandbox still lacks the full reference CHIANTI and RC trees (the 79 MB CHIANTI download is incomplete). A separate available partial real-data capture with nsample=1000 reproduced 53/53 exact numeric leaves and the same two known O II errors (zero emissivity and nonfinite abundance with missing full SSB17 data); its capture exit is 1 as expected, comparator confirms partial parity only. This is not a fresh full-database qualification. M0 workstation evidence retained: 71 successful cases, 15,199 exact numeric leaves, 1000 samples, identical observations/atomic manifests against v0.3.122. See qualification/m1/SCIENCE_FREEZE_v0.3.123.1_ACCEPT.md. Existing scientific limitations remain frozen. The native qualification gate uses the frozen synthetic/bundled-data corpus; a repeat of the full external suite is reserved for final closure and not needed for M3.1.

## Reproduce
From the source tree, install GNU Make, GCC/G++, GNU Fortran, binutils/file, Python dependencies NumPy, SciPy, pytest. On Linux x86-64:
```bash
bash qualification/native/qualify_linux_x86_64.sh /tmp/chianti-v0.3.126-linux
```
The output directory must not exist. CXX, FC, JOBS and PYTHON may be supplied externally. The script cleans and rebuilds both native directories, checks architecture/dependencies/exports, loads all backends, runs all tests, compares two independent captures to the frozen reference and checks same-host repeatability. Exit 0 only if all checks pass. It leaves native builds available for inspection. Evidence from this run is in evidence/linux-x86-64/. Partial real-data comparison and original binary byte parity were performed separately.

## Next milestone
v0.3.127 — M3.2 macOS Intel and ARM64 native qualification, Clang and GFortran. Actual native hosts needed; Linux results cannot qualify macOS, Windows or ARM Linux. v0.3.128 Windows UCRT64; v0.3.129 Linux ARM64; v0.3.130 five-platform closure. No distribution packaging or publication yet.
