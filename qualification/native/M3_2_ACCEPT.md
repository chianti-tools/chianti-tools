# M3.2 ACCEPT — chianti-tools v0.3.127.1
Date: 2026-12-09

## Disposition
ACCEPT macOS Intel x86-64 and Apple Silicon ARM64. M3.2 closed. Linux x86-64 remains accepted based on the v0.3.127.1 clean Linux qualification. Proceed to M3.3 Windows x86-64 (v0.3.128). No further macOS retest required for this version.

## Evidence
Maintainer-provided native GitHub Actions artifacts, independently checked against unchanged v0.3.122 scientific-baseline-full.json using original compare_science.py. Both captured versions are 0.3.127.1.
- Intel artifact native-macos-x86_64(1).zip SHA-256 d6126525f407d0d0f9ef73bc95000c2764149735f5dd6aef07f245e4cc8af7a0
- ARM64 artifact native-macos-arm64(1).zip SHA-256 116fb09b8e074705f32c9f9fe713979fc15dc653a78d48a73eb2fccb8d210127

| Gate | Intel x86-64 | ARM64 |
|---|---|---|
| macOS version | 15.7.9 | 15.8.2 |
| Compiler | Apple Clang 17 / GNU Fortran 16.2 | Apple Clang 17 / GNU Fortran 16.2 |
| Clean build, Mach-O architecture, install names, runtime dependencies | PASS | PASS |
| Required symbols / usable libraries | 22/22, 3/3 | 22/22, 3/3 |
| pytest (independently verified JUnit) | 361 passed, 0 skipped | 361 passed, 0 skipped |
| Frozen scientific comparison run 1 | 596/596 | 596/596 |
| Frozen scientific comparison run 2 | 596/596 | 596/596 |
| Exact same-host repeatability | PASS (29 cases, 13 MC) | PASS (29 cases, 13 MC) |
| Maximum relative difference, both runs | 5.4089999215180154e-15 | 2.704499960759008e-14 |

Both use native Python 3.12.10, NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. Both builds explicitly use -ffp-contract=off in CXXFLAGS and FFLAGS. All six previously failing numerical leaves are exactly restored, in both C++ and Fortran: Te sample[19] = 70710.67811865476 K; ne sample[19] = 31706.12141898502 cm^-3; ne err_minus = 2131.452841720926 cm^-3. Native experiment confirms FMA diagnosis. No scientific code, data, tolerances or solver selection changes. Cross-host comparisons pass within original rtol=1e-10 and field-specific absolute tolerances, not bitwise equality for all values. Full external atomic database not rerun on macOS; M0 workstation reference retained.

The v0.3.127.1 source archive remains unchanged. This report supersedes the pending disposition in M3_2_STATUS_v0.3.127.1.md. Incorporate the report and native evidence into v0.3.128. No CMake/Ninja. GPL-3.0-only.
