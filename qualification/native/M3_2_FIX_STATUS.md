# v0.3.127.1 — M3.2 macOS floating-point qualification correction
Date: 2026-12-09. **Linux ACCEPT; macOS Intel v0.3.127 ACCEPT; macOS ARM64 v0.3.127 FAIL; v0.3.127.1 native macOS retest pending.**

## Native evidence supplied by maintainer
Both macOS jobs built all 3 Mach-O libraries and passed architecture, install-name, dependency resolution, doctor, 22/22 required symbols, and 361/361 pytest cases (no skips). Apple Clang 17.0.0, Homebrew GNU Fortran 16.2.0, Python 3.12.10, NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. Intel macOS 15.7.9 passed both frozen comparisons (max relative difference 5.4089999215180154e-15), exact repeatability. ARM64 macOS 15.8.3 failed the first frozen comparison; second capture not reached. Exhaustive audit finds 590/596 leaves within unchanged tolerances, six deviations in the same coupled MC branch for C++ and Fortran. No other leaves fail.

| Field (both native CEL backends) | v0.3.122 | ARM64 | Linux FMA enabled |
|---|---:|---:|---:|
| Te samples[19] (K) | 70710.67811865476 | 10754.333487994296 | 10754.333487994296 |
| ne samples[19] (cm^-3) | 31706.12141898502 | 12103.58961106461 | 12103.58961106461 |
| ne err_minus (cm^-3) | 2131.452841720926 | 2555.6665684259024 | 2555.6665684259024 |

## Controlled diagnosis
On Linux x86-64 (FMA-capable CPU, GCC/GFortran 14.2), clean builds with original flags plus -mfma -ffp-contract=fast reproduced exactly all six ARM64 offending values. No other leaves exceeded tolerance. Clean builds with -mfma -ffp-contract=off restored 596/596 bitwise-equal numeric values, maximum relative difference 0. This isolates contraction as a sufficient cause of the observed discrepancy; native ARM64 confirmation is still required. The existing coupled diagnostic is known to be ill-conditioned (M0). No solver, data, sampling, or frozen tolerance changes.

## Changes
Both GNU Makefiles append -ffp-contract=off to the *default* macOS CXXFLAGS/FFLAGS (both architectures). Linux/Windows defaults unchanged; explicit environment/CLI flags continue to replace defaults as before; custom flags must be separately qualified. No CMake/Ninja. The macOS runner retains both independent science captures and stderr if comparison fails, then exits nonzero if either comparison failed; exact repeatability remains required. No changed comparator. Version metadata, changelog and freeze records updated. GPL-3.0-only retained.

## Local verification
Clean normal Linux native qualification PASS: all three libraries, 22 required exports, 361 tests no skips, two exact 596/596 comparisons and all 13 MC cases repeatable. GNU Make six-platform/backend configurations and flag overrides pass; macOS shell syntax passes. Full external atomic data qualification was not repeated; M0 reference retained.
Evidence: qualification/native/evidence/m3_2_fp and linux-x86-64-v0.3.127.1.

## Retest
Commit candidate to GitHub. Run existing manual Native macOS qualification workflow on both architectures. Upload both resulting artifacts.
Or, on native macOS with existing compiler/Python environment:
    bash qualification/native/qualify_macos.sh arm64 qualification-results-macos-arm64-1271
    bash qualification/native/qualify_macos.sh x86_64 qualification-results-macos-x86_64-1271
Run only the relevant command on each actual architecture. No full atomic database download needed for this fixture-based gate.
Accept M3.2 only when both v0.3.127.1 native jobs pass all gates including two unchanged frozen comparisons and exact same-host repeatability. Do not proceed to M3.3 until this is confirmed.
