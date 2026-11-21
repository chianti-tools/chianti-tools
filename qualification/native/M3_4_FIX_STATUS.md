# v0.3.129.1 — M3.4 Linux ARM64 runtime investigation
Date: 2026-12-09. **ARM64 qualification remains NOT ACCEPTED.** v0.3.128.1 is the last accepted development base.

## Native v0.3.129 evidence
Artifact native-linux-arm64.zip SHA-256 ff28a7d717a084a1451be4ed7028e18af0da25839824f8885bca1b4f59499495. Ubuntu 24.04 aarch64, GCC/GFortran 13.3.0, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. Clean ELF64 AArch64 build, dependencies, doctor, all 22 symbols and all 361 tests passed; -ffp-contract=off present in both compiler flags. Exact same-host 29-case repeatability, including 13 MC. All 589 remaining numeric leaves pass unchanged tolerances in both captures. Only seven leaves fail, all in cross_mc_numpy: Te samples 7/15/25 changed from 70710.67811865476 K to 10775.999424287076 / 10770.578851578324 / 10797.709009290962; corresponding density samples and lower density error also changed. All compiled CEL/PIE values pass. See evidence/linux-arm64-v0.3.129-failed/all-leaf-audit.json.

## Hypothesis and experiment
This is not the previous macOS native FMA defect: the affected solver uses NumPy (including LAPACK and log-grid math), not the compiled CEL code; its candidate selection is sensitive to rounding. Exact cause not established. x86-64 targeted probes with default, Haswell, Sandybridge, Nehalem, Core2, Prescott OpenBLAS core types and optional NumPy SIMD disabled all preserved the frozen coupled fixture. The local qualification-only trace also matches all leaves. No proof yet of a specific ARM BLAS/SIMD cause. ARMV8 core may be unavailable or fall back; runtime log must verify actual implementation.

## v0.3.129.1 changes
No production science source, Makefiles, test expectations, baseline or comparator modifications. Version metadata, YAML literal-block syntax correction, qualification-only Python tracing and four independent ARM CI profiles:
- default
- generic-blas (OPENBLAS_CORETYPE=ARMV8)
- baseline-simd (disable available optional NumPy dispatch features, not mandatory baseline)
- generic-blas-baseline-simd (both)
Each uses identical pinned NumPy/SciPy/pytest and threadpoolctl only for runtime inspection. All profiles run the full original gates; runtime probe saves actual sampled ratios and coupled iteration histories for all 32 samples; runtime configuration included. Matrix fail-fast false; artifacts uploaded even on failure. No silent fallback to a passing profile, no changed default installed behavior. A pass with a nondefault profile alone is not acceptance of the default environment.

## Next action
Run Native Linux ARM64 qualification on v0.3.129.1 and provide all four artifacts, including failed jobs:
native-linux-arm64-default.zip, native-linux-arm64-generic-blas.zip, native-linux-arm64-baseline-simd.zip, native-linux-arm64-generic-blas-baseline-simd.zip.
If all still fail, inspect iteration histories and compare actual NumPy/OpenBLAS implementations; consider a controlled reference BLAS build or separately approved scientific correction only after isolating the cause. Never relax tolerances, exclude the seven leaves, switch the NumPy fixture to a compiled backend, or regenerate the baseline. Native M3.4 not closed until a supported runtime configuration has been verified and disposition explicitly agreed. Full external data not required for this investigation.

## Local regression
Clean Linux x86-64 native qualification PASS: 361 tests no skips, both 596/596 exact comparisons, exact repeatability and unchanged three binary hashes. YAML parsed successfully and runner passed bash syntax check; probe ran with zero mismatches. ARM profiles not executed locally.
