# M3.5 ACCEPT — chianti-tools v0.3.130
Date: 2026-12-09. **Five-platform native packaging qualification CLOSED — PASS_WITH_AUTHORIZED_EXCEPTION.** v0.3.130 is the accepted development base for M4. Strict scientific parity is not claimed for the seven authorized Linux ARM64 NumPy values.

## Provenance
All five native jobs and aggregate report identify the same v0.3.130 source:
- Git commit: e9c275875ec861e3e1ac9f7183b432840062c145
- GitHub Actions run: 48417090161, attempt 1
- Frozen v0.3.122 synthetic baseline SHA-256: e38887f9b0e0247d4e3621b7f4118d2caac69d9f3a8d878b2770e8d0a59394d2

The maintainer uploaded all six artifacts. Independently ran the unchanged v0.3.130 audit_five_platform_closure.py against extracted evidence; its complete JSON output is identical to the GitHub closure summary, with no errors. Commit identity is recorded by CI, not a separate upstream git checkout validation. Existing immutable v0.3.130 source archive SHA-256 d40f280089e8cbfc4baf2a69de22bdac4c3cc8b50f1e1cf45838d12d156b63ab. No code changes made in this acceptance review.

## Results
| Native platform | Compiler | Tests | Native libraries / symbols | Strict leaves per run | Authorized exceptions | Maximum relative difference excluding exceptions | Exact same-host repeatability |
|---|---|---:|---|---|---:|---:|---|
| Linux x86-64 | GCC/GFortran 13.3.0 | 361 | 3/3, 22/22 | 596/596 | 0 | 2.1635999686072062e-14 | PASS |
| Linux ARM64 | GCC/GFortran 13.3.0 | 361 | 3/3, 22/22 | 589/596 | 7 | 1.993611442924627e-15 | PASS |
| macOS Intel | Apple Clang 17/GFortran 16.2 | 361 | 3/3, 22/22 | 596/596 | 0 | 5.4089999215180154e-15 | PASS |
| macOS ARM64 | Apple Clang 17/GFortran 16.2 | 361 | 3/3, 22/22 | 596/596 | 0 | 2.704499960759008e-14 | PASS |
| Windows x86-64 | MinGW-w64 UCRT64 GCC/GFortran 16.2 | 361 | 3/3, 22/22 | 596/596 | 0 | 4.2204950966546565e-16 | PASS |

All platforms: clean native compilation, architecture/dependency inspection, 3 usable libraries, 22 symbols, test XML confirms zero failures/errors/skips, two independent scientific captures, exact repeated 29-case science dictionaries including 13 MC cases. Python 3.12.16 Linux, 3.12.10 macOS/Windows; NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0. Across 5 platforms: 1805 test executions, 15 native libraries, 110 required exports (counted per platform), 10 captures / 5960 numerical comparisons, 5946 strict passing comparisons and 14 documented exception occurrences (seven distinct values repeated twice). No unauthorized discrepancies. Maximum relative difference for each platform is against the frozen baseline, not a cross-platform pairwise comparison; near-zero fields use their original absolute tolerance.

## Authorized exception
CT-M3.4-ARM64-NUMPY-001 applies only to Linux ARM64 and seven paths in the coupled NumPy MC fixture. Both v0.3.130 captures reproduce all seven approved observed values exactly; strict comparator fails as expected, separate policy returns PASS_WITH_AUTHORIZED_EXCEPTION, no new discrepancies. Scientific limitation: existing low-temperature population cancellation and nonconverged coupled diagnostic, documented in M3_4_NUMERICAL_INVESTIGATION_v0.3.129.1.md. Do not extend exception to other paths, platforms, values, or tolerances. Preserve strict output and refreeze only after separate approved scientific correction and validation.

## Original CI artifact SHA-256
- native-linux-x86_64.zip: 53384ef26792add2b538d4ff1d1460b1cdb659e61f08f96d818d7e5434be4985
- native-linux-arm64(1).zip: 785aa2c6d4b496dca67fa83453c743e1a8a198ee49681528e4722b9810c8b98d
- native-macos-x86_64(2).zip: 8e7495c1743f5260a99e7bc25c0d5a28b32df76bff9bc87448c698428b035117
- native-macos-arm64(2).zip: cf832004746fbc7088acb35c55c0c9ebe7bd38fbab6300be68269f013fa6952e
- native-windows-x86_64(2).zip: c92968afe79eb204d25c737cd93390e84004477c25c03a5b6a11ebf664d1404e
- native-closure-summary.zip: 0cc6a1e564baf17ad36341dea468a4a8e8a0bbfdb39c389e9cc374b58cae4ad1

Evidence bundle M3_5_NATIVE_EVIDENCE_v0.3.130.zip contains extracted native evidence, CI summary, independent summary and audit log. Preserve under qualification/native/evidence/five-platform-v0.3.130 in next development release. Acceptance report supersedes pending M3_5_STATUS.md, without modifying the accepted release archive.

## Next milestone
M3 CLOSED. No further native rerun required for v0.3.130. Proceed to v0.3.131 M4 Python build/install modernization when requested. GNU Make only; GPL-3.0-only; preserve native platform behavior and frozen scientific outputs. This is native source qualification, not installed wheel/conda or full external atomic database qualification. Full CHIANTI/RC 1000-sample workstation qualification remains v0.3.123.1 reference and should be repeated at final distribution closure. No PyPI/conda publication yet.

**v0.3.136.2 archival note:** The historical evidence is now stored in the separate archive documented in [HISTORICAL_EVIDENCE.md](../HISTORICAL_EVIDENCE.md). The original acceptance is unchanged.
