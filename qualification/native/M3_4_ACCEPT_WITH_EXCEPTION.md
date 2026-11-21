# M3.4 — Linux ARM64 packaging ACCEPT WITH AUTHORIZED EXCEPTION
Date: 2026-12-09. Exception CT-M3.4-ARM64-NUMPY-001.

## Authorization and scope
Maintainer explicitly selected Approach A: "Preserve all scientific algorithms and continue packaging with an explicitly authorized qualification exception for the seven NumPy values." Accepted native evidence is v0.3.129.1; v0.3.129.2 incorporates the qualification policy. M3.4 accepted for packaging with documented exception, NOT strict scientific parity. No claim that the divergent samples are correct or converged. Full external-data science is not newly qualified on ARM64.

## Native evidence
Four v0.3.129.1 profile captures, each two runs, independently replayed. Each clean build ABI loading PASS, 22/22 exports, 361 tests no skips, exact same-host repeatability of 29 entries (13 MC). 589/596 strict numerical leaves pass on each capture, seven fail; all compiled C++ CEL, Fortran CEL, PIE and deterministic outputs pass. Four ARM profiles actually applied different OpenBLAS/optional SIMD choices but same seven failures. Raw native artifacts, original failure logs, complete per-run exception reports and local high-precision investigation retained under evidence/linux-arm64-v0.3.129.1-profiles. Artifact hashes in M3_4_NUMERICAL_INVESTIGATION_v0.3.129.1.md.

## Exact exception inventory
| Strict failed path | Original frozen value | Observed ARM64 value |
|---|---:|---:|
| /cross_mc_numpy/0/samples/7 | 70710.67811865476 | 10775.999424287076 |
| /cross_mc_numpy/0/samples/15 | 70710.67811865476 | 10770.578851578324 |
| /cross_mc_numpy/0/samples/25 | 70710.67811865476 | 10797.709009290962 |
| /cross_mc_numpy/1/err_minus | 2131.452841720926 | 3079.368212372199 |
| /cross_mc_numpy/1/samples/7 | 30030.978025779306 | 11464.11536244499 |
| /cross_mc_numpy/1/samples/15 | 31765.52245270495 | 12137.619429633505 |
| /cross_mc_numpy/1/samples/25 | 31765.52245270495 | 12148.983950655971 |

All seven remain strict FAIL. The separate audit allows only these paths AND actual values matching the recorded ARM64 value within original rtol=1e-10, atol=0. If instead a leaf matches its frozen reference it is an ordinary strict PASS; any other mismatch fails. All other original structural, numerical, native execution, dependency, architecture, pytest and repeatability gates remain. Only Linux aarch64 native doctor evidence with matching capture version, original frozen SHA-256, all three backends usable; live runner verifies native architecture independently. No exception on other platforms. No acceptance for new drift, NaN, shape change, missing backend, or changed frozen baseline. Original compare_science.py runs as before, strict exit and stderr preserved. Policy result is explicitly PASS_WITH_AUTHORIZED_EXCEPTION, not PASS. Offline replay is evidence review, not a native execution.

## Scientific limitation and follow-up
At low-temperature search point near 500 K, x86-64 NumPy solver's last-row normalization generates negative tiny excited populations; clipping produces zero denominator. Existing equib search can return original interval geometric midpoint 70710.678 K when no valid sign bracket survives. ARM64 samples 7/15/25 oscillate and exhaust 20 iterations, while x86-64 reports convergence to midpoint. Local 100-digit rate-matrix solve and first-row normalization experiment reproduced positive populations but changed all 32 coupled NumPy temperature draws. No scientific change incorporated. Exact ARM64 raw population values not yet measured. Separate post-packaging correction and scientific refreeze recommended, after high-precision, full-data and five-platform validation. Do not remove this exception silently.

## Next step
v0.3.129.2 restores single canonical default ARM64 CI; run Native Linux ARM64 qualification once to validate new policy integration (historical four-profile evidence already accepted under exception). Expected 361 tests, 589 strict passes, seven authorized exceptions, zero unapproved failures, exact repeatability, overall PASS_WITH_AUTHORIZED_EXCEPTION. Artifact native-linux-arm64.zip. M3.5 v0.3.130 may proceed retaining the exception and all previous platform requirements. No full external database needed for native workflow.

## v0.3.129.2 local regression
361 tests passed without skips; two strict comparisons with 596/596 exact numerical leaves; exact repeatability; all three Linux x86-64 binary hashes unchanged. Offline authorization guard verified both captures from each of four profiles, rejects arbitrary changed authorized leaf, changed compiled leaf, additional NumPy leaf, NaN and wrong architecture, and preserves strict PASS for exact baseline. Bash syntax and YAML parse validated. New runner itself not executed on native ARM64 in sandbox.
