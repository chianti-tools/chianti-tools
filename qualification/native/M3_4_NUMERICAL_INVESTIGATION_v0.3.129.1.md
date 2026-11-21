# M3.4 — Linux ARM64 numerical investigation after v0.3.129.1
Date: 2026-12-09. Disposition: **NOT ACCEPTED for complete frozen science; compiled backends pass.** Last accepted development base v0.3.128.1. No production changes proposed or made without explicit approval.

## Four-profile results
Independently enumerated all 596 numerical leaves using original tolerances for each of the four artifacts. Each had 589 pass, 7 fail, identical repeated science dictionaries, 361 passing tests with no skips and 22 native symbols. All seven failures identical to v0.3.129, only cross_mc_numpy. All other deterministic, C++/Fortran MC, PIE values satisfy frozen criteria.

| profile | actual OpenBLAS core | optional SIMD | mismatches |
|---|---|---|---:|
| default | neoversev2 | enabled | 7 |
| generic-blas | armv8 | enabled | 7 |
| baseline-simd | neoversev2 | disabled ASIMDHP/ASIMDFHM/SVE | 7 |
| generic-blas-baseline-simd | armv8 | disabled ASIMDHP/ASIMDFHM/SVE | 7 |

Artifact SHA-256:
- default f7dca7af0e2a1cbd6e043210697e2840a94c8f80cee7f4de773e126fb6227366
- baseline-simd 671a11e7730c20a4b65f9853de36a2f470b52c16dd27e9b28b772238c1de6a93
- generic-blas 816a2325dcb8719e29e7a881ff732d33097ca84cd1d802ecd1f87c2214c23000
- generic-blas-baseline-simd 3aea344de763d9ef2b93865bf612a4d53e4bb6a13b75fe966aa331f22e228fa4

Optional vector dispatch and selected OpenBLAS core are not sufficient to resolve the issue; this does not rule out LAPACK arithmetic or baseline SIMD/libm differences.

## First divergent coupled iteration
Input temperature and density ratios are exactly identical for samples 7,15,25. First coupled iteration agrees exactly with x86-64. At iteration 2 ARM transitions to a different root at ~10,800 K; x86 remains at 70,710.678 K and declares convergence. ARM cycles with period three for sample 7, period two for samples 15 and 25, stopping at max_iter=20 without convergence. The reported MC outputs are the final iterates, not converged roots. This is a scientific limitation of the existing fixture/solver, not a packaging or native-library ABI failure.

## Local x86-64 experiment: low-temperature population numerical defect
The existing equib search samples a 4-point log grid from 500 to 1e7 K. At second iteration of the failing samples the first point is 499.99999999999994 K on x86. For sample 7 (ne=30030.978025779306), existing line_ratio is NaN at this point, and subsequent grid evaluations are all above target. Existing _solve_equib_style retains the original interval and returns geometric midpoint sqrt(500*1e7)=70710.67811865476 K when no valid sign-change bracket survives. It is not evidence of a physically converged root.

The NumPy population solver forms M with incoming rates off diagonal, negative total departure rates on diagonal, then replaces the LAST balance equation with population normalization. Solving the resulting binary64 M at the low-T point yields negative excited populations; _clean_population clips them to zero, causing zero denominator and NaN. The raw values are vastly larger in magnitude than the physically positive excited populations computed from the same binary64 rates with 100-digit decimal diagonal summation/elimination and normalization in the FIRST row.

| sample | raw frozen level 4 | raw frozen level 5 | experimental first-row level 4 | experimental first-row level 5 |
|---|---:|---:|---:|---:|
| 7 | -1.0993124412721766e-18 | -1.898205327882738e-20 | 2.8292041478793302e-27 | 2.129028827169228e-58 |
| 15,25 | -1.1578510735801582e-18 | -2.0066444549855296e-20 | 2.9806112803987387e-27 | 2.251087763378442e-58 |

100-digit reference agrees with first-row experiment to floating-point rounding. Merely solving the old rounded matrix with more precision is not equivalent to forming the balance equations with precise row sums. This establishes a numerical cancellation defect locally; exact ARM raw populations have not yet been captured. The probe records actual rate matrix and raw populations for both the actual grid point and explicit neighboring temperatures to verify on ARM.

## Scientific consequences of experimental stabilization
In-memory diagnostic-only substitution of the normalization equation (first instead of last) changes all 32 frozen coupled NumPy temperature samples on x86-64. Median Te shifts 70710.67811865476 -> 10781.422725039418 K; median ne 32884.96648772211 -> 12571.385108395414 cm^-3. Three highlighted samples become Te 10808.580197532567, 10803.143235954121, 10830.355420537931 K. This is experimental evidence, not a qualified scientific correction or a claim of true astrophysical temperatures. The source was not changed; no baseline regenerated. The prior acceptance policy explicitly prohibited changing science algorithms and tolerances.

## Recommended decision
A) Keep existing science unchanged, record narrowly scoped platform-specific known limitation and explicitly authorize an exception to the full 596-leaf gate (589 pass; 7 known nonconverged NumPy leaves remain reported FAIL, not relabeled PASS). Native compiled backends can be accepted separately. Not a complete strict M3.4 acceptance.
B) Prefer scientific correctness: authorize a separate scientific correction milestone, investigate stable normalization/pivoting and no-bracket/nonconvergence behavior, validate deterministic/MC and full atomic-data suite on reference host, verify all five platforms, then establish a new scientific baseline with explicit reviewed differences. Keep v0.3.122 archive frozen. Do not simply replace the baseline values or choose a solver to hide the issue.
C) Attempt controlled dependency builds with reference BLAS/LAPACK and separate rounding if strict old outputs are mandatory. No assurance of restoring the artifact; does not repair the demonstrated instability.

Do not perform another four-profile run. Optional targeted diagnostic: from v0.3.129.1 source root, with downloaded probe script and ordinary NumPy installed:
```bash
PYTHONPATH=src:tests OPENBLAS_NUM_THREADS=1 CHIANTI_TOOLS_NO_PROMPT=1 \
python /path/to/probe_low_temperature_population.py low-temperature-arm64.json
```
No native libraries/data download necessary. Script uses only stdlib Decimal, NumPy and existing fixtures; monkeypatch limited to the diagnostic process; experimental result is deliberately not acceptance. Local evidence supplied as low_temperature_population_x86_64.json. 
