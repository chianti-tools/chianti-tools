# chianti-tools scientific freezes

Latest private numerical baseline: [M12 scoped scientific freeze (v0.6.3)](qualification/rt/M12_SCIENCE_FREEZE.md). Accepted M12.4i.7 workstation evidence: 897 tests, 25/25 gates; no public release implied. The M11 and M0 freezes below are preserved as historical records.

The corrected v0.5.10 public and private source distributions are frozen after the maintainer-confirmed PyPI release and CI run 49033058517. The scientific acceptance (121/121 BHW gates; 614 passed, 8 skipped) is unchanged. The M12.1 baseline file inventory is `qualification/rt/M11_BASELINE_SHA256.json`; original archive hashes and detailed evidence are retained privately.

- Latest CIE multiresolution baseline: [M11 scientific freeze (v0.5.10)](qualification/synth/M11_SCIENCE_FREEZE.md).
- Historical M0 atomic baseline follows; its original scope and hash are unchanged.

## CHIANTI-tools scientific baseline freeze — M0

**Revision:** v0.3.123 (2026-12-09)  
**Scientific reference:** v0.3.122, supplied source snapshot  
**Qualification:** ACCEPT for the supplied source snapshot on Linux x86-64; upstream Git commit unverified.

## 1. Reference identity

The input ZIP has no .git directory or recorded commit. Its SHA-256 is
`d70e0d8fdbab912243fcef2fa7fef7d7e3caf9e0cd0c0f7c0cc86a72c60080fb`.
The per-file SHA-256 inventory is `qualification/baseline/source-sha256.json`.
Do not substitute an invented commit: when the upstream checkout is available,
record `git rev-parse HEAD` and verify the inventory against it.

The XSTAR-tools reference snapshot is v0.6.91.5, archive SHA-256
`53828b476a1fe52acbb25fe0eab29be93aa29895f01305764afa4514bf39c906`.

## 2. Scope and acceptance

- No scientific algorithm, numerical flag, solver default, atomic data file,
  test source, native Makefile or loader changed.
- All six changed original files are metadata, version declaration, license,
  README or changelog. The original-source audit is recorded in
  `qualification/baseline/source-change-audit.json`.
- GNU Make remains the native build system. M1–M9 are not implemented here.
- The project is GPL-3.0-only; the GPLv3 text is synchronized with the supplied
  XSTAR-tools LICENSE. Third-party data notices remain intact.
- Distribution metadata previously reported 0.2.45 and MIT even though the
  Python package and Sphinx reported 0.3.122. All now report 0.3.123 and the
  generated core metadata contains License-Expression: GPL-3.0-only.

## 3. Test environment and evidence

Debian 13 Linux x86-64, CPython 3.12.16, NumPy 2.3.5, pytest 9.2.0,
GCC/GFortran 14.2.0. Full environment and compiler details are stored in
`qualification/baseline/environment.json`. The original GNU Fortran compiler
was absent; matching Debian GFortran and development packages were extracted
locally. Compiler search paths were supplied using FC on the make command line;
original scientific flags were unchanged.

| Test | v0.3.122 | v0.3.123 |
|---|---:|---:|
| Existing tests passed | 351 | 351 |
| Existing tests failed | 0 | 0 |
| Existing tests skipped | 0 | 0 |
| Pytest reported seconds | 9.04 | 9.05 |
| Required C++ CEL symbols | 9/9 | 9/9 |
| Required Fortran CEL symbols | 8/8 | 8/8 |
| Actual C++ PIE evaluation | verified | verified |

One environment-only pytest deprecation warning from the AnyIO plugin occurred
in both runs. The preliminary run before Fortran was available had 346 passes
and five skips; the complete run supersedes it. Logs and JUnit XML are included.

All libraries are ELF x86-64, with no unresolved dynamic libraries in the
baseline inspection. PIE exposes five C ABI functions. The C++ and Fortran
CEL status reports contain no missing required symbols.

## 4. Scientific reference results

The JSON captures use self-contained fixtures from existing tests and bundled
PIE rate data. MC seeds are 123, 32 samples for CEL; 20 samples, 8 calibration
samples for PIE. Saved sample arrays are part of the baseline, not just
summary statistics.

| Quantity | NumPy/Python | C++ | Fortran |
|---|---:|---:|---:|
| Synthetic population level 1 | 0.28571428571428575 | same | same |
| O III 5007 emissivity (erg cm^3 s^-1) | 1.6981361851544016e-21 | 1.698136185154394e-21 | 1.698136185154394e-21 |
| O III temperature (K) | 10779.325254456911 | same | same |
| S II density (cm^-3) | 12612.397292497033 | same | same |
| Temperature MC central value (K) | 10798.256898359967 | same | same |
| Density MC central value (cm^-3) | 12935.158948056825 | same | same |
| CEL abundance MC central value | 0.0003308995460759032 | same | same |
| Coupled MC Te (K) | 70710.67811865476 | same | same |
| Coupled MC ne (cm^-3) | 32884.96648772211 | same | same |

The coupled fixture is synthetic, and its temperature spread is zero; this is
not evidence of observational precision. PIE C++ and Python ion-fraction
vectors agree under the capture tolerance; native evaluation counts verify
that C++ actually ran. PB6-like deterministic PIE ICF(O)=2.271955615871345 and
ICF(Ne)=1.9804861036430905. All six ICFs and MC summaries are stored in JSON.

**Revision comparison:** 596 numeric leaves compared, all exactly equal,
maximum relative difference 0.0. Counts include one PIE native execution
counter. This is same-host parity, not a promise of bitwise equality across
architectures or compilers.

## 5. Representative performance

Median wall time per invocation, ms, after a warm-up (100 repeats for the
population microbenchmark, 3 for other cases). Single-thread OpenBLAS.
These are small synthetic workloads, not full database benchmarks. Shared
host load and caching may affect timings; the baseline capture ran alongside
the end of the regression run. No performance improvement is claimed.

| Case | NumPy | C++ | Fortran |
|---|---:|---:|---:|
| Synthetic population | 0.02760 | 0.00495 | 0.00506 |
| Temperature MC | 280.232 | 4.185 | 6.572 |
| Density MC | 141.146 | 2.694 | 3.411 |
| Abundance MC | 6.807 | 2.996 | 3.132 |
| Coupled Te/ne MC | 312.038 | 8.823 | 8.269 |

PIE deterministic ICF: 641.587 ms; PIE solution-resample MC: 253.260 ms
under the warm-cache capture protocol. Do not compare those different
workloads as a speedup. The raw repeated timings are in the capture JSONs.

## 6. Qualification policy for subsequent milestones

1. All original tests pass; no new failures or native-related skips accepted.
   Explicitly document any external-data test not runnable.
2. Preserve existing test tolerances, including population rtol=1e-11,
   atol=1e-13 (C++ fixture), Fortran rtol=1e-12, atol=1e-12, abundance MC
   rtol=1e-12, atol=0 and analytic solver tolerances already present.
3. For same-backend frozen capture comparisons, use proposed rtol=1e-10,
   atol=0 for dimensional/small quantities; atol=1e-13 only for dimensionless
   population and ion fractions. Compare structure, array shape, sample order,
   nonfinite masks and values. No blanket absolute tolerance for emissivities.
   Any legitimate platform-specific solver branch difference must be reviewed
   against the existing scientific oracle rather than silently loosening gates.
4. Require all three libraries and actual native PIE use; no silent fallback
   qualifies as native acceptance.
5. Benchmark performance separately using identical compiler flags, inputs,
   cache mode, repeat count and host. Investigate regressions; do not enforce
   cross-host wall-clock equivalence.
6. Record code diffs, source identity, compiler and dependency versions and
   test evidence at each ACCEPT gate. Scientific changes require a separate
   explicitly approved revision.

## 7. Reproduction

From the root of an extracted checkout with GNU Make, g++, gfortran, NumPy
and pytest installed:

```bash
make -C src/chianti_tools/cpp -j2
make -C src/chianti_tools/f90 -j2
export CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
PYTHONPATH=src python -m pytest -o addopts='' -q -ra
PYTHONPATH=src:tests python qualification/baseline/capture_science.py result.json
python qualification/baseline/compare_science.py \
    qualification/baseline/scientific-baseline-full.json result.json
```

The capture reuses existing tests' synthetic input constructors. Its
standalone baseline comparison requires all three native backends. It
does not require downloads or modify the scientific implementation.

## 8. Limitations and next step

No upstream Git metadata was supplied; the archive and per-file hashes are
the authoritative reference for this M0. No full external CHIANTI database,
recombination database or PB6 observational dataset was supplied. The
observational benchmark and full external scientific comparisons were not
rerun. This is not cross-platform, wheel or Conda qualification.

See `qualification/baseline/SOURCE_AUDIT.md` for detailed actionable findings.
Proceed to v0.3.124 (M1), platform-aware GNU Make modernization, after
review of M0. Preserve the source freeze.

## 9. v0.3.123.1 extension (PENDING)
Real-data partial qualification: 53 numeric leaves exactly equal between v0.3.122 and v0.3.123.1, 351 regression tests passed. Downloaded base rc2atomneb data, but full CHIANTI, full O II SSB17 and observational tables unavailable in this run. O II returned zero/NaN with incomplete fixture. See qualification/real_data/LOCAL_QUALIFICATION.md and evidence. Full qualification is pending; no algorithms changed. The only existing test change permits a fourth version component in the version-format test.

## 10. v0.3.124 M1 — Linux ACCEPT
Platform-aware GNU Make and wrappers only; default Linux compiler flags and
native sources preserved. 351/351 tests passed, 596/596 frozen synthetic
values exactly equal, and all three shared libraries byte-identical to
the original Linux sandbox baseline. Full workstation real-data M0 reference
is retained in qualification/m1/SCIENCE_FREEZE_v0.3.123.1_ACCEPT.md; it was not
rerun with unavailable full datasets in this sandbox. macOS and Windows
configuration tests pass; native execution remains unqualified.
See qualification/m1/M1_ACCEPT.md and evidence.

## 11. v0.3.125 M2 — Linux ACCEPT
All three native libraries load with 22/22 required exports. 361 tests pass,
including 10 new loader tests. 596 frozen synthetic numeric leaves and 53
partial real-data numeric leaves are exactly identical to v0.3.122. All three
Linux native binaries are byte-identical to the original sandbox baseline.
No changes to numerical implementation, compiler flags, or solver selection.
Full external data are unavailable here; the two previous incomplete O II
fixture failures remain unchanged. macOS/Windows discovery and Windows DLL
registration are simulated; native execution is not qualified. See
qualification/m2/M2_ACCEPT.md and evidence.

## 12. v0.3.126 M3.1 — Linux x86-64 native ACCEPT
Fresh GCC/GFortran 14.2 native builds: all three ELF64 x86-64 libraries
resolve dependencies, export all 22 required symbols, load via Python and
are byte-identical to the original v0.3.122 sandbox binaries. 361 tests
passed without skips. Two independent captures: 596/596 exact numeric
leaves each (including 543 MC leaves and one native PIE counter); same-host
repeatability exact. Partial external-data parity 53/53 values exact with
the two known missing-O-II errors; full M0 reference retained, not rerun.
See qualification/native/M3_1_ACCEPT.md and evidence. No science changes.

## 13. v0.3.127 M3.2 — macOS PENDING, Linux regression ACCEPT
Prepared native macOS qualification runner and manual Intel/ARM64 CI matrix.
Linux clean rebuild, dependency/export/loading checks and 361 tests passed.
596/596 numeric leaves exact twice, and Linux native binaries remain
byte-identical to v0.3.122. macOS dry-run configuration checks passed;
actual macOS compilation/execution still required. No science changes.
See qualification/native/M3_2_STATUS.md and evidence.

## 14. v0.3.127.1 M3.2 — FMA correction candidate
Intel v0.3.127 native CI passed all gates. ARM64 passed all 361 tests and
ABI/loading checks but failed six leaves of the coupled MC diagnostic.
Linux x86-64 with -mfma -ffp-contract=fast reproduced all six deviations
exactly; -mfma -ffp-contract=off restored all 596 frozen leaves exactly.
Default macOS builds now use -ffp-contract=off; external flag overrides
remain supported. No scientific algorithms or tolerances changed.
Both native macOS runs must pass for v0.3.127.1 acceptance.

## 15. v0.3.127.1 M3.2 — native macOS ACCEPT
Maintainer CI artifacts from both macOS architectures independently passed
all 361 tests, 22 symbols, both frozen 596-leaf comparisons and exact
same-host repeatability. All six ARM64 FMA deviations restored exactly.
Max relative differences Intel 5.409e-15 and ARM64 2.7045e-14.
See qualification/native/M3_2_ACCEPT.md and evidence/macos-v0.3.127.1.

## 16. v0.3.128 M3.3 — Windows qualification candidate
Windows GNU Make default flags now disable FP contraction. Windows UCRT64
runner and PE export/dependency inspection added; two help-test subprocess
path separators made platform-neutral. Linux full synthetic qualification
361/361 tests, two 596/596 exact comparisons, exact MC repeatability, and
unchanged library hashes. Windows native execution pending; no science
changes or tolerance relaxation. Full external datasets not rerun.

## 17. v0.3.128.1 M3.3 — Windows test portability correction
Native Windows v0.3.128 built all three PE32+ DLLs, resolved UCRT64 runtime
dependencies and verified 22/22 required exports. One documentation listing
test failed on a platform-native Windows path; 360 tests passed and no
science capture was reached. Corrected four expected path strings only
and made Windows failure logging synchronous. No scientific code, native
build flags, loader, data or tolerance changes. Native retest required.

## 18. v0.3.128.1 M3.3 — Windows ACCEPT
Native UCRT64 artifact independently verified: 361 tests, 22 symbols, two
596-leaf comparisons (max relative difference 4.2204950966546565e-16),
29 exact repeated science entries including 13 MC. See M3_3_ACCEPT.md.

## 19. v0.3.129 M3.4 — Linux ARM64 candidate
Default Linux AArch64 builds disable FP contraction, consistent with the
macOS ARM64 experiment. Native qualification via GNU compilers, ELF64
AArch64 headers, dependency and export inspection, doctor, all tests,
and two frozen comparisons with exact same-host repeatability. No science
algorithm or tolerance changes. Native ARM64 run pending.

## 20. v0.3.129.1 M3.4 — NumPy runtime investigation
Native ARM64 all 361 tests and 22 symbols passed, 589/596 frozen numeric
leaves passed; seven coupled NumPy MC leaves failed, both captures identical.
All compiled scientific outputs passed. Qualification-only diagnostic profiles
and iteration traces added; no science or tolerance changes. M3.4 not accepted.
See qualification/native/M3_4_FIX_STATUS.md.

## 21. v0.3.129.2 — M3.4 packaging acceptance with authorized exception
Maintainer explicitly authorized Approach A on 2026-12-09. Four native ARM64
profiles each pass 589/596 leaves, all 361 tests, all native ABI and loading
gates, exact repeated science. Seven known coupled NumPy leaves remain strict
FAIL, waived only for Linux AArch64 packaging on matching observed values.
Original v0.3.122 baseline and comparator unchanged. No scientific algorithms
modified. Future scientific correction requires separate milestone and refreeze.
See qualification/native/M3_4_ACCEPT_WITH_EXCEPTION.md.

## 22. v0.3.130 M3.5 — five-platform closure candidate
Unified CI requires all five native jobs from the same version, Git commit,
workflow run and attempt, plus independent replay of both science captures.
Retain original comparator and CT-M3.4-ARM64-NUMPY-001 only for observed
seven ARM64 NumPy values. New scientific deviations fail. Historical records
are evidence of earlier milestones, not a substitute for same-version closure.
Linux x86-64 local strict qualification passed; remaining native CI pending.
No science algorithms, data, Makefiles or tolerances modified.


## v0.6.5 — M12.5k.1 (private development candidate, 2026-12-15)

M12.5j is accepted for v0.6.4: six stage receipts, 1115 passing tests with zero failures/skips, scientific replay 3302.42 s, warning-strict Sphinx and both LaTeX documents, host wheel and sdist installation. Publication remains unauthorized. Both documentation-only amendments preserved the unchanged native and scientific evidence. The original amended manifest is `571a4c246a521df3c7b8411b756f59e6f4db92a55e96d20d0c0e32c6127aba77`; all 1614 entries were recovered and independently hashed. The immutable v0.6.4 tree and original evidence archives are separate from this active tree. See `qualification/private/m12_5j_frozen/cleanup.json` and `M12_5K1_STATUS.md` in `qualification/rt/`.

M12.5k.1 adds `rt.prepare_modern_cooling_nodes(chianti_root)` returning `ModernCoolingNodes`. Default grid: 801 warm log-temperature nodes (1e4–1e8 K), ten elements (H, He, C, N, O, Ne, Mg, Si, S, Fe), 112 ascending-charge stages, six processes (CEL, DI, EA, RR, DR, ff), float64 coefficients in erg cm^3 s^-1 per electron and ion. Coefficient storage is 4,306,176 bytes (4.11 MiB), excluding masks and metadata. Reuses the accepted RobustChiantiCooling partial bound-network, inverted-radiative exclusion, generalized metastable, total-recombination omission, Mao fallback and clipped Sutherland policies. All masks and raw atomic source hashes are retained; no extrapolation or invented coefficients. Node arrays are owned/read-only and reject invalid shapes, nonfinite/negative coefficients, invalid log grid and inconsistent zero/mask contracts.

```python
from chianti_tools import rt
nodes = rt.prepare_modern_cooling_nodes('/path/to/chianti11')
print(nodes.coefficients.shape)  # (801, 112, 6)
print(nodes.processes)  # ('cel', 'di', 'ea', 'rr', 'dr', 'ff')
```

The qualification driver checks actual CHIANTI data and six frozen abundance-weighted CIE curves at 81 nominally matching nodes (temperature rounding allowance 5e-14; no interpolation). The initial numeric target is 1e-12 with a per-row/process negligible coefficient floor. Actual-data execution remains pending; 15 new and 38 combined local focused tests passed; 1130 collected, full local regression interrupted by the execution limit with no final result. All five native libraries rebuilt locally. The NPZ produced by qualification is evidence only, not a supported cache. Off-grid interpolation, grid refinement, persistent cache loading, runtime NumPy/native contraction, performance benchmarking, radial replay and thermal API are k.2–k.9, not implemented yet. There is no finite-density, arbitrary cold interpolation, photon conservation, new Athena++ run or public release claim.


## v0.6.5 — M12.5k.2 (private development candidate, 2026-12-15)

M12.5k.1 is accepted according to the returned workstation results recorded in the December 15 conversation: 8/8 scientific gates, 38 focused passes, 1130 full passes without skips/failures, 446.53 s node preparation. The reported maximum ionic/process/total frozen-node replay errors are 7.2653e-14, 7.0421e-15 and 2.2980e-15. Original k.1 evidence remains an external immutable prerequisite; this reconstruction has not rerun that qualification. Earlier pending statuses below are historical.

M12.5k.2 adds `rt.interpolate_modern_cooling_nodes(nodes, temperature_K, method="log_log")`, `rt.modern_cooling_guard_temperatures(nodes)`, and `rt.merge_modern_cooling_nodes(*tables)`. The immutable result retains all six processes, the original 112-stage layout, units, atomic hashes and static/dynamic masks. Linear-linear, log-linear and log-log are selectable; exact nodes copy bit-for-bit, two positive endpoints use logarithmic coefficients for log-log, and zero endpoints fall back to log-linear without an artificial coefficient floor. Extrapolation is rejected. Direct guard nodes bracket the H/He Mao and Fe XXVII Sutherland coverage boundaries; in a narrow interval with changed masks, use the correct policy branch's endpoint, not a blend. Wider unguarded cross-policy queries raise. See `qualification/rt/M12_5K2_STATUS.md` for guard preparation, merge and usage.

The new qualifier `qualification/rt/qualify_m12_5k2.py` reuses original k.1 evidence, evaluates 201/401/801/1601/3201 base grids with direct guards, and compares three interpolation methods against 812 independent direct temperatures and ten frozen final radial exports. Four verified resumable blocks cover 3220 new temperatures. Off-grid direct comparison is distinct from the partly interpolated archived radial reference. The proposed numerical gates are 0.1% significant total and integrated radial cooling, 0.5% significant ionic and abundance-weighted process cooling, exact node and mask reconstruction, zero preservation and no negative coefficients or extrapolation. The smallest passing guarded table is selected; no passing candidate means no selected export. The explicit negligible-term denominator is 1e-12 of the reference channel peak (minimum 1e-300), with all-zero channels required to stay zero. No coefficient floor is applied. The 34 new tests and 72 combined focused tests pass locally (focused 1.13 s). The complete local regression reports 1136 passed, 28 skipped, zero failed in 59.25 s; the workstation target is 1164 without skips. All five native libraries built. Both LaTeX documents rendered through the accepted DVI/PS/PDF workflow. The static Sphinx API reference was regenerated; strict HTML rendering was not executed because Sphinx is unavailable in this environment. Actual CHIANTI convergence and grid selection remain pending. M12.5k.3 persistent cache and k.4–k.9 runtime/performance qualification remain planned. No changes to predecessor direct kernels and no public release authorization.

## v0.6.5 — M12.5k.4 (private development candidate, 2026-12-15)

M12.5k.3 accepted: 13/13 live gates, 1193 full regression passes; fully verified cache loading median 0.62241 s. The accepted 809-node table is unchanged. M12.5k.4 adds `rt.ModernCoolingEvaluation` and `rt.evaluate_modern_cooling_table`. A supplied `rt.PlasmaState` is processed in bounded chunks (default 1024), using the existing policy-aware interpolator, charge-neutral electron density and vectorized ionic contraction. Process and total cooling are in erg cm^-3 s^-1; no equilibrium solve, extrapolation, external EOS electron density or artificial zero filling. All outputs are read-only, with static masks and atomic provenance; dynamic mask output may be explicitly omitted without changing the calculation. No total-only optimization or native runtime contraction yet. Local 31 new and 132 combined focused tests passed. Actual-cache offline qualification: 10/10 gates, 1766 scalar-reference comparisons including archived CIE/PIE populations, maximum relative parity error 2.5321e-15. Full local regression interrupted after 23%; workstation target 1224 tests. Live source rehash and ten original radial records remain pending. No predecessor scientific qualifier repeated. See `qualification/rt/M12_5K4_STATUS.md` for commands, evidence and limitations.

```python
from chianti_tools import rt
nodes = rt.load_modern_cooling_cache(cache_path, chianti_root=chianti_root)
result = rt.evaluate_modern_cooling_table(nodes, plasma, chunk_size=1024)
print(result.total_cooling, result.process_cooling)
# Optional: return_dynamic_masks=False reduces output storage only.
```



## v0.6.5 — M12.5k.5 (private development candidate, 2026-12-15)

M12.5k.4 accepted: 13/13 live gates and 1224 full regression passes. M12.5k.5 adds an additive native cooling ABI in libctrt (C++17/OpenMP) and explicit `backend="native"`, `threads` and `library` options to `rt.evaluate_modern_cooling_table`. NumPy remains the default. The fused cell loop uses six process accumulators, retains atomic masks and charge-neutral density, preserves structural zeros and guarded interpolation, and uses no chunk-sized coefficient buffer. Native cutoffs are prepared from the exact accepted NumPy binary64 policy predicates; no direct physics or cache schema changed. Local 32 new tests and 164 focused tests passed. Actual-cache offline qualifier passed 16 gates, including 809 bit-identical nodes, 800 off-grid coefficient comparisons (maximum relative error 1.1523e-13), 1766 contraction states, 100000-cell comparison, and thread-count/serial parity. Standalone serial C++ ABI example passed. Live atomic/radial qualification and full workstation regression target of 1256 remain pending. See `qualification/rt/M12_5K5_STATUS.md` for commands and limitations. No earlier scientific replay or public release authorization.

```python
result = rt.evaluate_modern_cooling_table(
    nodes, plasma, backend="native", threads=8,
    return_dynamic_masks=False)
```



## v0.6.5 — M12.5k.6 (private development candidate, 2026-12-15)

M12.5k.5 accepted: 19/19 live gates and 1256 full regression passes after restoring the original frozen README. M12.5k.6 adds an owned native prepared table with precomputed logarithmic coefficients and interval metadata, and exact total-only evaluation. Six process contributions are still independently interpolated and accumulated in the accepted order; no pre-summed approximation is enabled. The cache schema, direct physics and six-process numerical reference are unchanged. Load and verify the accepted 809-node cache once, prepare once, and reuse the handle across supplied plasma states. Total cooling is in erg cm^-3 s^-1 and electron density in cm^-3. Static masks and provenance remain attached; dynamic masks and process outputs are omitted. Use the six-process API for those diagnostics.

```python
from chianti_tools import rt
nodes = rt.load_modern_cooling_cache(cache_path, chianti_root=chianti_root)
with rt.prepare_modern_cooling_total(nodes, method="log_log") as table:
    result = table.evaluate(plasma, threads=8)
    print(result.total_cooling, result.electron_density_cm3)
```

Local evidence: 40 new tests, 205 focused passes including frozen-source integrity, full regression 1268 passed and 28 skipped (64.80 s), and 25/25 offline actual-cache gates. Exact native total and electron density were bit-identical to the six-process reference on tested states. Matched warmed 100000-cell eight-thread median speedup 2.35x; fixed owned native table 10340728 bytes; numerical outputs 16 instead of 64 bytes per cell. The diagnostic pre-summed study reused 812 archived direct temperatures (maximum ionic total error 0.05661% versus direct); it is not a production option. Live atomic and radial checks and 1296-test workstation regression remain pending. No predecessor scientific replay or public release authorization. See `qualification/rt/M12_5K6_STATUS.md`.



## v0.6.5 — M12.5k.7 (private benchmark candidate, 2026-12-15)

M12.5k.6 accepted (28/28 scientific gates, 1296 regression passes). The additive qualification benchmark compares GF2012 full and total-only NumPy adapters, modern NumPy, native six-process and prepared native total-only evaluation on identical supplied plasma states. No production cooling kernels or atomic data changed. Initialization, warmed runtime, memory, numerical parity and physical differences are recorded separately. GF2012 has no qualified native path here. Local final benchmark: 20/20 offline gates, 115 timing rows, 60 memory rows, maximum relative parity error 1.58e-14. Full local regression: 1300 passed, 28 skipped; workstation target 1328. Full live matrix and radial checks pending. See `qualification/rt/M12_5K7_STATUS.md` for commands and limitations.

## v0.6.5 — M12.5k.8 (private radial replay candidate, 2026-12-15)

M12.5k.7 is accepted (24/24 workstation gates, 1331 regression passes, full one-million-cell matrix). M12.5k.8 adds the actual archived Athena++ superwind radial replay qualifier, reusing the 809-node log-log coefficient cache and a single native prepared total-only handle. All five production and five smoke runs (115 paired snapshots, 235520 cells) are replayed with both strict-warm and floor-boundary policies. Same-state NumPy, native six-process, prepared serial/OpenMP and matched GF2012 comparisons retain the original hydro/ionic state, separate historical diagnostics, exact spherical volumes and explicit excluded-cell masks. Final integrated powers match accepted M12.5k.7 evidence within 3.34e-16; maximum all-time numerical error 1.52e-14. Local 17/17 offline gates and 10 new unittest cases passed; live CHIANTI identity and full workstation regression remain pending. No earlier scientific qualifier rerun or production physics changes. Athena++ is the preferred integration target; FLASH/MAIHEM is deferred, AthenaPK/AthenaK are future 3D GPU targets. See `qualification/rt/M12_5K8_STATUS.md` for commands and limitations.

## v0.6.5 — M12.5k.9 (private native thermal interface candidate, 2026-12-15)

M12.5k.8 is accepted (19/19 live gates, 1341 full regression passes, 14 subtests and all 115 actual snapshot pairs). M12.5k.9 adds an independent C++17 thermal ABI and move-only RAII table owner, pinned SHA-256 native 809-node bundle loader, cell and batched rates and source steps, constant supplied heating and heat capacity, adaptive backward Euler with step doubling, explicit floor energy ledger, strict warm-domain failure statuses, shared immutable table/thread-safe evaluation and standalone native example. Fixed density and ionic populations; no EOS, ionization, RT or hydro evolution. Local 18/18 offline gates and 14 new unittest tests passed; 160 sampled actual superwind states gave exact initial-rate parity, identical serial/OpenMP records, maximum energy-ledger error 1.423e-14 and max final-temperature difference 1.034e-5 versus refined steps. Stable stiff linear manufactured equilibrium tested at dt/tau=1000. Live atomic provenance and full regression pending; actual Athena++ integration and GPU port not claimed. Athena++ is the priority; FLASH deferred. See `qualification/rt/M12_5K9_STATUS.md`.

# v0.6.5 — M12.5k final scientific freeze

**Accepted 2026-12-15.** All nine M12.5k stages accepted; no predecessor
scientific qualifier repeated. Final live native thermal qualification 20/20
and corrective full regression 1355 passed, 26 subtests passed (69.81 s).
Both the initial failed regression and the corrective logs are retained.
The k9 fix authorizes only the exact additive thermal Makefile digest;
all other historical reference hashes remain unchanged.

The accepted 809-node log-log warm coefficient cache, prepared native total-only
kernel and fixed-population native thermal interface are unchanged. Actual
Athena++ radial replay: 115 paired snapshots. The thermal qualification tested
160 diagnostic cell source steps, not coupled hydro evolution. Athena++ remains
the primary integration target; FLASH is deferred; AthenaPK/AthenaK device
implementation is future work.

See qualification/private/M12_5K_ACCEPTANCE.json for original archive hashes,
gates and logs. The consolidated external evidence bundle retains all eleven
original k1–k9/corrective archives unchanged and the native coefficient bundle.
Earlier v0.6.4 science remains frozen with its historical private acceptance
manifest; its original large external archives are not repackaged. No public
distribution, package release or installed binary qualification is asserted.

The compact source archive uses the validated active source inventory (no
machine-dependent binaries, CHIANTI database or raw simulation snapshots).
The new v0.6.6 development tree is separate; never overwrite this baseline.

## v0.6.6 — M12.6a/b private radial RT1D candidate (2026-12-15)

The M12.5k v0.6.5 scientific freeze is accepted (1355 passed, 26 subtests,
20/20 live thermal gates). New, separate v0.6.6 development tree.
Historical RT1D source audit 23/23 local gates; prescribed spherical opacity
photon transport 13/13 local gates, 15/15 new unittest tests. Maximum
incident-normalized photon closure 3.054e-14; exact-face volume relative
error 4.441e-16. Workstation acceptance pending. New opt-in module
`chianti_tools.rt.radial_transport`; no native ABI or accepted cooling
changes. No scattering, diffuse emission, ion evolution or energy deposition.
See `qualification/rt/M12_6AB_STATUS.md` and roadmap. Next M12.6c.


## M12.6c — Cell-local ionic opacity (2026-12-15)

M12.6a/b workstation qualification is accepted (23/23 and 13/13 gates;
15 focused tests); its receipts and source manifest are preserved. M12.5
remains frozen. New M12.6c implementation and local qualification: 19/19
focused unittest tests, 26/26 gates, 2048 shells, 112 ionic stages, maximum
opacity discrepancy 1.932e-15 and group photon closure 3.431e-14.
Workstation M12.6c acceptance remains pending.

Use `PreparedIonicOpacity` from `chianti_tools.rt.radial_opacity` with the
accepted Verner atomic files, a fixed ion layout and energy grid. Choose
`align_thresholds=True` before binning the incident SED on the returned grid.
Supply cell-local density and ionic fractions with a shared abundance vector
using `PlasmaState`. The native OpenMP or NumPy opacity contraction feeds
the existing photon-conserving radial march. No ionization or heating
calculation is introduced. See `examples/rt_radial_ionic_opacity.py` and
`qualification/rt/M12_6C_STATUS.md`. Next: M12.6d.


## M12.6d — Species-resolved absorption and primary photoionization (2026-12-15)

M12.6c workstation evidence accepted (26/26 gates, 19 tests); prior
science unchanged. New M12.6d local result: 21/21 focused tests and
25/25 gates. 2048 radial cells, 112 ion stages; maximum global group
photon closure 3.453e-14 and gamma scaled error 1.057e-15. Workstation
acceptance pending.

Use `evaluate_primary_photoionization` from
`chianti_tools.rt.radial_photoionization` with the prepared ionic
opacity, shell grid, prescribed plasma and grouped source. It partitions
absorbed photons by species opacity, reports integrated species rates,
volumetric primary events and per-target gamma using exact shell-average
direct flux including the transparent limit. Zero population does not
force the test-particle gamma to zero. Optional group-resolved absorption
has an allocation cap; default avoids the full species cube. No energy
deposition, Auger/secondary branching or ion evolution yet. The new
partition is NumPy and uses the accepted native/NumPy opacity backend.
See `qualification/rt/M12_6D_STATUS.md` and
`examples/rt_radial_primary_photoionization.py`. Next M12.6e.


## M12.6e — Frequency-group energy ledger and deposition (2026-12-15)

M12.6d workstation evidence accepted (25/25 gates, 21 tests).
New opt-in `PreparedRadialEnergy` from
`chianti_tools.rt.radial_energy` propagates photon and energy moments
independently, partitions absorbed power by species, and uses the actual
energy moment for primary kinetic/binding energy. Modes: primary
(hybrid/subshell, unresolved electron and binding budgets); fs10
(subshell primary deposition); detailed (subshell, accepted KM93,
CHIANTI IP and FS10 primary/Auger deposition). Known fluorescence,
ionic potential, secondary channels, excitation and signed unresolved
budgets are distinct. Ly-alpha is a subset of excitation. Zero
placeholders in unevaluated channels are not physical zero claims.
No net thermal solve or diffuse transfer.

19 focused tests and 19 local gates passed, 2048 shells, 112 ions.
Full CHIANTI-backed detailed atomic adapter qualification pending
workstation (5 detailed gates plus full completion). Local receipt
explicitly local_pass=true, pass=false. See
`qualification/rt/M12_6E_STATUS.md` and
`examples/rt_radial_energy.py`. Next M12.6f after full acceptance.


## M12.6f — Energy-grid and radial-grid convergence (2026-12-15)

M12.6e workstation qualification is accepted (24/24 gates and 19 focused
tests). Its exact receipt and immutable source manifest are retained;
no earlier science is repeated. New opt-in convergence utilities:
`chianti_tools.rt.radial_convergence` and
`qualification/rt/qualify_m12_6f.py`.

The study uses common diagnostic energy bands, threshold-aligned
logarithmic grids, independent pointwise continuum quadrature and an
independent analytic optical-depth integral for affine radial ionic
densities. Rates, energy budgets, transmitted spectra and mean photon
energy are compared on common bands and nested diagnostic shells.
The maximum channel-scaled error targets are 0.5% in energy and 0.1%
in radius, with a 1e-8 global significance floor. A passing candidate
requires two finer passing candidates. FS10 and detailed deposition
use separately refined grouped references. The actual group count
includes all inserted edges. Nominal 30 is a threshold-aligned base
grid, not the historical unaligned 30-bin implementation.

Scope: prescribed populations, controlled soft/hard spectra and
affine radial profiles; no hydro convergence, ionization iteration,
or universal grid guarantee. The accepted M12.5 cooling and M12.6a–e
runtime implementations are unchanged. See
`qualification/rt/M12_6F_STATUS.md` for measured results and
workstation qualification instructions. Next M12.6g only after
M12.6f acceptance.

### M12.6g — Native radial transport (candidate; workstation acceptance pending)

M12.6f is accepted on the workstation (37/37 qualification gates, 20
focused tests); its scientific convergence results are inherited unchanged.
M12.6g adds a separate C++17 radial C ABI (`ct_rt_radial.hpp`), OpenMP
parallelism across independent energy groups and a Python opt-in adapter
(`chianti_tools.rt.radial_native`). Shells remain causal; photon and energy
luminosities are marched independently using fixed group opacity.
The accepted NumPy reference and all previous physics kernels are unchanged.
Build with `make -f Makefile.radial rt-radial OPENMP=1` in
`src/chianti_tools/cpp` (serial and static variants also available).
The legacy Makefile and its targets are unchanged; rebuilding with the
legacy `rt` target alone omits the new ABI. Full diagnostics are optional;
reduced output contains only escape, absorbed fraction and closure per
group. Species absorption, secondary deposition, time-dependent ionization,
hydrodynamic coupling and GPU execution are not newly native-qualified.
See `qualification/rt/M12_6G_STATUS.md` for the new qualification.
M12.6h (actual archived superwind RT post-processing) follows acceptance.

### M12.6h — Archived Athena++ superwind RT replay (candidate)

M12.6g is workstation accepted (20/20 tests, 25/25 gates). M12.6h adds
`chianti_tools.rt.superwind_rt` and the archive-specific qualifier:
fixed archived stellar spectrum without endpoint extrapolation, actual
2,048-shell geometry, unchanged prescribed populations, native direct
photon/energy replay and final-profile FS10/detailed deposition. The
five model families share an explicit post-processing illumination;
this is not the historical source-step evolution. The new replay-only
deposition tail guard records negligible dropped deposition power as
unresolved, while direct absorption is unchanged. No accepted science
kernel or prior qualification is modified or repeated. Local fallback
uses accepted final-profile NPZ evidence; full raw HDF5 and CHIANTI
detailed evaluation require workstation qualification. See
`qualification/rt/M12_6H_STATUS.md`. M12.6i follows H acceptance.

## v0.6.7 — M12.7h private freeze candidate (2026-12-16)

M12.7a–g workstation evidence accepted. M12.7h transitions version metadata, verifies immutable historical receipts and source bytes, rebuilds native libraries and executes integrated regression; no previous scientific campaign is replayed. Private freeze pending M12.7h workstation acceptance. Scope: causal radial PIE and fixed-density thermal roots, seven-element warm-prefix actual Athena++ replay, primary FS10 native fixed-temperature reduced diagnostics. No full native thermal-root orchestration, live hydrodynamic coupling or GPU qualification. Athena++ first; AthenaPK/AthenaK later. v0.6.8 optically thin BlackHoleWeather PIE pilot precedes full 3D transfer. See qualification/rt/M12_7H_FREEZE.md.
