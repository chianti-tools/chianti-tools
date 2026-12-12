# CHANGELOG

## v0.6.5 — M12.5k.9 (private native thermal interface candidate, 2026-12-15)

M12.5k.8 is accepted (19/19 live gates, 1341 full regression passes, 14 subtests and all 115 actual snapshot pairs). M12.5k.9 adds an independent C++17 thermal ABI and move-only RAII table owner, pinned SHA-256 native 809-node bundle loader, cell and batched rates and source steps, constant supplied heating and heat capacity, adaptive backward Euler with step doubling, explicit floor energy ledger, strict warm-domain failure statuses, shared immutable table/thread-safe evaluation and standalone native example. Fixed density and ionic populations; no EOS, ionization, RT or hydro evolution. Local 18/18 offline gates and 14 new unittest tests passed; 160 sampled actual superwind states gave exact initial-rate parity, identical serial/OpenMP records, maximum energy-ledger error 1.423e-14 and max final-temperature difference 1.034e-5 versus refined steps. Stable stiff linear manufactured equilibrium tested at dt/tau=1000. Live atomic provenance and full regression pending; actual Athena++ integration and GPU port not claimed. Athena++ is the priority; FLASH deferred. See `qualification/rt/M12_5K9_STATUS.md`.

## v0.6.5 — M12.5k.8 (private radial replay candidate, 2026-12-15)

M12.5k.7 is accepted (24/24 workstation gates, 1331 regression passes, full one-million-cell matrix). M12.5k.8 adds the actual archived Athena++ superwind radial replay qualifier, reusing the 809-node log-log coefficient cache and a single native prepared total-only handle. All five production and five smoke runs (115 paired snapshots, 235520 cells) are replayed with both strict-warm and floor-boundary policies. Same-state NumPy, native six-process, prepared serial/OpenMP and matched GF2012 comparisons retain the original hydro/ionic state, separate historical diagnostics, exact spherical volumes and explicit excluded-cell masks. Final integrated powers match accepted M12.5k.7 evidence within 3.34e-16; maximum all-time numerical error 1.52e-14. Local 17/17 offline gates and 10 new unittest cases passed; live CHIANTI identity and full workstation regression remain pending. No earlier scientific qualifier rerun or production physics changes. Athena++ is the preferred integration target; FLASH/MAIHEM is deferred, AthenaPK/AthenaK are future 3D GPU targets. See `qualification/rt/M12_5K8_STATUS.md` for commands and limitations.

## v0.6.5 — M12.5k.7 (private benchmark candidate, 2026-12-15)

M12.5k.6 accepted (28/28 scientific gates, 1296 regression passes). The additive qualification benchmark compares GF2012 full and total-only NumPy adapters, modern NumPy, native six-process and prepared native total-only evaluation on identical supplied plasma states. No production cooling kernels or atomic data changed. Initialization, warmed runtime, memory, numerical parity and physical differences are recorded separately. GF2012 has no qualified native path here. Local final benchmark: 20/20 offline gates, 115 timing rows, 60 memory rows, maximum relative parity error 1.58e-14. Full local regression: 1300 passed, 28 skipped; workstation target 1328. Full live matrix and radial checks pending. See `qualification/rt/M12_5K7_STATUS.md` for commands and limitations.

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

## v0.6.5 — M12.5k.5 (private development candidate, 2026-12-15)

M12.5k.4 accepted: 13/13 live gates and 1224 full regression passes. M12.5k.5 adds an additive native cooling ABI in libctrt (C++17/OpenMP) and explicit `backend="native"`, `threads` and `library` options to `rt.evaluate_modern_cooling_table`. NumPy remains the default. The fused cell loop uses six process accumulators, retains atomic masks and charge-neutral density, preserves structural zeros and guarded interpolation, and uses no chunk-sized coefficient buffer. Native cutoffs are prepared from the exact accepted NumPy binary64 policy predicates; no direct physics or cache schema changed. Local 32 new tests and 164 focused tests passed. Actual-cache offline qualifier passed 16 gates, including 809 bit-identical nodes, 800 off-grid coefficient comparisons (maximum relative error 1.1523e-13), 1766 contraction states, 100000-cell comparison, and thread-count/serial parity. Standalone serial C++ ABI example passed. Live atomic/radial qualification and full workstation regression target of 1256 remain pending. See `qualification/rt/M12_5K5_STATUS.md` for commands and limitations. No earlier scientific replay or public release authorization.

```python
result = rt.evaluate_modern_cooling_table(
    nodes, plasma, backend="native", threads=8,
    return_dynamic_masks=False)
```

## v0.6.5 — M12.5k.4 (private development candidate, 2026-12-15)

M12.5k.3 accepted: 13/13 live gates, 1193 full regression passes; fully verified cache loading median 0.62241 s. The accepted 809-node table is unchanged. M12.5k.4 adds `rt.ModernCoolingEvaluation` and `rt.evaluate_modern_cooling_table`. A supplied `rt.PlasmaState` is processed in bounded chunks (default 1024), using the existing policy-aware interpolator, charge-neutral electron density and vectorized ionic contraction. Process and total cooling are in erg cm^-3 s^-1; no equilibrium solve, extrapolation, external EOS electron density or artificial zero filling. All outputs are read-only, with static masks and atomic provenance; dynamic mask output may be explicitly omitted without changing the calculation. No total-only optimization or native runtime contraction yet. Local 31 new and 132 combined focused tests passed. Actual-cache offline qualification: 10/10 gates, 1766 scalar-reference comparisons including archived CIE/PIE populations, maximum relative parity error 2.5321e-15. Full local regression interrupted after 23%; workstation target 1224 tests. Live source rehash and ten original radial records remain pending. No predecessor scientific qualifier repeated. See `qualification/rt/M12_5K4_STATUS.md` for commands, evidence and limitations.

```python
from chianti_tools import rt
nodes = rt.load_modern_cooling_cache(cache_path, chianti_root=chianti_root)
result = rt.evaluate_modern_cooling_table(nodes, plasma, chunk_size=1024)
print(result.total_cooling, result.process_cooling)
# Optional: return_dynamic_masks=False reduces output storage only.
```

## v0.6.5 — M12.5k.3 (private development candidate, 2026-12-15)

M12.5k.2 accepted: 12/12 live gates, 1164 regression passes; selected 801 base + 8 guard nodes, policy-aware log-log. M12.5k.3 adds `rt.import_modern_cooling_evidence`, `rt.save_modern_cooling_cache`, `rt.load_modern_cooling_cache` and `rt.verify_modern_cooling_atomic_sources`. The schema-1 compressed NPZ retains the exact qualified 809 × 112 × 6 binary64 coefficients and all six masks, with canonical metadata, independent pinned array hashes, 672 atomic hashes, core kernel hashes, and evidence provenance. Default loading requires live CHIANTI verification; explicit `verify=False` is offline inspection only. No silent rebuild, arbitrary table acceptance or physics changes. Atomic same-directory replacement is validated before commit. Actual accepted export round-tripped bit-for-bit locally; 11 offline gates and 2833 interpolation queries passed. 29 new and 101 combined focused tests passed; native builds successful; full local regression interrupted, workstation target 1193. Live 13-gate qualification pending. See `qualification/rt/M12_5K3_STATUS.md`.

```python
from chianti_tools import rt
nodes = rt.import_modern_cooling_evidence('artifacts-v0.6.5-m12.5k2.tar.gz')
rt.save_modern_cooling_cache(nodes, 'modern_cooling_chianti11.0.2_warm_801.npz')
nodes = rt.load_modern_cooling_cache('modern_cooling_chianti11.0.2_warm_801.npz', chianti_root='/path/to/chianti11')
```

## v0.6.5 — M12.5k.2 (private development candidate, 2026-12-15)

M12.5k.1 is accepted according to the returned workstation results recorded in the December 15 conversation: 8/8 scientific gates, 38 focused passes, 1130 full passes without skips/failures, 446.53 s node preparation. The reported maximum ionic/process/total frozen-node replay errors are 7.2653e-14, 7.0421e-15 and 2.2980e-15. Original k.1 evidence remains an external immutable prerequisite; this reconstruction has not rerun that qualification. Earlier pending statuses below are historical.

M12.5k.2 adds `rt.interpolate_modern_cooling_nodes(nodes, temperature_K, method="log_log")`, `rt.modern_cooling_guard_temperatures(nodes)`, and `rt.merge_modern_cooling_nodes(*tables)`. The immutable result retains all six processes, the original 112-stage layout, units, atomic hashes and static/dynamic masks. Linear-linear, log-linear and log-log are selectable; exact nodes copy bit-for-bit, two positive endpoints use logarithmic coefficients for log-log, and zero endpoints fall back to log-linear without an artificial coefficient floor. Extrapolation is rejected. Direct guard nodes bracket the H/He Mao and Fe XXVII Sutherland coverage boundaries; in a narrow interval with changed masks, use the correct policy branch's endpoint, not a blend. Wider unguarded cross-policy queries raise. See `qualification/rt/M12_5K2_STATUS.md` for guard preparation, merge and usage.

The new qualifier `qualification/rt/qualify_m12_5k2.py` reuses original k.1 evidence, evaluates 201/401/801/1601/3201 base grids with direct guards, and compares three interpolation methods against 812 independent direct temperatures and ten frozen final radial exports. Four verified resumable blocks cover 3220 new temperatures. Off-grid direct comparison is distinct from the partly interpolated archived radial reference. The proposed numerical gates are 0.1% significant total and integrated radial cooling, 0.5% significant ionic and abundance-weighted process cooling, exact node and mask reconstruction, zero preservation and no negative coefficients or extrapolation. The smallest passing guarded table is selected; no passing candidate means no selected export. The explicit negligible-term denominator is 1e-12 of the reference channel peak (minimum 1e-300), with all-zero channels required to stay zero. No coefficient floor is applied. The 34 new tests and 72 combined focused tests pass locally (focused 1.13 s). The complete local regression reports 1136 passed, 28 skipped, zero failed in 59.25 s; the workstation target is 1164 without skips. All five native libraries built. Both LaTeX documents rendered through the accepted DVI/PS/PDF workflow. The static Sphinx API reference was regenerated; strict HTML rendering was not executed because Sphinx is unavailable in this environment. Actual CHIANTI convergence and grid selection remain pending. M12.5k.3 persistent cache and k.4–k.9 runtime/performance qualification remain planned. No changes to predecessor direct kernels and no public release authorization.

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


### M12.5j second documentation-only amendment (2026-12-15)

Make the PIE effective-temperature LaTeX section a standalone article for the existing qualification driver; repair legacy literal newline escapes and three malformed verbatim commands. No changes to scientific formulas, runtime source, tests, native binaries, or qualification thresholds. Preserve the prior amended scientific/native receipts and require fresh preflight, regression, distribution and documentation qualification.


### M12.5j documentation-only amendment (2026-12-15)

The Fedora scientific replay passed all accepted parent qualifiers and the integrated live-file checks, with 1115 regression passes. Strict Sphinx rendering exposed an ambiguous `FilterSelection.source_plasma` reference. The shared Sphinx configuration explicitly resolves this constructor annotation to `chianti_tools.synth.model.PlasmaState`, not `chianti_tools.rt.state.PlasmaState`. No runtime source, physics, native code, tests, atomic data, or scientific tolerance changes. Original native/scientific receipts and their output hashes are preserved and explicitly carried forward only after validating the original source inventory, environment, and native binaries. Preflight, regression, distribution and strict documentation rendering must be rerun for the amended candidate; finalization must reverify live data. This is not a new scientific replay or a public release authorization.


## M12.5j — Final scientific qualification and private v0.6.4 freeze (candidate)

M12.5i.6 is accepted: 17/17 integrated gates, 86 focused tests, 1103 full regression passes in 79.57 s, zero failures or skips and all 965 live input files verified. The returned original archive is preserved. M12.5j adds an independent staged freeze driver (`qualification/rt/qualify_m12_5j.py`) and twelve regression tests; expected complete count 1115. No production kernels, atomic data, solver defaults or existing tolerances are changed. The private candidate source and historical archive manifests pin the reconstructed input bytes; three failed historical candidates remain explicitly superseded. The large i.5 radial archive remains external.

The final qualification runs preflight, native C++17/OpenMP and Fortran build, exact full regression, scientific replay, host wheel/source installation and documentation rendering. The replay uses the accepted original qualifiers; c includes b and i.1a includes f.2a/g.1/h/i.1, so those expensive children are not run again separately. Independent PIE and radial replay comparisons preserve exact masks and compare significant cooling/heating at 1e-8 and population row L1 at 1e-7, with the prior 1e-10 exported-array closure criterion unchanged. The existing physical tolerances are not relaxed. Full scientific replay requires CHIANTI 11.0.2 and original Athena++ benchmark/run data. No new Athena++ simulations are needed. Independent parent qualifiers still prepare their own atomic tables; caching is deferred to M12.5k. Stages have hash-bound receipts and can be run separately; a final PASS requires all six passing stages, verified live inputs and unchanged source/native libraries. The host distribution and documentation checks do not authorize publication or guarantee all platforms. Documentation builds existing generated assets without rerunning data-dependent examples.

```bash
BENCH="$PWD/../superwind-1d-benchmark"
python -u qualification/rt/qualify_m12_5j.py --stage all \
    --out-dir m12_5j-freeze --evidence-dir "$PWD" \
    --chianti-root ./chianti --benchmark-root "$BENCH" \
    --runs-root "$BENCH/runs" --threads 8
```

See `qualification/rt/M12_5J_FREEZE.md` for prerequisites, individual stages, reproducibility and evidence collection. A candidate preflight is not a completed scientific freeze. After workstation acceptance, clean the private tree, retaining immutable evidence externally. The agreed next development version is v0.6.5 M12.5k (fully tabulated six-process modern cooling, persistent cache, NumPy and native C++17/OpenMP, total-only optimization and GF2012 performance benchmarks). M12.6/v0.6.6 is photon-conserving radial RT1D; M12.7/v0.6.7 is coupled radial ionization and thermal RT. Modern direct physics is the reference, not forced agreement with GF2012.


## M12.5i.6 — Integrated cooling-comparison qualification (private)

M12.5i.5 accepted on EL8: 23/23 actual-data gates, 15/15 GF2012-only gates, 77 focused tests and 1094/1094 full regression tests (79.83 s, no failures or skips); full actual-data radial qualification took 456.71 s. M12.5i.6 is an offline numerical evidence integration, not a new atomic-physics solve. The original six returned M12.5i.1–i.5 workstation archives are pinned by SHA-256 (including i.1a). The earlier i.1/i.1a regression transcripts were stale; their successful scientific gate records remain valid, and subsequent clean full regressions at i.2–i.5 provide later evidence. The newest radial archive is deliberately external to the cumulative source ZIP (approximately 78 MiB); preserve the exact original archive, not a regenerated tarball. The `workstation_final` directory contains the compact i.5 gate JSON/logs and a reference manifest for that external archive. The integrated qualifier takes the directory of all six original returned archives. They are not replaced by derived results.

The integrated qualifier checks 17 gates: predecessor and archive integrity, latest full regression evidence, identical recorded CHIANTI inventory (672 files), identical GF2012 inventory (30 tables) and abundance data, 230 snapshot hashes and ten input hashes, CIE/PIE ionic/element/process contraction, common-grid dark CIE parity, atomic omission/partial masks, radial JSON identity, all-time state and historical-power parity, 230 policy-history contractions and CSV records, radial atomic masks, coverage, ten final NPZ/CSV profiles with independent volume contraction and matching i.4 states, high-temperature diagnostic replay, and completion. Optional actual-file rehashing (`--benchmark-root`, `--runs-root`, `--chianti-root`) requires no coefficient or equilibrium calculation. Missing or changed input archives fail closed. The acceptance tolerance for this offline exported-array consistency check is relative $10^{-10}$, with exact zero and NaN-mask agreement; it does not relax any solver tolerances. Local result: 17/17 gates, 53 benchmark source/data files, 230 actual HDF5 files and ten actual inputs rehashed; the 672 CHIANTI hashes agree between the earlier actual-data ledgers, but the full database was not available for live-file rehashing locally. Maximum relative errors: CIE/PIE ledger contraction 6.327e-16, dark CIE common-grid replay 1.5635e-14, history ledger contraction 6.0500e-14, final radial NPZ/CSV and volume contraction 1.6905e-11; history CSV and prior state/power parity exactly zero. Nine new tests, 86 combined focused tests passed, 1103 total collected. No production kernels changed.

At $10^8$ K the ISM dark case has modern/GF2012=1.203874; modern electron-ion free-free alone is 1.177419 times the entire GF2012 coefficient, and 97.8025% of the modern ledger. H and He contribute 93.6391% of the signed total excess. Per-ion GF2012 total vs modern free-free (erg cm3/s): H II 1.3700e-23 vs 1.63898149e-23; He III 5.6200e-23 vs 6.81347100e-23. This identifies fully stripped H and He as the principal source of the high-temperature difference in this composition, but GF2012 has no separate process-level continuum export here. Dividing the GF2012 total by the modern free-free prefactor yields a total-equivalent Gaunt factor, not a measured GF2012 Gaunt factor. Do not claim a specific historical continuum formula error. The final NEI and NEI+PIE integrated cooling deficits are mainly oxygen and neon contributions; the final RT deficit is mainly oxygen and hydrogen. Signed differences are relative to the entire matched GF2012 cooling, not individual element ratios. The final CIE agreement hides cancellation, especially carbon (+7.016 percentage points), hydrogen (-3.680) and sulfur (-2.892). All five production final states have complete floor-boundary coverage; across all snapshots 101432 strict and 229386 boundary states are evaluated, with 6134 unevaluated states. The M12.5i.3 cutoff, CIE interpolation, RT heating and wedge precision limitations remain in force. These are partial low-density electron thermal losses, not emitted spectral luminosities or applied capped source energies. No photon conservation or new thermal root is asserted.

```bash
# EVIDENCE must contain the six original artifacts-v0.6.4-m12.5i*.tar.gz files.
EVIDENCE="$PWD"
BENCH="$PWD/../superwind-1d-benchmark"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i6.py \
  --evidence-dir "$EVIDENCE" --benchmark-root "$BENCH" \
  --runs-root "$BENCH/runs" --chianti-root ./chianti \
  --out m12_5i6.json --out-dir m12_5i6-integrated
```

Expected 17/17 integrated-evidence gates. Optional `--no-plots` skips only figure generation. Outputs: JSON acceptance record (observed and expected archive hashes, gates, metrics, verified live-file counts, final element/ion differences, high-temperature diagnostic), final comparison and ionic-difference CSV files, consolidated CIE and PIE coefficient/ratio figures, radial evolution ratios and elemental difference figures in PNG/EPS/PDF. Preserve original archives separately; the expensive historical scientific replays are deferred to M12.5j. M12.5i.6 does not claim to rerun the preceding 111 gates. Full regression and live CHIANTI hash verification remain workstation acceptance steps.


## M12.5i.5 — Matched-state radial cooling and integrated powers (private)

M12.5i.4 accepted on EL8: 14/14 actual-data gates, 61 focused tests and 1078/1078 full regression tests (79.08 s, no skips). Preserve `artifacts-v0.6.4-m12.5i4.tar.gz` verbatim under `qualification/private/m12_5/m12_5i4/workstation_final/`; extracted final-state NPZ arrays remain external rather than duplicated in the source tree.

New APIs: `rt.radial_temperature_selection(snapshot, policy)`, `rt.integrate_radial_power(power, volume, evaluated)`, `rt.historical_radial_cooling(snapshot, historical, config)` and `rt.compare_superwind_cooling(snapshot, gf, historical, config, modern=None)`. The input is the accepted `SuperwindState`; `gf` is the original `GnatFerlandCooling`, `historical` is `superwind_audit.HistoricalCooling`, and optional `modern` is a tuple of the shared low-density warm `RobustChiantiCooling` prepared table, `RecombinationThermalLosses` provider, and `ChiantiContinuumLosses` provider. The example `examples/rt_compare_superwind_cooling.py` shows the complete workflow. No new equilibrium or RT solve is performed. Historical CIE retains the aggregate uniform-log interpolation, fixed historical electrons, all 30 elements and conditional active branch within the float32 floor uncertainty; the historical printed-knot counterfactual only changes that interpolation. Historical NEI already uses printed knots, priority ionic populations and 20 published CIE extras. Stored and reconstructed historical powers are retained on the full domain and on each selected subset; they are not actual applied source-step energies.

For the matched comparison, both prescriptions use the same ten-element ionic populations, abundance per H, and charge-consistent electron density. The GF2012 coefficient is $\Lambda_{\mathrm{GF}}=\sum_{Z,q} A_Z f_{Z,q}\Lambda_{Z,q}$; the partial modern coefficient includes CEL, DI, EA, RR, DR and electron-ion free-free only. Both volumetric powers are $\mathcal{C}=n_en_{\mathrm H}\Lambda$. Do not add GF2012 to the modern ledger. Published ten- and thirty-element CIE columns and the hybrid matched ten plus published extra-element GF2012 are contextual comparisons, not modern PIE contributions. Compare coefficient ratios even if the electron density vanishes; no division by a zero volumetric power. Do not infer CX thermal loss, complete heating or spectral luminosity. Preserve all previously qualified CEL omissions/partial networks, TR thermal-moment omissions, Mao and Sutherland masks.

Two explicit policies: `strict_warm` evaluates the supplied temperature in $10^4\le T\le10^8$ K, and `floor_boundary` also evaluates every floor-ambiguous state within relative $10^{-6}$ of $10^4$ K at exactly $10^4$ K, including ambiguous warm states. Only the evaluation temperature changes; the original hydro state is never mutated. No clipping of other temperatures, cold interpolation, or extrapolation. Unevaluated cell arrays are IEEE NaN, not physical zero. Integrate only evaluated contributions $L_k(<r_{i+1/2})=\sum_{j\le i,\,j\ \mathrm{evaluated}} \mathcal C_{k,j}V_j$, using exact full-sphere shell volumes. The cumulative sum can remain constant through a missing cell; it is only an evaluated-subset sum. Always report cell, volume and mass coverage. Zero of an empty sum does not imply physical zero. The adiabatic model may have hypothetical post-processed cooling while its stored cooling remains disabled. Do not interpret any integrated power as applied energy or emitted spectral luminosity. M12.5i.3 RT heating and CIE interpolation caveats remain in force.

Actual local GF2012 qualification: 15/15 gates, all 115 paired snapshots (235520 radial cell states), strict warm 101432 states, floor boundary 229386 states, 145454 temperature substitutions (largest 0.0087764 K). The 6134 remaining excluded states occur in five intermediate production NEI snapshots (one cell each) and three final smoke snapshots (2043 each); all five final production states have full boundary coverage. Sixteen manufactured regression tests and 77 combined focused tests pass; full regression target 1094. Local independent ionic GF2012 power error 8.0281e-15, historical integrated parity 3.9213e-16, printed-knot direct error 7.1041e-15, cumulative integral error 4.0792e-15. Full CHIANTI curves require workstation qualification, not inferred from historical CIE or PIE population-weighted curves. One shared CEL/DI/EA table uses the accepted 801-node warm base grid plus the exact AGN anchor (802 unique nodes; separately rounded decade subgrid knots are not reinserted); direct RR/DR and Gaunt factors are calculated at the union of both policies' exact temperatures once per snapshot. Do not solve a new ionization balance or rerun expensive historical qualifiers. The full qualifier adds eight gates for atomic inventories, actual source hashes, modern API and integrated contractions, coverage masks and a single exact historical AGN thermal anchor. It does not rerun four earlier milestones.

```bash
export PYTHONPATH="$PWD/src"
BENCH="$PWD/../superwind-1d-benchmark"
RUNS="$BENCH/runs"
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i5.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i5-local.json --out-dir m12_5i5-gf-reference
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 \
  python -u qualification/rt/qualify_m12_5i5.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --chianti-root ./chianti --rate-comparison "$REF" \
  --out m12_5i5.json --out-dir m12_5i5-radial
```

Expected 15/15 local GF2012 gates and 23/23 full radial cooling gates. Use `--no-plots` for rapid numerical qualification without figures; default generates PNG, EPS and PDF. The example has `--final-only` for exploratory final states, not formal all-time qualification. All-time integrated JSON and CSV retain individual process, elemental and ionic budgets (CSV contains total/process columns); final radial CSV for production and smoke, production NPZ arrays with ionic/process powers and masks, cumulative power and coverage plots. The prefix `full_` in radial CSV denotes original full-domain historical diagnostics; `power_` denotes evaluated-subset volumetric powers (erg cm^-3 s^-1), `coefficient_` denotes coefficients (erg cm^3 s^-1), `cumulative_` denotes cumulative evaluated power (erg/s), except explicit coverage columns. IEEE NaN denotes unevaluated radial cells. The separate local numerical-results archive holds generated arrays and figures, not the source ZIP. Keep original HDF5 separate. The reference archive contains the returned M12.5i.4 evidence once, verbatim. Next M12.5i.6 integrated cooling comparison, M12.5j exhaustive freeze and private-tree cleanup, M12.6 photon-conserving radial transfer. Full regression and actual modern data gates are workstation acceptance steps.


## M12.5i.4 — Spherical HDF5 plasma-state reconstruction (private)

M12.5i.3 accepted: 17/17 actual-data gates and 1065 tests passed (79.69 s). Preserve returned evidence verbatim. M12.5i.4 introduces `rt.SuperwindState`, `rt.read_superwind_state(prim_file, uov_file, input_file, abundance_file)` and `rt.reconstruct_superwind_state(snapshot, config, abundance)`. This is a source-specific reader for the audited uniform spherical 1D benchmark, not a generic Athena++ reader. NEI fractions use primitive passive scalars in reversed bound-electron order, checked against normalized UOV fractions; CIE uses archived UOV fractions (not a fresh ionization solve). Retain all 30 original abundances, historical EOS electron density and ten-element ionic charge-balanced electron density separately. Modern `PlasmaState` uses the actual hydro temperature, ten-element abundances and normalized charge-order populations. No clipping or extrapolation. Radial faces are the stored HDF5 faces, full sphere volumes are exact for those faces, input wedge angles use original input precision. Arrays are read-only. `snapshot.select(mask)` returns a nonempty selected `PlasmaState`. `snapshot.integrals(wedge=True)` computes instantaneous mass, ideal-gas thermal energy and kinetic energy, not an applied source budget. Stored RT fields are diagnostics, not a reconstructed spectral radiation field.

The warm mask covers 10000–1e8 K inclusive; cold_range covers 100–10000 K excluding the upper endpoint; outside is its disjoint complement with warm. The cold_exact_node mask additionally requires exact agreement with the previously qualified cold diagnostic nodes (warm has precedence at 10000 K). Cold range membership does not authorize interpolation or extrapolation. Preserve the separate relative 1e-6 historical floor ambiguity band, even for adiabatic states; for historical cooling-enabled statistics only, exclude adiabatic states. No actual cold-node evaluation is performed here. M12.5i.5 must explicitly handle the floor ambiguity rather than silently substitute a temperature.

All 115 snapshot pairs (230 original hashes), 235520 cells, 14/14 targeted gates passed locally. Warm 101432, cold_range 134088, outside 0, cold_exact_node 0, floor_ambiguous 145454 (all models); no atomic database needed. Thirteen new regression tests and 61 combined focused tests pass. Full regression target 1078 tests. All final-state NPZ exports and state inventory are reproducible from external snapshots. Do not duplicate HDF5 in software updates. Preserve M12.5i.3 RT and applied-energy limitations. Do not repeat previous expensive qualifications for this incremental milestone.

```bash
export PYTHONPATH="$PWD/src"
BENCH="$PWD/../superwind-1d-benchmark"
RUNS="$BENCH/runs"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i4.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i4.json --out-dir m12_5i4-states
```

Expected 14/14 gates. Next M12.5i.5 matched-state radial cooling, M12.5i.6 integrated qualification, M12.5j exhaustive freeze and private tree cleanup.


## M12.5i.3 — Historical Athena++ normalization and EOS audit (private)

M12.5i.2 is accepted: 33 focused tests, 11/11 local gates, 26/26 actual-data gates, and 1050/1050 full regression tests (59.05 s, no skips); targeted PIE qualification 817.09 s. The returned evidence is preserved verbatim in `qualification/private/m12_5/m12_5i2/workstation_final/`.

The source-specific reference module `chianti_tools.rt.superwind_audit` and `qualification/rt/qualify_m12_5i3.py` independently reconstruct the original May 20 Athena++ spherical benchmark diagnostics. The source SHA-256 is `ee98f2c6742b4a293188aad94f49a005f3ea2b909afcaa57667def97d34b8816`. Verify the exact benchmark source, atomic tables, fixed stellar SED, run manifests and input hashes. All 115 paired primitive/UOV snapshots (230 HDF5 files, 235520 radial cell states) have passed 17/17 historical audit gates locally. Record SHA-256 of each HDF5 file. Fifteen new manufactured tests and 48/48 combined focused tests pass. Full regression target: 1065 tests. No native rebuild or actual-CHIANTI calculation is required by this qualifier. This is a deliberately narrow, uniform spherical 1D hydrodynamical reference reader; general snapshot ingestion belongs to M12.5i.4.

Use pc, Myr, Msun, with rho unit 6.768109984e-23 g cm^-3, velocity unit 97779.222168 cm s^-1, pressure unit 6.470838545e-13 erg cm^-3. Temperature is T = mu m_p P/(k_B rho). Fixed CIE EOS: mu=0.61 and ne=rho/(1.16 m_p). NEI: reverse primitive scalar bound-electron ordering, normalize by element, sum charge contributions of the ten evolved elements; sum nuclei over all 30 abundance entries. Apply mu=1/[X_H(nuclei/H+ne/H)] and its input bounds. Distinguish fixed EOS electrons from ionic charge-balance electrons. GF2012 CIE interpolates a pre-summed aggregate; NEI interpolates each ionic coefficient on printed nodes and uses published elemental CIE columns for the 20 unevolved elements. Preserve both historical and actual printed-knot aggregate interpolations: historical uniform first log interval produces up to 43.81% local difference in active CIE cells. Reconstructed cooling coefficient maximum error is 7.127e-7; cooling power 6.448e-7; electron density 1.452e-7. Spherical shell volumes use exact radial faces, and wedge volumes use original input angles rather than rounded HDF5 angular coordinates. Full-sphere power is a symmetry extrapolation, not emitted spectral luminosity.

At the strict 1e4 K cooling cutoff, float32 outputs cannot resolve the exact active branch within relative 1e-6. Record this explicit uncertainty mask and verify active coefficients conditionally. No cutoff mismatches outside the band. Final NEI-only diagnostic cooling is 9.980112e42 erg/s; 99.98356% comes from cutoff-ambiguous cells. The original cooling update caps energy loss at 0.1 of available energy above the floor and can repair internal energy. Stored diagnostic cooling does not measure actual applied loss.

**Known historical RT source discrepancy:** `LocalPhotoheatingRateCgs()` applies `RTRadiationFieldFactor()*RTPhotoheatingScale()`, but the NEI branch of `ApplyPhotoheating()` omits both factors before the heating cap (0.01 of internal energy in the benchmark). Original run source and snapshots remain unmodified. At the final RT state the stored attenuated diagnostic integrates to 1.020008e42 erg/s, whereas the unattenuated source request evaluated on the same state is 4.226128e46 erg/s (41432.3 times greater). Neither is a measured applied source-step energy. Historical fixed stellar spectrum quadrature gives 9.233306e41 erg/s over 1–100000 eV and 3.881286e41 erg/s above 13.605693 eV, including endpoint extension above the original spectrum's 136.25 eV upper edge. The stored heating diagnostic is 1.1047 times the configured-band luminosity. These data do not qualify photon or energy conservation. Keep the RT model as a historical plasma/attenuation reference, not a self-consistent heating benchmark. An independently versioned Athena++ correction and rerun are needed before any coupled heating validation; do not overwrite historical evidence. M12.6/v0.6.5 photon-conserving transport is a separate development task (roadmap milestone M12.6).

Run the targeted audit with the separately preserved benchmark and runs directories (NumPy and h5py required). No expensive historical CHIANTI replay:

```bash
export PYTHONPATH="$PWD/src"
BENCH="../superwind-1d-benchmark"
RUNS="$BENCH/runs"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i3.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i3.json --out-dir m12_5i3-audit
python -m pytest -q -o addopts='' tests/test_m12_5i3.py \
  tests/test_m12_5i2.py tests/test_m12_5i1a.py tests/test_m12_5i1.py tests/test_docs_math.py
```

Expected 17/17 audit gates and 48 focused tests. Local evidence is under `qualification/private/m12_5/m12_5i3/local/`. The separate audit-results archive includes per-cell final CSV and integrated time history; do not duplicate large simulation HDF5 files in the software tree. Next: M12.5i.4 (snapshot reconstruction), i.5 (matched radial cooling), i.6 (integrated comparison), j (exhaustive freeze), private-tree cleanup, M12.6 photon-conserving radial RT1D. Full suite on the workstation and documentation rendering remain independent delivery checks.

## M12.5i.2 — Matched-population PIE cooling (private candidate)

M12.5i.1a passed 42 focused tests, 10/10 manufactured gates and 18/18 actual-data replay gates (3676.313 s). The final full regression was reported successful by the user; the returned archive contains an older failed regression log, preserved without alteration. See `qualification/private/m12_5/m12_5i1a/workstation_final/REGRESSION_NOTE.md`. Reserve exhaustive predecessor replays for M12.5j.

`rt.prescribed_pie_field` and `rt.compare_pie_cooling` compare GF2012 and modern partial electron cooling on identical stationary ionic populations, composition and prescribed temperature. Five 41-node curves (10^4–10^8 K, nH=100 cm^-3, superwind ISM abundances): dark without CX, dark with CX, 1 Myr Starburst99 at 10 pc, PG1211+143 at 1000 pc, and PG1211+143 at 1 Mpc with photons below 1 keV removed without renormalization. An additional AGN anchor uses the historical composition and exact archived temperature 22283.507485 K. One shared warm cooling table and 1201-node electron-rate table are prepared for all cases. No thermal root or transport is solved.

GF2012 published CIE columns are contextual references only. The modern ledger contains CEL, DI, EA, RR, DR and free-free; retain missing/partial CEL, total-recombination omissions, Mao fallback and Sutherland boundary masks. Photon absorption is separated into primary electron, Auger electron, ionic potential, known fluorescence and signed relaxation remainder. FS10 heat, secondary ionization, excitation and unresolved energy are separate; Ly-alpha is a subset of excitation. Charge-exchange potential energy is not heat. Compton is excluded. Partial net heating is primary plus Auger heat minus cooling, not a complete thermal balance.

Twelve new tests pass locally; 11/11 local gates use original GF2012, SED, Verner, KM93 and FS10 files with a manufactured electron model. The historical GF2012 AGN power is independently recovered to 8.81e-16 relative error. Full actual-CHIANTI curves and 26 targeted gates require workstation verification. No predecessor qualification is executed by this qualifier. Regression target: 1050 tests. No native rebuild required on a configured workstation.

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
python -m pytest -q tests/test_m12_5i2.py tests/test_docs_math.py
python qualification/rt/qualify_m12_5i2.py --out m12_5i2-local.json
python qualification/rt/qualify_m12_5i2.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5i2.json --out-dir m12_5i2-curves \
    --threads 8 --batch-size 4
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

The example `examples/rt_compare_pie_cooling.py` writes numerical JSON/CSV and PNG/EPS/PDF curves, with progress after each temperature batch. Preserve original evidence and external Athena++ simulation archives. M12.5i.3 proceeds to the Athena++ EOS and cooling normalization audit after acceptance. Cleanup of the private tree remains deferred until M12.5j.


## M12.5i.1a — Cross-platform stationary-population robustness (private candidate)

M12.5i.1 passed 13/13 actual-data CIE comparison gates on CHIANTI 11.0.2 (469.83 s); the warm thermal replay error was 1.577e-15. Preserve the original returned archive and regression/portability transcripts under `qualification/private/m12_5/m12_5i1/workstation_final/`. On EL8 (GLIBC 2.28, Python 3.14.6, NumPy 2.4.6, SciPy 1.18.0, MKL 2025), imported RT and Fortran shared libraries initially required GLIBC 2.29. Local rebuilds resolved those failures; building the optional synthesis backend produced 25/25 synthesis passes. After rebuilding Fortran, the regression was 1018 passed, one failed, nine skipped; the synthesis build addresses those skips. The remaining 996-level manufactured reversible network selected `sparse_jump` and had maximum relative population error 1.5116494833655736e-8, exceeding the unchanged 1e-10 test tolerance.

`rt.stationary_level_populations` now tries `reversible_log` on a unique reachable closed class with at least 128 levels. Aggregate duplicate positive rates, require reciprocal edge structure, propagate relative log populations along a spanning tree, and certify the absolute log detailed-balance mismatch on every edge (<=1e-12). Use extended precision where available and normalize by subtracting the maximum log population. Reject a candidate if any positive population becomes unrepresentable in binary64 or the original event-flux checks fail. No population floor, clipping, rate adjustment or relaxed regression tolerance. Nonreversible networks and small classes retain the existing sparse jump-chain solver and bounded positive-elimination fallback. The certificate is numerical, not proof of exact reversibility. This is a stationary-solver change, not a change to any cooling formula, atomic file, native ABI or equilibrium kernel.

Ten new tests cover the original stiff network, permutations, duplicate edges, nonreversible and inconsistent cycles, one-way rates, transient/unreachable nodes, subnormal rates, small-class behavior and unrepresentable populations. Local manufactured qualification is 10/10, with maximum relative error 2.215363478830196e-16 for the 996-level case. The full actual-data replay (18 gates) reruns M12.5f.2a (28 gates), M12.5g.1 (20), M12.5h (25), M12.5i.1 (13), and compares finite/metastable coefficients, thermal ledgers, masks and six CIE curves to the archived results. Actual CHIANTI and corrected EL8 replay remain pending; the full regression target is 1038 tests. The cooling-curve legend is now opaque for EPS compatibility.

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
python -m pytest -q tests/test_m12_5f2.py tests/test_m12_5f2a.py tests/test_m12_5i1a.py tests/test_m12_5i1.py tests/test_docs_math.py
python qualification/rt/qualify_m12_5i1a.py --out m12_5i1a-local.json
python qualification/rt/qualify_m12_5i1a.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5i1a.json --replay-dir m12_5i1a-replay
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

No native rebuild is required for this Python-only overlay on the workstation whose native libraries have already been rebuilt. Portable overlays exclude shared libraries and objects. Keep all earlier evidence and original inputs; no private-tree cleanup until M12.5j.


## M12.5i.1 — Same-population warm CIE cooling curves (private candidate)

M12.5h accepted: 1022 tests, 25/25 full gates, 130 focused tests and 9/9 local gates. The original workstation evidence is archived unchanged. M12.5i.1 adds `rt.compare_cooling`, `rt.read_superwind_abundance` and `rt.superwind_cie_fractions`. Compare GF2012 and the partial modern CEL/DI/EA/RR/DR/free-free coefficient per electron and H nucleus on the identical packed charge fractions and composition. Published GF2012 CIE columns for ten or thirty elements are separate references; the mixed ten-stage-network plus published extra-element reference is also explicitly distinguished. The archived superwind CIE tables are interpolated linearly in log temperature, reversing bound-electron order to charge order. No extrapolation. The modern CIE population option uses the accepted full split-24 rate provider and total-recombination replacement. The modern ledger remains low-density, TR moments omitted, Mao with derivative fallback and Sutherland clipping recorded; no CX heat, no new thermal roots. The 81-node 1e4–1e8 K comparison uses ISM, GASS10 and Gnat compositions. Local reference-only results and manufactured tests do not qualify the actual modern curves. The example `examples/rt_compare_cooling_curves.py` writes CSV, JSON, PNG, EPS and PDF. Full workstation qualifier `qualification/rt/qualify_m12_5i1.py` requires the original CHIANTI database. Athena++ snapshot replay and cold curves are deferred. Preserve the simulation archive separately and clean the private tree only after M12.5j.

## M12.5h — Opt-in low-temperature atomic cooling diagnostics (private candidate)

M12.5g.1 is accepted: 1011 regression passes (38.82 s), 119 focused passes (13.46 s), 8/8 local and 20/20 integrated gates (191.95 s), all 3686 RR/DR reference rows. Mg XII type-1 DR at 20000 K caused the old fixed-step scaled discrepancy 2.560725704301162e-4; corrected discrepancy is zero at binary64 output precision. The worst corrected discrepancy is 1.4104720575656123e-11 (Si XIV DR). All archived thermal powers replay exactly. Preserve both M12.5g and M12.5g.1 evidence.

The cold diagnostic extends numerical evaluation to 100–10000 K without asserting physical low-temperature fit validity. `ColdAtomicCooling` prepares the existing bound-network selection at the warm boundary and evaluates direct cold nodes, with per-node missing/partial CEL masks, SCUPS endpoint-continuation record counts, and explicit errors. The independent direct 10000 K boundary replay must agree within 1e-10 before copying the exact warm coefficients. No interpolation across cold nodes or omissions. A cold metastable failure masks that node only. DI/EA use the accepted split-24 threshold approximation. Existing warm thermal and continuum APIs retain their default 10000–1e8 K range; `temperature_scope="cold_diagnostic"` explicitly permits 100–1e8 K numerical evaluation. Formulas and default choices are unchanged. No GF2012 extrapolation, neutral-particle excitation, molecular or dust cooling, or modern thermal root is added.

```python
from chianti_tools import rt

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
provider = rt.ColdAtomicCooling("./chianti")
nodes = provider.prepare_nodes(
    layout, rt.COLD_NODES, missing="partial",
    exclude_inverted_radiative=True, generalized_metastable=True,
)
rec = rt.RecombinationThermalLosses("./chianti")
cont = rt.ChiantiContinuumLosses("./chianti")
# state: PlasmaState with all cells at one exact prepared cold temperature.
result = rt.cold_thermal_losses(
    state, nodes, rec, cont, missing="partial",
    mao_unavailable="derivative", gaunt_outside="clip",
)
print(result.rates.electron_cooling)  # erg cm^-3 s^-1
print(result.rates.baseline.missing_cel)  # shape (cells, packed stages)
print(result.rates.recombination.missing_moment)
print(result.mao_used, result.gaunt_outside, result.scups_outside)
print(result.fit_validity_unverified)
```

Mao selection respects the existing declared Z-scaled temperature range; the derivative fallback remains a fitted-rate approximation. Sutherland bounds are strict by default; clipping is explicit and masked. At 100 K, 83/102 charged stages are outside the Gaunt table and only 3/102 are in the Mao fit range (before TR omissions). At 10000 K the counts are 1/102 and 74/102. All six TR overrides remain unresolved for thermal moments. CX is a signed ground-state potential-energy ledger, not automatically heat. Pass `cx=rt.ChargeExchangeFits("atomic/cx/CHXDAT.txt"), ip=rt.IonizationPotentials("./chianti"), cx_outside="zero", cx_invalid="zero"` explicitly for the CX diagnostic. The `zero` policies mask disabled reactions. Cold states at different temperatures must be evaluated separately so a bad fit cannot hide another node. The base low-density electron cooling is distinct from finite-density line diagnostics. 

Actual-data qualification targets: complete ten-node ledger and masks, 99/102 represented and 43 partial warm boundary, independent ground and metastable reference records (344 and 52 attempted at 100, 300, 1000, 10000 K), 1940 RR/DR comparisons against the 70-digit reference, 10 priority infrared transition energy-gap matches within 3% (upper energy <=3000 K relative to ground), 30 finite-density comparisons at ne=1 cm^-3, dark log-recurrence CIE and prescribed mixed states, four hard-filtered AGN replays and four fixed-temperature stellar states. Energy-gap matches are candidates, not spectroscopic reidentifications. Unresolved cold metastable cases are recorded as omitted, not counted as successful comparisons. All source inventories and warm results remain explicit. Local: 11 new tests, 130 focused passes in 17.84 s, 9/9 local gates. Full actual-data target 25/25 and 1022 regression passes; pending. Manufactured full-path run completed all 25 gates, 17 passed and 8 failed due to the artificial model/actual-data targets; no real atomic or irradiated-state conclusion follows. No changes to the native ABI, equilibrium solver, or old CEL/DI/EA kernels.

```bash
python -m pytest -q tests/test_m12_5h.py
python qualification/rt/qualify_m12_5h.py --out m12_5h-local.json
python qualification/rt/qualify_m12_5h.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5h.json
```

Return the full JSON and logs even when gates fail. GF2012 remains the accepted thermal-root reference. M12.5i will compare modern cooling with independent references before the integrated freeze.

## M12.5g.1 — Recombination thermal-moment reference closure (private candidate)

The M12.5g workstation returned 1004 regression passes (39.79 s), 112 focused passes (13.66 s), 8/8 local and 19/20 integrated gates (195.35 s). Only `derivative_moments` failed, at 2.560725704301162e-4 against 1e-6. The archived actual thermal powers and original failed qualification are preserved. The production thermal and continuum kernels are unchanged. The original fixed-step (h=1e-4) derivative is retained for diagnostic replay; the new reference evaluates the raw RR/DR fit in 70-digit Decimal arithmetic and compares five-point derivatives at h=1e-8 and 5e-9. Independent DR resonance sums, independent rate evaluations, reference convergence and all 194 fit/3686 temperature cases are required. Per-ion/process/fit/temperature localization and a binary64 step sweep are recorded. The 1e-6 scaled moment tolerance and 1e-300 scale guard are unchanged; convergence and resonance sum errors must be below 1e-8, and rate error below 1e-8 with a 1e-280 rate guard. Parsing shares the qualified raw fit reader; numerical evaluation is independent. A manufactured DR resonance at E/T=600 reproduces a 2.55e-4 old-reference discrepancy, not proof of the actual failing ion. The high-precision reference agrees with production at binary64 output precision. The full qualifier additionally requires all 74 per-ion Mao records to exactly match the central parameters and replays all archived process powers within 1e-10. Seven new regression tests; 119 combined focused tests passed in 21.00 s; 8/8 actual-continuum gates. Expected full regression 1011. Actual full-data reference closure remains pending. GF2012 stays separate and accepted; no new thermal root or low-temperature extrapolation. M12.5h follows successful actual-data qualification.

Run `python qualification/rt/qualify_m12_5g1_recombination.py --chianti-root ./chianti --out m12_5g1-recombination.json` before `python qualification/rt/qualify_m12_5g1.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_5g1.json`. The original qualifier remains available for reproduction. Local mode: `python qualification/rt/qualify_m12_5g1.py --out m12_5g1-local.json`.


## M12.5g — Modern thermal-loss ledger (private workstation candidate)

M12.5f.2a accepted: 989 regression tests, 28/28 integrated gates, 7/7 targeted Fe XX gates. Preserve returned evidence. M12.5g adds opt-in RR and DR kinetic-energy moments, central Mao RR factors with explicit derivative fallback, Sutherland and Itoh integrated free-free factors with explicit boundary masks, and a signed CX ground-state potential-energy ledger. Total recombination overrides are explicitly omitted or diagnosed; no binding-energy double counting or additive GF2012 cooling. The accepted CEL/DI/EA kernels and scientific defaults remain unchanged. Actual continuum local qualification: 8/8; 15 new tests passed. Full 20-gate actual-data qualification and cumulative 1004-test regression remain pending. S X, S XIV and Fe I remain omitted. No modern thermal root or spectral continuum synthesis is claimed.

Run `python qualification/rt/qualify_m12_5g.py --out m12_5g-local.json` for local qualification, then `python qualification/rt/qualify_m12_5g.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_5g.json` for full qualification. Run `python -m pytest -q tests/test_m12_5g.py` and the full regression. Return JSON and logs even on failure.



## v0.6.4 — M12.5f.2a — Independent stationary reference closure (private candidate)

M12.5f.2 workstation returned 984 regression passes, 26/28 gates, 99/102 represented bound stages and 13 recovered metastable models. All 59 production calculations completed, but the independent Fe XX reference failed during positive state reduction (359 retained levels; original 375). The original reference already selected the unique reachable closed class. The exact Fe XX graph is not yet available locally. A manufactured network demonstrates that an intermediate positive effective rate can underflow to zero during linear GTH reduction. The new independent reference preserves row-oriented class selection, retains the linear reference where valid, and retries in log space using logaddexp and logsumexp, preserving absent edges as negative infinity. It reconstructs exact zeros for transient/unreachable states, validates original event fluxes, and rejects ambiguous recurrent classes. No production kernel, atomic input, or numerical tolerance is changed. Targeted Fe XX replay records graph indices and original level IDs, original-reference outcome, both population vectors and cooling coefficients; full replay retains all 28 gates and requires the same 59 finite-density cases, 39 metastable comparisons and 99 represented stages. Five new tests, 97 focused passes, 10/10 local gates. Actual Fe XX closure and 989-test full regression pending. S X, S XIV and Fe I remain omitted; GF2012 stays the separate thermal reference.


## v0.6.4 — M12.5f.2 robust stationary populations and metastable cooling (private candidate)

- Preserve both M12.5f.1 workstation experiments verbatim: 968 passes, 18/20 standard gates (80 stages), 19/20 exclusion gates (86 stages), and all 14 remaining finite-density failures. Add departure-rate jump-chain solver, unique reachable closed-class selection, strict global/local flux validation, and a bounded positive state-elimination fallback. Add first-order radiative cascade absorption and reduced metastable collision networks, separate opt-in recovery provider and direct finite-density API. Keep prior represented CEL and DI/EA coefficients and all original atomic records unchanged. Audit degenerate S X and duplicate S XIV SCUPS blocks without repair; Fe I remains missing. Sixteen new regression tests and ten restricted qualification gates; 28 actual-data gates pending. No full modern thermal root or complete CEL physics claim.

## v0.6.4 — M12.5f.1 bound-network compatibility (private candidate)

- Preserve M12.5f workstation evidence (958 passes, 20/20 restricted gates, 23/102 represented CEL stages). Add opt-in `CompatibleChiantiCooling`, table and rates, modern fixed-width ELVLC reader, negative-index record handling, energy-map audit, collision reorientation, bound extraction, separate partial-network mask, explicit radiative-exclusion option, and SCUPS rejection diagnostics. Preserve previous accepted coefficients and all DI/EA exactly; original source and GF2012 algorithms unchanged. Ten regression tests and seven local synthetic gates; actual recovery counts and 20 full gates pending. No complete CEL or modern thermal equilibrium claim.

## v0.6.4 — M12.5f restricted modern CHIANTI cooling (private candidate)

- Accept M12.5e workstation evidence (945 passes, 53 focused, 19/19 gates). Preserve the original archive. Add opt-in `ChiantiCooling`, `ChiantiCoolingTable`, `ChiantiCoolingRates`, and cooling source inventory; independent BT1–6 descaling, ground-state electron excitation, sparse fixed-density CR levels, two-photon excitation loss, separate DI/EA ground-threshold cooling, packed per-process contraction, exact node recovery, strict bounds and source provenance. Explicit partial CEL policy preserves missing-stage reasons, not physical zero; autoionizing/above-threshold and unsupported level models are omitted only on explicit request. DI/EA use the accepted M12.4f rate prescription. GF2012 and previous thermal solver remain unchanged. 13 new tests and 8/8 local synthetic qualification gates; full actual-data mode pending. No full modern thermal equilibrium, proton excitation, RR/DR, free-free or CX energy closure.

## v0.6.4 — M12.5e finite thermal scans (private candidate)

- Accept M12.5d workstation evidence (935 passes, 19/19 gates). Add finite logarithmic scan, detected sign-bracket refinement, exact sampled zeros, candidate tangencies, failed-interval retention and two-step isochoric stability slopes. Ten tests, 10/10 local analytic/actual Compton gates; 19 full-workstation gates prepared, expected 945 tests. No change to inherited computational kernels. Isobaric stability and verified off-grid tangential roots remain deferred.

## v0.6.4 — M12.5d initial coupled thermal root (private candidate)

- Accept M12.5c workstation evidence (926 passes in 26.41 s, 34 focused, 21/21 full gates); preserve the original archive and extracted files. Add a separate single-cell isochoric `ThermalTrial`, `ThermalEquilibriumResult` and `solve_thermal_equilibrium` API. Re-solve coupled ionization at each logarithmic bisection trial with strict GF2012 bounds, explicit FS10 Auger and Compton, and normalized thermal residual at most 1e-6. No narrow-bracket-only success or fabricated temperature on failure; distinguish missing brackets, degenerate powers, failed evaluation, residual and iteration limits. Nine new tests, including a manufactured root through the actual coupled API; 7/7 restricted local gates, including the actual XSTAR AGN Compton-only root against independent scalar/adaptive Brent integration. Full workstation mode adds 12 gates (19 total); expected full regression 935. No change to previous numerical kernels, data, ABI or defaults. Multiple-root/stability, complete thermal physics, cold cooling and transport remain future work.

## v0.6.4 — M12.5c Thomson and XSTAR Compton exchange (private candidate)

- Accept M12.5b workstation evidence (915 passes in 25.56 s, 23 focused, 19/19 full gates). Preserve original returned archive and files. Add signed XSTAR log-bilinear kernel, analytical Thomson backend, explicit angular spectral energy weights, log-energy Gauss-Legendre SED quadrature, group-mean approximation, explicit strict/clipped boundary policies and spectral coverage diagnostics. Add optional Compton thermal wrapper; existing equilibrium/cooling/heating kernels, native ABI, defaults and original atomic data unchanged. Qualify against independent scalar/adaptive integration, original nodes, Thomson and cold Klein-Nishina limits, original superwind net on identical trapezoid nodes, grouped convergence, density and batch scaling. Local 19/19 actual-table archived-state gates and 11 new synthetic tests; 34 focused/docs passes; full workstation mode adds predecessor replay and new coupled-wrapper solve (21 gates), expected regression 926. No external XSTAR executable parity, complete thermal roots, low-temperature cooling or transport asserted. Original coheat.dat remains private.

## v0.6.4 — M12.5b fixed-temperature thermal diagnostics (private candidate)

- Accept M12.5a workstation evidence: 907 passed in 26.39 s, 17/17 gates, 15 focused tests. Add `ThermalDiagnostics` and `fixed_temperature_diagnostics`, primary/Auger heat, GF2012 cooling, partial net power, ideal monatomic energy and instantaneous times. Preserve all existing scientific kernels and defaults. Eight new tests; 23 combined focused/docs checks and 4/4 archived-state gates pass. Full workstation qualifier has 19 gates; expected regression 915. Full local regression interrupted; no full-suite pass asserted. No Compton or thermal roots.

## v0.6.4 — M12.5a ion-by-ion cooling foundation (private candidate)

- Preserve accepted v0.6.3 M12.4i.8 and final workstation replay (897 passes in 25.75 s, 9 separate freeze/docs tests, 25/25 integrated gates). Add original GF2012 30 elemental files plus metadata and XSTAR coheat table with source hashes; exclude external data from public distributions. Add `rt.GnatFerlandCooling`, `IonCoolingTable`, `IonCoolingRates`, `inventory_thermal_data`, exact-node log-log interpolation, explicit strict/historical continuation, CIE diagnostic column, self-consistent charge sum from supplied fractions, per-ion/element/total cooling and independent all-element qualification. Ten new regression tests and 17 actual-data gates pass locally. Full local regression: 879 passed, 28 skipped, 10 existing tarfile warnings in 36.16 s; expected full workstation 907 tests. Both native language builds and 100-page LaTeX guide build pass. Source distribution audited: 623 files, no new external numeric data or private evidence. No change to existing equilibrium algorithms or native ABI. Compton inventory only, not a physical kernel; no net thermal balance, low-temperature extension or transport.

## v0.6.3 — M12.4 combined equilibrium numerical freeze

- M12.4i.8: accept the M12.4i.7 workstation results (897 passed in 25.50 s; 143 focused in 5.23 s; 25/25 gates in 110.02 s). Archive returned evidence verbatim and record the reconstructed scientific source inventory, explicit qualified rate and deposition profile, freeze verifier and private/public boundaries. No change to runtime source, native ABI, atomic inputs, historical rate/solver defaults or version. This is a scoped fixed-temperature ten-element numerical freeze; publication, external physical validation, complete atomic coverage, transport and M12.5 thermal balance remain separate.

- Accept M12.4i.6 workstation qualification: 893 passed in 24.19 s, 139 focused in 3.72 s, 22/22 full-workstation gates, 2605 matching CHIANTI rate files. Preserve all eight returned files and original archive. M12.4i.7 adds a private integrated fixed-temperature qualifier: 41 no-CX CIE recurrence states, 13 coupled dark/stellar/AGN/hard states, independent dense stationarity and charge/element checks, raw V95 absorbed-energy and fluorescence contractions, Auger-event and electron/photon-ledger conservation, native/reduced overlap, thread and single-cell/batch parity, factor-ten density/radiation scaling, accepted-case replay and 2048/4096 coupled photon-grid convergence. Twenty-five proposed workstation gates; no rate, solver, default, native ABI or atomic source changes. Four new synthetic tests; 143 expected focused and 897 expected full workstation tests. Local 148 combined focused/docs checks pass. Two local full runs interrupted; the later run recorded 809 passes and 28 skips, remaining 60 tests passed separately (869 unique passes, 28 skips). Full raw CHIANTI unavailable locally; integrated actual-data qualification remains pending. No freeze, thermal solution, transport or external physical validation asserted.

- Accept M12.4i.5 workstation qualification (882 passed in 23.71 s, 128 focused passes in 3.46 s, 16/16 gates, 2605/2605 matching CHIANTI rate inventory). Preserve returned raw JSON/logs and original archive verbatim. M12.4i.6 adds `FluorescenceLineKernels`, `FluorescenceLineRates` and `FluorescenceSpectrum`: original KM93 line/charge identities, V95 vacancy contractions, intrinsic photon and energy emissivities, eV/keV/vacuum-wavelength conversion, strict/partial coverage and separate missing absorption events, conservative energy bins with explicit photon/energy losses, source provenance and bounded array guards. Same native ABI, scientific defaults, atomic source bytes and relaxation energy ledger; no line profiles, transport, net heat or complete physical cascade. Eleven new synthetic tests. Restricted actual-data local audit 15/15 gates covers all 11732 original rows for H–Zn, 1496 rows for the ten priority elements and four supplied-state radiation fields; complete raw CHIANTI/relaxation/coupled tests are separately required on workstation (22 gates expected). Final local full regression 865 passed/28 skipped in 27.07 s, ten existing tarfile warnings; 139 focused passed in 5.13 s; expected full workstation count 893. Standalone supplied-state example and output files verified; full equilibrium example awaits the raw database. No public candidate generated.

- Accept M12.4i.4 workstation evidence (874 passes in 21.71 s, 11/11 gates). M12.4i.5 adds opt-in `FS10AugerKernels`, per-vacancy mean-electron deposition at the existing FS10 ionization nodes, combined self-consistent primary/Auger feedback, separate final-state partitions and signed relaxation ledger. Preserve all rejected event/binding budgets, original charge branches, native kernels and defaults. Eight new tests; 128 combined focused passes, 16/16 actual-data gates, full local regression 854 passed/28 skipped (63.18 s). Standalone example passes. Expected workstation count 882.

- Accept M12.4i.3 workstation evidence (862 passes, 21.68 s, 13/13 gates). M12.4i.4 adds explicit tabulated, KM93-corrected and mixed-source energy-balance mean Auger-energy prescriptions. Preserve signed candidate and residual energies, reject incomplete, negative, over-budget or multiplicity-inconsistent components, and expose partial accepted kinetic power with rejected event/binding budgets. No heating, deposition, native or default changes. Twelve new tests; 120 focused passes and 11/11 actual-data gates across priority and H–Zn layouts.

- Accept M12.4i.2 workstation evidence (849 passes in 21.57 s, 9/9 gates). M12.4i.3 adds `IonizationPotentials`, `VacancyEnergy`, `RelaxationEnergyKernels` and `RelaxationEnergyRates`: CHIANTI 11.0.2 wavenumber conversion, exact charge-branch ionic-energy kernel, consistently weighted known KM93 fluorescence, explicit missing-data masks and union, and signed remaining-energy diagnostics. Reuse existing native volumetric contractions and optional radiation energy moment; no Auger kinetic prescription or equilibrium changes. Thirteen new tests, 108 combined focused passes, 13/13 actual-data gates; kernel audit covers all 495 H–Zn stages. Preserve 69 negative complete-component remainders in full H–Zn audit, including 10 among priority elements. Original atomic files unchanged. Split local regression covers 862 unique tests (834 passed, 28 skipped); the original full invocation was interrupted after 661 reported cases, and both remaining groups passed.

- Accept M12.4i.1 workstation evidence (834 passed in 22.44 s, 7/7 gates). M12.4i.2 adds immutable `FluorescenceRecord` and `FluorescenceYields` for KM93 CDS table3, exact fixed-width fields, original decimal yields, emission charge and vacancy photon/energy aggregates. Preserve all 11732 records and 1440 vacancies; 1055 shared with table2, 385 table3-only, 35 table2-only. Missing aggregate keys raise; no normalization, no native or energy-deposition changes. Fifteen new tests, 95 focused passes, nine actual-data gates.

- Accept M12.4h workstation qualification (826 tests, 19/19 gates). M12.4i.1: retain immutable KM93 table2 threshold, mean total Auger energy and signed epsilon metadata per original subshell via `AugerRecord` and `AugerProbabilities.records`. Preserve normalized `rows` and branching exactly. Expose unclipped equation (7) diagnostic (29 negative corrected records; no physical use). Add eight tests and seven metadata/provenance gates; 80 combined focused tests pass. Native C++/Fortran builds pass; full regression interrupted at approximately 35% without a reported failure. Preserve original CDS ReadMe and table3 privately for i.2, not yet parsed. No native, heating, deposition or production-default changes.

- M12.4h local qualification completed: 19/19 actual-data numerical gates; 1003 C-reference points (max scaled absolute error 4.0562e-7); 143682 dense deposition evaluations; 2048-base-group primary moment convergence 6.6871e-6 versus 4096 base groups; coupled stellar/AGN/hard/dark tests and standalone example passed. Complete split regression covers 826 unique tests (798 passed, 28 expected skips); one historical CEL test required the earlier default-root setup. Restore frozen atomic/README.md byte-for-byte; retain dedicated cx/sec READMEs and original data under atomic/sec. Keep external data private pending redistribution permission. Workstation qualification and physical limitations remain outstanding.

- Accept M12.4g workstation evidence (815 tests, 19/19 gates). M12.4h: preserve original Furlanetto & Stoever (2010) data in private `atomic/sec/`; add energy-dependent H I, He I, He II, heat, excitation and Ly-alpha deposition, explicit boundary policies, conservative target correction and coupled feedback. Keep original C interpolation diagnostic separate from physical printed-grid interpolation. Add bounded group-moment kernels, source manifest, qualifier and 11 synthetic regression tests. No native kernel or default changes. Full physical cascade, Auger energy and external validation remain pending.

- Accept M12.4f workstation qualification (801 tests, 14/14 gates, full 2605-file provenance). M12.4g: validate actual CHXDAT sections and fit boundaries; distinguish outside-range and invalid-fit policies, identify two negative fits, preserve strict defaults. Add shell-resolved primary electron band kernels using both radiation moments, explicit high-energy or supplied deposition models, target-availability correction, self-consistent secondary feedback, independent stationarity and energy ledgers, Auger coverage audit. Add opt-in reduced H/He nonlinear root for stiff CX, with no automatic fallback or floors. Keep native and M11/M12.3 kernels unchanged. Add 14 focused tests and external-data qualifier. Full low-energy cascade and Auger energy remain unresolved; no production defaults changed.
- M12.4g local qualification: 19/19 numerical gates; 787 passed/28 skipped, 61 focused tests. Preserve initial native dark-CX failure and three stiff native failures. Explicit reduced solver converges on these test states, with independent residual and energy closure. Actual CHXDAT rates with explicit invalid/outside-zero policies; no claim of complete physical data coverage. Low-energy deposition archive and Auger energy remain unresolved.

- Accept M12.4e workstation evidence (792 tests in 20.69 s, 17/17 gates). Correct the no-TR global-PCHIP case label in the M12.4e qualifier and rerun all 17 gates. Preserve prior workstation evidence unchanged.
- M12.4f: add optional threshold/knot-resolved split Gauss–Legendre Maxwellian integration (24 nodes per interval recommended; retain legacy Laguerre default), bounded temperature blocks, and explicit nonrelativistic investigation-window guard. TR out-of-range remains an error; numerical 1e9 K TR and 1e10 K RR+DR-only stress checks are not physical validity certifications. Add `ElectronRateTable.iter_balance()` for bounded cell lookup. No native kernel changes.
- Actual-data numerical convergence: 14/14 gates; split 24 versus 48 maximum rate difference 2.14e-14 above 1e-80 cm3/s and independent adaptive comparisons pass. Test 0.10/0.05/0.02/0.01/0.005 dex on 2401 independently evaluated temperatures, same native CIE/PIE model. Only 0.005 dex passes both strict rate and fraction gates (0.28032% maximum rate error, 1.162e-4 maximum fraction L1). 47 focused tests pass; full local regression 773 passed, 28 skipped, 10 existing tarfile warnings in 36.83 s. Record 57 effectively neutral reference cells excluded from native relative charge testing; no change to the solver or artificial electron seed. Further relativistic, fit-validity, full-element, CX and coupled-secondary validation remains pending. Keep existing defaults pending final M12.4 qualification.

- M12.4e: add bounded log-log TR replacement, retain separate RR/DR arrays, route radiation/Auger wrappers through effective recombination, add localized nonnegative DI repair and bounded scaled tail. Six TR files and 301,056 dense DI evaluations tested on actual priority-element data; 17/17 gates passed. Fe maximum CIE L1 improves 0.81006 to 0.01150. Keep reference and existing defaults; 38 focused tests pass, full regression interrupted.

- Actual CHIANTI 11.0.2 priority-element subset validation: all 373 rate-file hashes and 332 consumed-file hashes match the full workstation manifest. Handle bibliography preceding the DR terminator, inconsistent DI header/record knot counts, and scaled-energy extrapolation with explicit diagnostics. Add full-knot and ChiantiPy-compatibility fit policies; retain physical clipping and diagnostic signed DI policies. Reference-compatible DI+EA parity 1.6622e-4, RR 6.712e-15, DR 4.607e-16 (5/5 subset gates). Full-knot nonnegative candidate retains failed 1% ionization gate. Both models compared in CIE/PIE with unchanged native solver. Support legacy RR gaps using directly evaluated CHIANTI RR without runtime ChiantiPy; not a wholly independent supplement. Add three parser/fit regression tests. Independent modern DR/RR collection, trparams/advanced-model audit, broader T qualification, CX and secondary feedback remain pending.

- Candidate follow-up: record 776-test workstation pass and 6/6 supplied-rate gates; raw DI parity failed on negative spline evaluation. Add explicit nonnegative, signed-reference and strict DI policies with integrated-correction diagnostics; retain 1% parity gate. Add legacy provider adapter, exact coverage and explicitly sourced RR supplement, CIE/PIE provider comparison and prepared-table timings. Independent supplements and actual raw-data parity remain pending.

- Accept final M12.3 workstation evidence: 754 tests, 20 spectral gates, full CHIANTI 11.0.2 and 296 evaluated rate transitions.
- Add additive native fixed-temperature charge-neutral equilibrium with log-domain recurrence, upward jumps and supplied two-body charge exchange. Preserve M11 and spectral kernels.
- Add bounded reference rate tables and provisional independent ground-state CHIANTI raw-fit readers; external parity remains pending.
- Add explicit subshell Auger branching, external CHXDAT reader, opt-in high-energy secondary energy diagnostic and supplied secondary frequencies. Missing shell coverage and fully coupled secondary feedback are not qualified.
- Add analytical and dense-matrix tests, examples and separate external raw-fit qualification.

## v0.6.2 — M12.3 native opacity and spectral rates (candidate)

- Pin default downloads and updates to qualified CHIANTI 11.0.2; retain explicit dynamic latest discovery. Preserve full atomic tree without cleaning prompts by default. Repair six historical abundance-cleanup fixtures to supply matching offline Zenodo metadata, without weakening archive verification.

- M12.3 maintenance: migrate CHIANTI downloads to all 20 version-pinned Zenodo records; preserve legacy version aliases, validate archive size and checksum before installation, and retain rate files. Latest now resolves the Zenodo concept record dynamically, without caching; explicit versions and major aliases remain pinned. Offline metadata and install tests added.

- Accept M12.2 final workstation evidence (692 passed, 18/18 SED gates, 28 focused tests); preserve normalized PG 1211+143 input and hashes privately. Retain Python >=3.10 and legacy ABI 1.
- Add independent native C++17 Verner 1995 subshell and 1996 outer-shell cross-section kernels, hybrid and subshell-only modes, H–Zn coverage, explicit atomic edge insertion, 100 keV validity cap and strict missing-stage checks. Preserve physical inner-shell jumps, especially Si IV at 146.6 eV. No new third-party atomic datasets or precomputed source-dependent rates.
- Add reusable source-independent spectral arrays, cell/group bound-free opacity, per-ion absorption and primary photoelectron excess, and fused volumetric budgets. Optional local group energy moment improves near-threshold energy estimates; photon-only mode remains backward compatible. No Auger, secondary electron partition, net heat, equilibrium or transport yet. Add native symbols and static/shared build examples; no default PyPI binary expansion.
- Fix CHIANTI cleanup to retain ionization/recombination files and ionization potentials. Add checksum inventory and safe same-version dry-run/restore. Original M11 manifest retained; record exact maintenance digest for io.py only, with AST outside cleanup unchanged. Provide optional external ChiantiPy rate diagnostic, not locally qualified; do not replace missing coefficients with zero.
- Add numerical convergence qualifier with 75,330 point comparisons, 512-cell matrix checks and five actual SEDs against resolved quadrature, 20/20 local gates. Initial midpoint-only primary-excess failure retained; moment path resolves the error without relaxing tolerances. Update guides, examples and API reference. Full local regression: 688 passed/28 skipped (31.74 s); 24 new M12.3 tests. Full actual CHIANTI rate coverage and independent physics validation remain outstanding.

## v0.6.1 — M12.2 SEDs and radiation sources (candidate)

- Candidate update: add counted relative SED shape readers, explicit 1–1000 Ryd luminosity normalization and CLI options; report band and bolometric luminosities separately. Preserve existing absolute-reader behavior.

- Accept M12.1 native interface workstation evidence (35 focused tests, 664 full regression); retain unresolved modern CHIANTI rate inventory and redistribution issues for later milestones.
- Add canonical SED, Starburst99 history, five explicit ASCII formats, finite-band blackbody and power laws, normalization and exact piecewise spectral integrals. Preserve absolute luminosity and file hashes; no silent extrapolation.
- Add custom/logarithmic threshold-aware energy groups conserving photon and energy luminosity, isotropic point source geometry and optically thin U/xi. No transport, attenuation, atomic kernels or PIE solve yet.
- Add synthetic tests, private real-spectrum qualification, public example and synchronized guides. Preserve M11 physics and native ABI 1; retain Python >=3.10.

- Local M12.2 qualification: 26 focused tests, 17/17 real-spectrum gates, 660 passed/28 skipped full native-enabled regression; maximum group conservation error 8.88e-16. Starburst99 quanta1 discrepancies recorded, not treated as exact equality.

## v0.6.0 — M12.1 atomic and native source audit (candidate)

- Freeze the corrected v0.5.10 public/private source identities and preserve the accepted M11 scientific references. Record the successful v0.5.10 PyPI release and final cross-platform run as maintainer-confirmed; keep Python >=3.10 and existing qualification targets.
- Add the independent `chianti_tools.rt` interface and opt-in C++17/OpenMP `libctrt` ABI 1 (shared and static targets), strict charge indexing, supplied plasma/radiation arrays, layout and cell-state validation, and native electron-density contribution. No solver, transport or thermal equilibrium yet; no changes to original CIE, PIE diagnostics or M11 synthesis kernels.
- Add explicit atomic-data audit with SHA-256, exact-fit coverage, missing RR/DR flags, sample rate values and Verner fit-boundary comparison. Optional full CHIANTI-tree file inventory and legacy-fit CIE/table diagnostic. Audit 465 adjacent transitions: 59 collisional gaps, 171 exact RR gaps, 280 subshell-only PI transitions; 20 exact RR gaps among ten priority elements. No missing-fit substitution or new third-party atomic data.
- Audit legacy RT/atomic/superwind references privately, verify all seven overlapping rate files match, and check ten binned/ASCII photoionization/heating pairs. Preserve latest fifteen-milestone roadmap; post-processing precedes independent native Athena integration. Defer actual full CHIANTI rate-source qualification until external data are available.
- Add `qualification/rt/audit_m12_1.py`, frozen science manifest, native examples, synchronized README/Markdown/Sphinx/LaTeX docs and 35 focused regression tests. Local serial and OpenMP tests passed; full local 636 passed, 28 skipped, six historical tarfile warnings. No new PIE/RT scientific or cross-platform binary acceptance claimed.

## v0.5.10 — M11.11 BlackHoleWeather scientific validation (accepted)

- Archive the accepted M11.10 workstation evidence: all 56 gates, 605 passed/8 skipped, zero failures; retain original archives and pinned M11.8/M11.10 numerical references. Preserve M10 and M11.1–M11.10 scope and evidence.
- Add `qualify_blackholeweather_science.py`: fresh raw snapshot CIE replay against native leaf identities, statuses, model temperatures, cell-level calculated powers, maps and atomic-file hashes; independent aperture integrals and [O III] branching ratio from the matched radiative rates. No changes to accepted atomic, plasma, cache, or native deposition algorithms.
- Qualify nested spatial maps (128²/256²/512²), nested [O III] thermal PPV spatial grids, velocity channels (50/100/200), nested finite windows (±500/1000/2000 km/s), matched x/y/z orientations and 100/20/2/0.2 kpc apertures. Independent Gaussian-truncated continuous moments, half-bin quantization bounds, separate spectral/spatial loss and Gaussian PSF/LSF checks. Distinguish numerical bin consistency from hydrodynamic convergence.
- Add explicit optional `write_fits(..., provenance=...)` and `read_fits_provenance()` for PPV/observation products: strict UTF-8 JSON, SHA-256, FITS checksums, unknown selected-power semantics. Intrinsic and idealized instrument exports qualify velocity/wavelength/energy axes, flux density, moments, sky WCS and provenance. No fabricated observational frame or real instrument calibration.
- Add full-precision closure NPZ and independent `plot_synth_science_validation.py` for compact publication PNG/PDF/EPS aperture/velocity-convergence figures. Keep FITS products and temporary disk-backed cubes separate. Archive original roadmap texts and proposed M12 PIE/M13 NEI sequence. Workstation closure subsequently passed; fixture/replay-only results remain distinct from real acceptance.
- Local 32,768-cell artificial fixture: 101/101 non-FITS gates; mixed-refinement and fresh CIE test atomic data replay pass. Nine new tests, 586 passed/36 skipped locally (one new Astropy skip; six historical tarfile warnings). Workstation: 614 passed/8 skipped. Full BHW and FITS closure passed all 121 gates.

- Release maintenance (same v0.5.10 scientific baseline): derive wheel/release identity from source metadata and verify the package declaration; correct project docstring formatting; reorganize user guides, preserve private qualification evidence locally while excluding it from Git and sdists; archive final M11.11 evidence. Cross-platform release validation must be rerun independently.

- Documentation maintenance: enable MyST dollar/AMS mathematics and MathJax in the shared Sphinx configuration; normalize display delimiters in both Markdown guides and PIE methods notes, leaving LaTeX and scientific code unchanged. Add a source-format regression check.

- Release compatibility maintenance: require Python >=3.10 (Python 3.9 reached end of life and cannot evaluate PEP 604 annotations in the new synthesis modules). Align the wheel qualification workflow, candidate assembly and index verification with 20 compatibility cases across five platforms and CPython 3.10–3.13. No numerical source changes.

## v0.5.9 — M11.10 emissivity-weighted phase diagrams and kinematics (accepted)

- Archive accepted M11.9 workstation evidence (61/61 native, 3/3 pipeline gates, 593 passed/8 skipped). Actual thermal PPV speedup 1.96x at eight threads vs Python; native C++ source unchanged.
- Add streaming `phase_kinematics`, `PhaseKinematics`, `write_kinematics_npz` for shared multi-line store replay: volume/mass/line weights, source/aperture phase and radial budgets, temperature-density/pressure and radial-velocity histograms, stable centered pixel and integrated moments, thermal/constant instrumental widths, support/selection and histogram loss accounting. Half-open cell-center shell membership; exact rectangular apertures; no new atomic calculation.
- Add BHW phase preset, separate pixel-count and weight k-plots, bulk versus combined line dispersion, binned HDR contours, optional line-ratio phase diagrams, independent NPZ replotting and compact PNG/PDF/EPS exports. Preserve numerical arrays and explicitly label fixtures.
- Add raw HDF5 independent two-pass qualifier, accepted map coarsening and changed-chunk replay with optional native footprints; local mixed-refinement fixture and 32768-cell synthetic model each pass all 56 gates. 12 new regression tests; 578 passed/35 skipped locally (6 existing tarfile warnings). Actual BHW qualification: 56/56 gates, 605 passed/8 skipped; accepted.
- Retain native kernels; document phony GNU Make target (always rebuilds), reject invalid OPENMP mode, verify switching serial/OpenMP; add live stage/chunk reporting and parallel-efficiency reporting to native qualification and profiling. Use modern Matplotlib colormap API with legacy fallback. Update guides, API reference and evidence.

## v0.5.8 — M11.9 C++ and OpenMP synthesis acceleration (accepted)

- Archive accepted M11.8 workstation evidence, including original five-line map and [O III] kinematics NPZ, hashes and logs (104/104 real-data gates; 580 passed, 8 skipped).
- Add optional `ct_synth_backend.cpp` / `libctsynth` GNU Make `synth` target, with serial and OpenMP builds. Accelerate bounded Cartesian multi-pixel footprint enumeration, shared multi-line/volume accumulation, delta scatter and tail-stable Gaussian PPV channel rows. Separate writers and stable pair order give deterministic native output across thread counts; no per-thread PPV cubes or tail renormalization. Retain Python default and all accepted geometry/atomic/cache/selection equations. Native explicit requests fail if unavailable; manual build, no new wheel/Conda qualification.
- Add `backend`/`threads` to AMR map, multi-line map and AMR PPV interfaces and relevant examples; record deposition provenance in numerical products. Add `native_synth_status`, native parity/throughput qualifier and optional raw snapshot/CIE profiling; preserve conservation and disk-backed replay. Linux serial/OpenMP tested; real BHW workstation qualification accepted (61 native and 3 pipeline gates; 593 passed, 8 skipped).
- Correct `plot_synth_multiline.py`: 300 dpi raster map and colorbar layers, vector text/axes, PNG/tight PDF and compact EPS via optional Poppler `pdftops -eps -level3`, with checked EPS bounding box and warned larger raster EPS fallback. Regenerate actual BHW maps from accepted NPZ without new atomic calculations.
- Pretty spectroscopic labels for common optical CEL and UV/X-ray ions; `--ion-labels internal` retains original names. Display-only relative/absolute Moment 0 threshold for kinematics, distinct zero-contribution and invalid backgrounds; preserve original numerical arrays. New PPV NPZ includes exact blue channel and display settings; `plot_synth_ppv.py` replots saved products, retaining central channel for historical NPZ without blue data. PNG/PDF/EPS selectable, configurable DPI and colors.
- Add 13 focused native and plotting regression tests (serial and OpenMP), local full regression 566 passed/35 skipped/0 failed; synthetic 42/42 and small HDF5 fixture 48/48 gates, fixture pipeline profile 3/3, reproducible workstation commands and synchronized Markdown/Sphinx/LaTeX docs. Preserve v0.5.7 abundance-directory cleanup correction and original atomic algorithms.

## v0.5.7 — M11.8 multi-line emissivity caching and optimization (accepted)

- Preserve accepted M11.7 workstation JSON/logs/checksums and successful audit; no changes to established scalar atomic physics or M11.7 selection defaults.
- Add `LineSpec`, `MultiLineCIE`: instance-local equilibrium/charge and atomic data caches; same-ion population reuse, compatible cross-ion plasma sharing, explicit per-line numerical support/status. Fixed log-temperature/density sparse coefficient lattice, vectorized integer node lookup, bounded occupied-node cache, direct reference mode, chunk/traversal independence and counters. Record equilibrium/collision/level/radiative checksums and resolved solver.
- Add shared-geometry selected multi-line HDF5 v3 store and one-line replay; preserve unknown NaN emissivity, model temperature, provenance and per-line power/phase budgets. Existing v1/v2 stores unchanged. Add one-pass conservative multi-line AMR map projection using M11.4 footprints.
- Scientific NPZ is the default multiphase audit output (JSON optional); add multi-line NPZ maps and phase/status partitions, PNG/EPS replotting, and PPV derived NPZ arrays (optional full cube, default disk-backed NPY). Multi-line HDF5 single-line replay integrated into the PPV example. Selected FITS provenance and clipped-cell thermal PPV limitations retained.
- Fix `download_chianti`/cleanup to preserve the full `abundance/` hierarchy and references, including older archived sets; leave all other cleanup rules unchanged. Mocked download regressions for CHIANTI 6–11, SCUPS and SPLUPS reader coverage. Correct BHW abundance-mismatch example and document explicit Asplund 2021 reference.
- Add `qualify_multiline.py`, `benchmark_multiline.py`, multi-line CLI/plot examples, Markdown, LaTeX and Sphinx docs. Local 553 passed/35 skipped vs untouched v0.5.6 537/35; 16 new tests. Fixture pipeline all 68 gates passed; real full BHW/CHIANTI 11.0.2 workstation qualification: all 104 gates passed, 580 passed, 8 skipped in 15.78 s. Original evidence archived. Synthetic benchmark demonstrates fewer solves and warm cache reuse; no real-data speedup claimed.

## v0.5.6 — M11.7 multiphase plasma filtering and extreme-temperature handling (accepted)

- Introduce opt-in selected CIE evaluator with strict, mask and explicit clip policies using actual equilibrium/collision interpolation support; preserve legacy atomic solvers and hydro fields.
- Add half-open phase predicates, bounded streaming phase/mass/volume audits, physical and center-region selection, composition consistency, and rapid/hot diagnostics.
- Add selected HDF5 v2 store with unknown-power status, model temperature, provenance and explicit replay opt-in; support selected AMR map/PPV examples. Legacy v1 stores remain unchanged.
- Archive M11.6 workstation evidence and acceptance. Add 15 focused tests, real BHW raw-reference and sampled direct-CIE qualification, Markdown/LaTeX and Sphinx documentation. Local 537 passed, 35 skipped; same-environment v0.5.5: 522 passed, 35 skipped. Workstation accepted: 564 passed, 8 skipped; all 48 real BHW sampled-CIE/phase gates passed. Original artifacts archived.

## v0.5.5 — M11.6 multiresolution PV, PPV and IFU (accepted)

- Add exact Cartesian leaf footprint PPV with stable channel CDF fractions and independently accounted spatial and spectral loss. Share accepted M11.4 footprint kernel.
- Add optional persistent disk-backed float64 NPY cube and replay, compatible with PV, slit, profile, moments, velocity channel maps and existing uniform-sky FITS/WCS.
- Add real native and synthetic large-scale geometry/kinematics qualification, plotting example, and Markdown/LaTeX docs. Actual BHW CIE extreme-temperature policies remain M11.7.

## v0.5.4 — M11.5 chunk-based and out-of-core processing (accepted)

- Add native-leaf streaming for BHW, Athena++/AthenaPK HDF5 and AthenaK binary, with explicit eager opt-in for legacy VTK. Preserve existing readers and native field identity.
- Add bounded single-line emissivity evaluation, validated checksummed HDF5 store with atomic no-overwrite publication and independent replay chunk sizes. Project paired streams directly.
- Add native and synthetic large-scale qualification, example and Markdown/LaTeX documentation. CIE grid sharing and extreme-temperature handling remain separate milestones.

## v0.5.3 — M11.4 conservative multiresolution projection (accepted)

- Add exact axis-aligned Cartesian leaf footprints, arbitrary pixel edges and optional LOS depth clipping. Accumulate only positive contributions in fixed-size batches; no finest-grid allocation.
- Provide streamed emissivity callables, intrinsic LineEmission support, volume/path-length maps, intensity and independently accumulated lost luminosity. Preserve existing uniform projection.
- Add independent overlap oracle, uniform-grid parity, full-size synthetic benchmark, workstation qualification and plotting example. All four real snapshots passed projection qualification; 532 passed, 8 skipped.

## v0.5.2 — M11.3 global AMR leaf geometry and conservation (accepted)

- Add sparse dyadic lattice audit with global source-ID uniqueness, duplicate/ancestor detection, exact integer coverage and gap/excess counts, and physical mass/volume gates.
- Support streamed BlackHoleWeather and eager native Athena readers; no dense maximum-resolution cube.
- Add adversarial tests, independent dense-oracle regression, full-size synthetic nested benchmark and qualification CLI. No changes to emission or projection physics.

## v0.5.1 — M11.2 unified SMR/AMR cell model (accepted)

- Add shared MeshInfo with aligned native refinement, block and local-cell IDs, domain bounds and provenance. Retain BlackHoleWeather IDs without copying the member arrays.
- Extend Athena++/AthenaPK yt adapters and add full Cartesian AthenaK binary v1.1 primitive output support; recognize primitive-bearing compatible native Parthenon RHDF signatures. Legacy VTK identifies only the exported grid.
- Add mixed-level actual-format fixtures, raw-field identity checks, mesh inspection and qualification scripts, and Markdown/LaTeX documentation. No changes to CIE atomic physics or projection algorithms.
- Native SMR/AMR production qualification remains pending; global leaf overlap/gaps and conservative projection are separate milestones.

## v0.5.0 — M11.1 BlackHoleWeather HDF5 reader (accepted)

- Add validated schema-v2 exported active-cell reader, metadata and chunk iteration; preserve all raw member fields and original physical geometry.
- Add snapshot inspection and native density/temperature slice examples; qualification checks alignment, mass, volume, refinement and slice counts.
- Preserve accepted M10 CIE and observation algorithms. Native restart decoding and conservative SMR/AMR projections remain future milestones.
- First workstation regression passed (477 passed, 8 skipped); reader conservation and alignment passed, but the central slices double-counted shared faces. Correct scale-aware half-open slice selection and add four roundoff/area tests. Corrected workstation: all 18 real-snapshot gates PASS; 481 passed, 8 skipped in 11.74 s; central slice counts 139264 each, area ratios unity to roundoff.

## v0.4.10 — M10.11 region-aware scientific validation (accepted)

- Add independent exact box and sampled sphere-weight references, geometric/physical complement conservation and multi-line end-to-end real-snapshot qualification.
- Verify maps, PPV, slit, instrumental response and FITS/WCS through region selection; report cross-format luminosity ratios.
- Correct partial-cell counting diagnostic without changing weights or intrinsic CIE calculations.
- Add regression tests, convergence plot example and synchronized Markdown/LaTeX documentation. Workstation: 9/9 line-reader and 27/27 IFU FITS spectral-axis cases passed; 453 passed, 8 skipped.

## v0.4.9 — M10.10 physical plasma filtering (accepted)

- Add Boolean cell-averaged physical range predicates, hydro/plasma selection, and conservative composition with spatial weights.
- Add opt-in passive scalar loading for all three simulation readers; preserve intrinsic plasma and emission.
- Export physical mask and optional independent geometry weights in selected emissivity FITS.
- Add filtering examples, regression tests, real-snapshot qualification and Markdown/LaTeX documentation.
- Workstation: 75/75 physical-field and combined region checks, 3/3 real CIE line checks, 448 passed, 8 skipped; independent FITS/NPZ audit passed.

## v0.4.8 — M10.9 spatial region selection (accepted)

- Add spatial primitives and Boolean region expressions, exact box-only overlap and deterministic fractional subcell sampling.
- Preserve parent geometry and intrinsic CIE state; use aligned volume weights across projection and PPV, with weighted emissivity FITS extensions.
- Add region examples, tests and real-snapshot qualification; synchronize Markdown and LaTeX guides.
- Workstation: 27/27 geometry cases and 3/3 CIE line cases passed; 436 passed, 8 skipped. Independent NPZ/FITS audit passed.

## v0.4.7 — M10.8 FITS/WCS and scientific validation (accepted)

- Export IFU cubes with velocity, wavelength and energy WCS, exact bin edges, conservative spectral rebinning and calibrated physical units.
- Export emissivity, maps, channels, PV, spectra, moments and optional detector extensions; provide NPZ conversion example.
- Add Astropy round-trip, flux conservation, expanding-shell, bipolar and rotation tests. Workstation: 27/27 FITS configurations passed; 425 passed, 8 skipped.

## v0.4.6 — M10.7 instrumental response (accepted)

- Add separable bin-integrated Gaussian PSF/LSF, conservative spectral/spatial rebinning, distance/angle conversion and separate response losses.
- Add ideal detector expectations, seeded Poisson/read noise, safety against double LSF and new NPZ plotting example.
- Preserve all accepted synthesis implementations. Add 11 analytical tests, independent reference qualification and synchronize documentation.
- All 18 workstation response configurations passed; 411 regression tests passed, 8 skipped; independent NPZ audit passed.

## v0.4.5 — M10.6 advanced long-slit and IFU observations (accepted)

- Add conservative oblique cell-center PPV projection, explicit physical sky geometry and separate spatial/spectral window accounting.
- Add exact area-overlap rotated finite slits, velocity-channel maps and luminosity-weighted moments.
- Preserve the accepted axis-aligned implementation and both PV plotting styles. Add ten analytical tests, real-snapshot qualifier, advanced example and synchronized docs.
- Workstation: 27/27 views passed, 400 passed, 8 skipped. Add shared-scale PPV channel mosaics (color/grayscale) and explicit full-field versus slit profile comparison.

## v0.4.4 — M10.5 velocity-resolved synthetic observations (accepted)

- Add conservative velocity channels, PPV cubes, integrated profiles and finite or full-width axis-aligned PV slits.
- Add optional bin-integrated thermal and instrumental Gaussian broadening, explicit velocity sign and window-loss diagnostics.
- Add eight analytical tests and real-superwind qualification, plotting examples, and synchronized Markdown and LaTeX documentation.
- All 27 real-data cases passed; 390 regression tests passed, 8 skipped. Improve PV example display with bounded relative-log contrast and independent plotting of saved NPZ cubes.

## v0.4.3 — M10.4 emission maps and luminosities (accepted)

- Add conservative Cartesian projection, intrinsic luminosity, column emissivity, isotropic surface brightness and optional far-field flux.
- Add eight analytical projection tests and independent real-snapshot map qualification.
- Add plotting example and synchronize Markdown, Sphinx Markdown and LaTeX user guides for M10.1–M10.4.
- All 27 real-data axis projections passed; independent stored-map audit passed; workstation regression: 382 passed, 8 skipped, 0 failed.

## v0.4.2 — M10.3 CIE 3D emission-line emissivity (accepted)

- Add synth.cie_model(), single-line volumetric emissivity and matched-transition metadata.
- Reuse the accepted atomic emissivity calculation, with direct and bounded log T/log ne grid modes.
- Preserve exact cell density and ion fraction in both modes; no 4*pi factor, projection or broadening.
- Add eight emissivity tests and sampled direct-population real-snapshot qualification covering UV, optical and X-ray lines. All nine real-data cases passed after correction of the optical vacuum target; 374 regression tests passed, 8 skipped.

## v0.4.1 — M10.2 physical plasma state and composition (accepted)

- Add explicit elemental number abundances, CHIANTI abundance-file ingestion, and mass/particle conversion.
- Add fixed, fully ionized and CHIANTI CIE electron-density models with on-demand ion fractions and densities.
- Preserve simulation temperature, pressure, readers, and existing atomic physics; report composition-derived mean molecular weight and EOS consistency separately.
- Add nine analytical/fixture tests and real-snapshot qualification script. All three snapshots passed with CHIANTI 11.0.2; regression 366 passed, 8 skipped, 0 failed.

## v0.4.0 — CIE synthesis reader integration (M10.1 accepted)

- Start the 0.4.x scientific development series from v0.3.137.
- Add the shared Athena++/AthenaPK and AthenaK snapshot readers under synth.readers.
- Preserve cell geometry, all velocity components and code-unit conversion.
- Add optional synth dependencies and reader tests; all three real uniform Cartesian snapshots passed global and independent cell-by-cell qualification.
- Correct four legacy version/documentation tests; workstation regression: 357 passed, 8 skipped, 0 failed.
- Preserve existing atomic physics, native solvers and conda recipe. Conda staged-recipe tests reported passing; merge/feedstock publication pending.

## v0.3.137 — 2026-11-27

- Introduce a conda-forge v1 recipe based on the existing v0.3.136.2 release sdist and GNU Make.
- Native Conda targets: Linux x86-64/ARM64 and macOS Intel/ARM64; Windows remains PyPI-only.
- Preserve Read the Docs configuration and generated oxygen plots; add PyPI and documentation links.
- Preserve scientific source, regression tests and the frozen baseline.

## v0.3.136.2 — 2026-11-20

- Archive historical M1–M3 raw evidence separately with SHA-256 inventory.
- Keep baseline, acceptance summaries and all active qualification tests.
- Historical audit scripts accept an external extracted evidence root.
- Exclude historical evidence from Git and source distributions.
- Preserve the v0.3.136.1 macOS toolchain fix; no scientific changes.

## v0.3.136.1 — 2026-11-20

- Reuse preinstalled macOS GNU Fortran, including versioned GCC kegs.
- Eliminate Homebrew GCC installation from all qualification workflows.
- Record runtime provenance from the selected installed compiler receipt.
- Preserve all scientific algorithms, tests and release gates.

## v0.3.136 — 2026-11-18

- M9: rename the cross-platform release workflow to pypi-release.yml.
- Adopt the XSTAR-style manual TestPyPI and PyPI publication procedure;
  remove the dedicated automated TestPyPI workflow.
- Retain redistribution approval, eight-artifact architecture and all
  scientific and compatibility tests. Reuse qualified v0.3.135 artifacts
  without rebuilding or relabeling, subject to review.

## v0.3.135 — 2026-11-18

- M8: combine runtime redistribution review and TestPyPI qualification.
- Generate a wheel-hash-bound approval template; require reviewed public
  source archives and independent checksum verification before publishing.
- TestPyPI-only protected workflow reuses the exact qualified distributions;
  verify five platform wheels and all 25 Python cases from TestPyPI.
- Preserve eight-artifact build workflow and scientific baseline.

## v0.3.134 — 2026-11-18

- M7: consolidate release artifacts and preserve all 25 compatibility cases
  in five platform jobs with independent virtual environments.
- Add runtime inventory, candidate provenance and redistribution review gate.
- Keep publication disabled pending exact corresponding-source review.
- Preserve all scientific tests, algorithms and tolerances.

## v0.3.133.2 — 2026-11-17

- Rename the M6 workflow to PyPI cross-platform release and its verified
  aggregate to chianti-tools-<version>-pypi-release, following XSTAR-tools.
- Collect all available qualification artifacts into a separate download
  even on failed runs. Retain individual artifacts and no-publication gate.
- No scientific or native build changes.

## v0.3.133.1 — 2026-11-17

- Restore the caller working directory before deleting the isolated pip
  smoke-test directory, including on exceptions (Windows compatibility).
- Capture and retain compatibility logs on failed jobs; use UTF-8 output.
- No scientific, native loader, wheel repair or numerical changes.

## v0.3.133 — 2026-11-17

- M6: non-publishing PyPI candidate pipeline, same-run five-platform
  wheel set audit, CPython 3.9–3.13 compatibility smoke matrix,
  PEP 517 source distribution native/off install qualification,
  Twine metadata checks and six-distribution checksum manifest.
- Preserve accepted v0.3.132.1 M5 evidence and v0.3.122 frozen science.
- Public redistribution review and publication remain separate gates.

## v0.3.132.1 — 2026-11-17

- Correct portable consumer checks: permit the auditwheel-policy system zlib
  dependency; validate the requested slice of FAT-formatted bundled macOS
  runtimes while keeping project dylibs thin; preserve the frozen baseline's
  exact LF bytes on Windows consumer checkouts.
- Retain dependency logs on failed inspection. No science or native build changes.

## v0.3.132 — 2026-11-17

- M5: native portable wheel candidate build/repair workflow for five platforms.
- Build one ctypes wheel per architecture; manylinux 2.28, macOS 15.0,
  Windows UCRT64. Audit repaired payloads and test independently installed wheels.
- Include compiler runtime license texts, binary hashes and provenance;
  exact corresponding-source review remains a public-release gate.
- Preserve M4 source/editable/native-off installation, GNU Make, and the
  v0.3.122 frozen scientific algorithms and ARM64 exception policy.

## v0.3.131.1 — 2026-11-17

- M4 qualification correction: report the missing GNU Make executable explicitly on Windows; retain the required-failure gate for both regular and editable installs.
- Correct macOS native wheel architecture tags inherited from universal2 CPython; verify thin Mach-O payloads against the host architecture. No solver, native Makefile, atomic data or tolerance changes.

## v0.3.131 — 2026-11-17

- M4: setuptools metadata/build separation, clean staged GNU Make compilation, platform-specific ctypes wheels, explicit Python-only builds and strict editable installs.
- Source distributions include both Makefiles, compact atomic data and build support, exclude native outputs and external databases. Reproducible archives with fixed SOURCE_DATE_EPOCH.
- Preserve GPL-3.0-only and accepted M3.5 evidence; no scientific algorithm or tolerance changes.

## v0.3.130 — 2026-11-17

- M3.5: unified five-platform native qualification workflow, independent evidence audit, same-commit/run/attempt provenance and historical replay tests.
- Preserve CT-M3.4-ARM64-NUMPY-001 only for its seven observed values; all other scientific and ABI gates unchanged. No scientific or native build changes.
- Native closure pending same-version five-platform CI; local Linux x86-64 strict qualification PASS.

## v0.3.129.2 — 2026-11-17

- M3.4 packaging acceptance with user-authorized exception CT-M3.4-ARM64-NUMPY-001; seven observed NumPy leaves remain strict failures. Preserve all four native artifacts, original comparator and frozen baseline.
- Separate exception comparator rejects new drift and non-ARM64 evidence; restore single default ARM64 workflow. No production science changes.

## v0.3.129.1 — 2026-11-16

- M3.4: ARM64 native ABI/tests pass; seven coupled NumPy MC leaves fail frozen comparison. Preserve evidence and add runtime diagnostic profiles and iteration traces. No science or tolerance changes; ARM64 remains pending.

## v0.3.129 — 2026-11-16

- M3.3 Windows v0.3.128.1 ACCEPT; incorporate native evidence.
- M3.4 Linux ARM64 native qualification runner and GitHub Actions workflow; default ARM64 Linux builds disable FP contraction.
- No scientific algorithm or tolerance change; native ARM64 execution pending.

## v0.3.128.1 — 2026-11-16

- M3.3: Windows v0.3.128 native compilation, ABI and dependency checks passed; 360/361 tests passed. One documentation listing test expected Unix separators on Windows.
- Construct expected figure paths with pathlib.Path, retaining every assertion. Improve synchronous Windows runner failure logging.
- No scientific code, build flags, loader, data or frozen tolerance changes.

## v0.3.128 — 2026-11-16

- M3.3: prepare Windows x86-64 native qualification using MSYS2 MinGW-w64 UCRT64 and stock native CPython.
- Inspect PE32+ machine/DLL headers, actual export tables, direct/transitive compiler-runtime dependencies, resolved DLL locations, and all three backends.
- Apply -ffp-contract=off to default Windows builds, preserving existing macOS and Linux defaults. Fix two subprocess test PYTHONPATH separators using os.pathsep.
- M3.2 acceptance evidence incorporated; Linux regression PASS (361 tests and two exact 596/596 comparisons). Windows native run pending. No scientific algorithm or tolerance changes.

## v0.3.127.1 — 2026-11-16

- M3.2: disable floating-point contraction in default macOS C++ and Fortran builds to preserve frozen separate-rounding semantics.
- Reproduced all six ARM64 MC discrepancies exactly with FMA enabled on Linux; disabling contraction restored all 596 frozen values exactly.
- Preserve both independent macOS captures and comparison stderr even if the first science comparison fails. Intel v0.3.127 passed; v0.3.127.1 native macOS rerun pending.
- No changes to scientific algorithms, frozen baseline, or numerical tolerances.

## v0.3.127 — 2026-11-16

- M3.2: prepare native macOS x86-64 and ARM64 qualification runner and manual two-platform GitHub Actions workflow.
- Linux native regression rerun: 361 tests passed, 596/596 frozen numerical values exactly preserved twice.
- macOS native execution pending; no scientific or native build changes.

## v0.3.126 — 2026-11-16

- M3.1: Linux x86-64 native qualification with GCC/GFortran; clean compilation, ELF/dependency/export inspection, all three Python backends, and repeatable frozen scientific regressions.
- Added reproducible Linux qualification runner and recorded evidence. 361 tests passed; 596/596 frozen numeric leaves exactly preserved in two independent runs.
- No scientific, native library, or build configuration changes.

## v0.3.125 — 2026-11-16

- M2: centralized platform-aware native discovery, required symbol validation, Windows DLL dependency directories and legacy names.
- Added C++ PIE to compiled_backend_status() and a data-independent doctor command with JSON and exit status.
- No scientific algorithms or native build changes; Linux loading and frozen regression parity accepted.

## v0.3.124 — 2026-11-16

- M1: platform-aware GNU Make for Linux, macOS and MinGW Windows; configurable compilers and flags, parallel C++ targets, portable artifact cleanup and print-config.
- Standalone build scripts delegate to GNU Make. Linux default scientific compiler flags preserved.
- Native loaders and Python packaging modernization deferred to M2/M3.

## v0.3.123.1 — 2026-11-16

- Added real atomic-data qualification capture and comparison tools.
- Full qualification remains pending until all external data and observational benchmarks are available.
- No scientific implementation or compilation flags changed.

## v0.3.123 — 2026-11-16

- Established the v0.3.122 scientific baseline for the cross-platform packaging campaign; see `SCIENCE_FREEZE.md` and `qualification/baseline/`.
- Corrected distribution version metadata (previously stale at 0.2.45) and synchronized package and Sphinx versions.
- Corrected the project license declaration to GPL-3.0-only, matching the reference project; retained third-party data notices.
- No scientific algorithms, native build flags, loaders or solver defaults changed.

## v0.3.122 — 2026-02-21

- Updated the legacy unified-ICF regression test so it matches the current PIE behavior where `teff` is optional and may be estimated automatically with `auto_teff_mode`.
- Preserved the `ne`-required validation for `icf.calc_icfs(scheme="pie")`, while testing the optional-`teff` path with a monkeypatched PIE dispatcher so the full suite does not depend on local emissivity/CHIANTI data availability.
- Updated package/Sphinx version metadata to `0.3.122`.


## v0.3.121 — 2026-02-20

- Updated the LaTeX user guide to explicitly document both PIE automatic-Teff modes: `auto_teff_mode="emission_proxy"` and `auto_teff_mode="twozone_ionic"`.
- Clarified that `emission_proxy` uses abundance-to-line-ratio constraints from `O++/H+` and `He++/H+`, while `twozone_ionic` uses the full `O+`, `O++`, `He+`, and `He++` set through the ionic-logU path.
- Added regression coverage to ensure the automatic-Teff mode names appear in both Markdown/Sphinx and LaTeX documentation.
- Updated package/Sphinx version metadata to `0.3.121`.


## v0.3.120 — 2026-02-19

- Added `auto_teff_mode` to `pie.calc_icfs(...)` and forwarded it through `icf.calc_icfs(scheme="pie")` for cases where `teff` is omitted.
- Supported two automatic-Teff modes: `emission_proxy` for the abundance-to-line-ratio path using O++/H+ and He++/H+, and `twozone_ionic` for the full O+/O++/He+/He++ ionic-logU path using O++/O+ and He++/He+.
- Updated `examples/pie_icfs_auto_teff.py` to print both automatic-Teff modes and their resulting PIE two-zone ICF solutions for the PB 6-like example.
- Updated documentation and version metadata.

## v0.3.119 — 2026-02-18

- Updated `examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py` so it now mirrors `benchmark_pie_hybrid_teff_all_apjs257.py` for partial O/He data: every row with a usable CEL O++/H abundance is included.
- The two-zone-column benchmark now prints O+/H, O++/H, He+/H, and He++/H columns even when some are missing, labels each row as `OIII-only`, `OIII+HeII`, or `OHe-twozone`, and passes optional ionic constraints to `pie.calc_teff_hybrid()` only when available.
- Rows with missing He++ now use the OIII-only hybrid/emission branch instead of being omitted; rows with the full O+/O++/He+/He++ set still attempt the two-zone ionic logU fallback.
- Updated examples/docs text, version metadata, and regression tests for the revised all-object two-zone-column benchmark.


## v0.3.118 — 2026-02-17

- Added `examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py`, a full O/He two-zone ApJS 257/58 hybrid PIE Teff/logU benchmark based on `benchmark_pie_hybrid_teff_all_apjs257.py`.
- The new example requires and prints CEL `O+/H`, CEL `O++/H`, ORL `He+/H`, and ORL `He++/H` from `table13.dat`, then calls `pie.calc_teff_hybrid(...)` with the full ionic constraint set.
- Updated `examples/README.md`, Markdown/Sphinx docs, LaTeX docs, tests, and package/Sphinx version metadata.


## v0.3.117 — 2026-02-16

- Updated automatic Teff estimation in `pie.calc_icfs(teff=None, ...)` to use the same abundance-to-line-ratio hybrid/emission proxy as `examples/benchmark_pie_hybrid_teff_all_apjs257.py`: `[O III]5007/Hbeta` from `O++/H+` and, when available, `He II4686/Hbeta` from `He++/H+` at the supplied `Te` and `ne`.
- The full `O+`, `O++`, `He+`, and `He++` constraints are still used afterward by the two-zone PIE ICF solver, but they are no longer passed to the automatic Teff helper where they could promote a two-zone fallback Teff before the ICF solve.
- This makes the PB 6 auto-Teff example consistent with the all-object hybrid benchmark value of about `1.87e5 K` rather than the two-zone constrained hybrid value of about `2.30e5 K`.
- Updated documentation, example comments, tests, and package/Sphinx version metadata to `0.3.117`.


## v0.3.116 — 2026-02-15

- Fixed a `NameError` in `pie_icf_from_oxygen` caused by a stale internal variable name (`he2_value`) when running `pie.calc_icfs(...)` with automatic `teff` estimation.
- Updated `examples/pie_icfs_auto_teff.py` to use the PB 6 benchmark CEL temperature (`Te=14220 K`) so the automatic hybrid-Teff estimate is consistent with the all-object hybrid benchmark value of about `1.87e5 K`.
- Added regression coverage to ensure `pie.calc_icfs(teff=None, ...)` reaches the solver without the stale-variable error and that the example uses the PB 6 benchmark temperature.
- Updated package/Sphinx version metadata to `0.3.116`


## v0.3.115 — 2026-02-14

- Updated automatic-Teff handling in `pie.calc_icfs(teff=None, ...)` so it can use the best finite diagnostic temperature returned by `pie.calc_teff_hybrid(...)`, even when the hybrid result has a failed/incomplete status such as `hybrid_emis_failed_ionic_logu_failed`.
- Automatic Teff selection now tries the final hybrid Teff, flux-proxy/initial Teff fields, line-result Teff fields, split-line OIII/HeII geometric summaries, and then single-line finite fallbacks before raising an error.
- Added `teff_candidate_source`, `teff_o3`, `teff_heii`, and `teff_initial` to `result.diagnostics["auto_teff"]` so users can inspect which hybrid diagnostic supplied the Teff used by the PIE ICF solver.
- Added `examples/pie_icfs_auto_teff.py`, a runnable example showing `pie.calc_icfs(...)` without an explicit `teff`, printing the automatic hybrid-Teff metadata, two-zone logU solution, and ICFs.
- Updated examples/documentation references and added regression tests for incomplete-status automatic-Teff fallback behavior.


## v0.3.114 — 2026-02-13

- Updated `pie.calc_icfs(...)` so `teff` is optional. When omitted, the function estimates a central blackbody-equivalent `teff` once with `pie.calc_teff_hybrid(...)` from the supplied `O+`, `O++`, `He+`, and `He++` constraints, then uses that `teff` for the two-zone PIE ICF solve.
- Kept `ne` required for PIE ICF calculations; no hidden default density is assumed. If `te` is omitted, `pie.calc_icfs(...)` now uses the typical nebular default `te=10000 K`.
- Added diagnostics under `result.diagnostics["auto_teff"]` when `teff` is auto-estimated, including the hybrid status, derived `teff`, and any hybrid logU metadata.
- Updated `icf.calc_icfs(scheme="pie")` so it can forward `teff=None` to the PIE layer instead of requiring a user-supplied `teff`.
- Updated Markdown/Sphinx and LaTeX documentation to describe the automatic hybrid-Teff behavior and the required density input.
- Added regression tests for automatic PIE-ICF Teff estimation and the `icf.calc_icfs(scheme="pie")` wrapper.


## v0.3.113 — 2026-02-12

- Added `examples/benchmark_pie_hybrid_teff_all_apjs257.py`, an all-object ApJS 257/58 hybrid PIE Teff/logU benchmark.
- The new example runs `pie.calc_teff_hybrid()` for every object/component with a usable CEL O++ abundance, not only rows with detected He++.
- Objects without He++ use the OIII-only hybrid/emission branch based on predicted [O III] 5007/Hbeta from O++/H+, Te, and Ne; objects with He++ also use the predicted He II 4686/Hbeta ratio.
- Added `--require-hepp` to the all-object benchmark to reproduce the old He++-selected behavior when desired.
- Updated examples and user-guide documentation for the new all-object benchmark, and added regression tests for the new example.


## v0.3.112 — 2026-02-11

- Relaxed `pie.calc_teff_hybrid(...)` so `o_plus` and `he_plus` are no longer required when only the emission-line proxy stage is needed.
- `pie.calc_teff_hybrid(...)` can now predict [O III] 5007/Hbeta from `o_plusplus`, `te`, and `ne` alone, then call `pie.calc_teff_emis(...)` in its OIII-only branch when `he_plusplus` is omitted.
- When `he_plusplus` is supplied but `o_plus`/`he_plus` are omitted, the hybrid helper predicts both [O III] 5007/Hbeta and He II 4686/Hbeta and uses the emission proxy without attempting the two-zone ionic fallback.
- The two-zone ionic fallback is now attempted only when all O/He ionic constraints (`o_plus`, `o_plusplus`, `he_plus`, `he_plusplus`) are available.
- Updated Markdown/Sphinx and LaTeX documentation for the partial-input hybrid Teff workflow and added regression tests for OIII-only and missing-two-zone-input cases.


## v0.3.111 — 2026-02-10

- Cleaned the LaTeX user guide tail after the v0.2.25 abundance Monte Carlo optimization section.
- Replaced the markdown-converted/Pandoc-style LaTeX tail with hand-written LaTeX matching the Markdown user-guide content.
- Kept code examples in standard `lstlisting` environments and removed malformed converted fragments such as literal `\n`, `\DataTypeTok`, and stray markdown syntax.
- Synchronized the Markdown and Sphinx user guides with the cleaned tail text.


## v0.3.110 — 2026-02-09

- Fixed LaTeX documentation code blocks by converting Pandoc-style `Shaded`/`Highlighting` environments to standard `lstlisting` environments so the user guide compiles with the package `listings` setup.
- Checked that no non-empty user-guide content remains after `\end{document}` and no unsupported `Shaded`/`Highlighting` environments remain.


## v0.3.109 — 2026-02-08

- Moved LaTeX user-guide content that had been accidentally appended after `\end{document}` back before the document terminator so it appears in generated PDFs.
- Regenerated the moved LaTeX section from the current Markdown user guide to keep the hybrid PIE Teff and benchmark documentation synchronized with the Markdown text.
- Added `examples/pie_hybrid_teff_pb6.py`, a single-object example of `pie.calc_teff_hybrid()` using PB 6 ionic abundances.
- Added `examples/benchmark_pie_hybrid_teff_apjs257.py`, a table7/table13 sample benchmark that runs the hybrid Teff diagnostic for objects with O+/O++, He+/He++, and He++ detections.
- The sample benchmark prints Teff, logU_low, logU_high, weight_high, Teff_O3, Teff_HeII, Teff_O3_low, and Teff_HeII_high.
- Updated examples documentation for the new hybrid Teff workflows.

## v0.3.108 — 2026-02-07

- Confirmed and documented the unified dispatcher form `pie.calc_teff(..., method="hybrid")` for the hybrid ionic-emission Teff/logU diagnostic.
- Updated Markdown, Sphinx Markdown, and LaTeX user-guide text to describe the finalized hybrid split-summary behavior: complete two-zone ionic constraints use `Teff_O3_low`/`Teff_HeII_high`, while incomplete two-zone fallbacks keep the initial `Teff_O3`/`Teff_HeII` split summary.
- Documented that `benchmark_pie_hybrid_teff_apjs257.py` uses table4 only for DM90 comparison, table6 CEL physical conditions, and table13 CEL O plus O++ and ORL He plus He++ abundances.


## v0.3.107 — 2026-02-06

- Updated `pie.calc_teff_hybrid()` fallback selection: incomplete ionic two-zone fallbacks no longer replace the final Teff with a one-sided `Teff_O3_low` or `Teff_HeII_high` value.
- For incomplete two-zone fallbacks, the final hybrid Teff now uses the initial split-line `Teff_O3`/`Teff_HeII` geometric summary when available, preserving useful cases such as Hb 4 shell.
- Added diagnostics `twozone_teff_complete`, `twozone_teff_candidate`, and `split_teff_candidate` to hybrid results.


## v0.3.106 — 2026-02-05

- Fixed `examples/benchmark_pie_hybrid_teff_apjs257.py` to read CEL physical conditions from `table6.dat` instead of He I/ORL temperatures from `table7.dat`.
- The hybrid ApJS benchmark now uses [O III] CEL Te and [S II] Ne by default, so PB 6 matches the single-object `pie_hybrid_teff_pb6.py` setup (`Te=14220 K`, `Ne=1800 cm^-3`).
- Updated example usage and documentation from `table4.dat table7.dat table13.dat` to `table4.dat table6.dat table13.dat`.


## v0.3.105 - Hybrid Teff benchmark DM90 comparison column — 2026-02-05

- Updated `examples/benchmark_pie_hybrid_teff_apjs257.py` to read `table4.dat` in addition to `table7.dat` and `table13.dat`.
- Added a `DM90_Teff` comparison column before the hybrid `Teff` column.
- The hybrid estimate remains based on line ratios predicted from ionic abundances; `DM90_Teff` is printed only for comparison using observed table4 [O III] 5007 and He II 4686 intensities.


## v0.3.104 — 2026-02-05

- Fixed `examples/benchmark_pie_hybrid_teff_apjs257.py` parsing of ApJS 257, 58 `table7.dat` and `table13.dat`.
- The table7 reader now accepts the standard six-field CDS pipe-table layout (`PNG|Name|Type|Ion|Diagnostic|Value|...`) and no longer requires eight columns.
- The table13 reader now recognizes the published ionic abundance labels (`He^+/H`, `He^2+/H`, `O^+/H`, `O^2+/H`) with the expected ORL/CEL type convention.
- The hybrid benchmark now correctly selects objects with O+/O++, He+/He++, and positive He++ from the published machine-readable tables.


# v0.3.103 - hybrid Teff examples for PB 6 and ApJS samples — 2026-02-04

- Added `examples/pie_hybrid_teff_pb6.py`, a single-object example of `pie.calc_teff_hybrid()` using PB 6 ionic abundances.
- Added `examples/benchmark_pie_hybrid_teff_apjs257.py`, a table7/table13 sample benchmark that runs the hybrid Teff diagnostic for objects with O+/O++, He+/He++, and He++ detections.
- The sample benchmark prints Teff, logU_low, logU_high, weight_high, Teff_O3, Teff_HeII, Teff_O3_low, and Teff_HeII_high.
- Updated examples documentation for the new hybrid Teff workflows.


# v0.3.102 - hybrid Teff diagnostic from ionic abundances — 2026-02-03

- Added `pie.calc_line_ratios_from_ions()`, which predicts [O III] 5007/Hbeta and He II 4686/Hbeta from O++/H+, He++/H+, Te, and ne using package emissivities.
- Added `pie.calc_teff_hybrid()` and `PieTeffHybridResult`. The hybrid diagnostic first converts O++ and He++ to predicted line ratios and calls `calc_teff_emis()`. If the one-zone flux-proxy estimate fails, it uses O+, O++, He+, and He++ with the same two-zone O/He machinery used by `calc_icfs()` to obtain `logU_low` and `logU_high`, then recomputes OIII-only and HeII-only Teff constraints at those ionization parameters.
- Added `method="hybrid"` support to `pie.calc_teff(...)`.


## v0.3.101 — 2026-02-02

- Restored the historical He-rich optional diagnostic section label in `examples/pie_teff_logu_from_o_he.py` so legacy documentation/tests continue to recognize the abundance-feasible He-rich sensitivity example.
- The default flux-proxy Teff/logU section remains cleaned up and abundance-free


## v0.3.100 — 2026-02-01

- Updated `examples/pie_teff_logu_from_o_he.py` so the default emission-line section is clearly labeled as the one-zone flux-proxy Teff/logU estimate.
- Removed misleading O/H and He/H reporting from the default flux-proxy section, because this estimator uses only [O III]5007/Hbeta and He II4686/Hbeta.
- Added clearer status/note output for approximate `success=False` flux-proxy estimates.
- Kept the old He-rich abundance-dependent sensitivity test behind `--include-he-rich-sensitivity` and labeled it as an optional abundance diagnostic.


# v0.3.99 — 2026-02-01

- Fixed flux-proxy example compatibility: `PieTeffFluxProxyResult` now carries optional `o_h`, `he_h`, and ionic-abundance metadata when supplied to `calc_teff_emis()`, so examples can print the context without crashing.
- Allowed the older O/He ionic Teff backends to accept `solver="auto"` by trying the C++ backend when available and falling back to Python, preventing `pie_backend must be python or cpp` errors in `calc_teff_ions()` / legacy `solve_teff_logu_from_o_he()`.
- Synchronized Markdown/Sphinx user guides and updated package/Sphinx version metadata.


## v0.3.97 - Flux-proxy residual compatibility — 2026-01-31

- Added `residuals`, `f_o2_model`, and `f_he2_model` fields to `PieTeffFluxProxyResult`, so examples and user inspection code can print the same core diagnostics as older line-ratio solution objects.
- Updated `examples/pie_teff_logu_from_o_he.py` to print flux-proxy diagnostics robustly and to avoid abundance-specific wording for the default `calc_teff_emis()` mode.
- Fixed duplicate proxy infeasibility warnings for He II ratios requiring proxy `f(He++) > 1`.


## v0.3.96 - Flux-proxy result diagnostics and benchmark scale precision — 2026-01-30

- Added observed/model line-ratio compatibility fields to `PieTeffFluxProxyResult`: `oiii_hbeta_obs`, `heii4686_hbeta_obs`, `oiii_hbeta_model`, `heii4686_hbeta_model`.
- Added proxy-scale and proxy-required-fraction diagnostics: `scale_o3`, `scale_he2`, `f_o2_required`, and `f_he2_required`.
- Added abundance-result compatibility aliases for flux-proxy results so common inspection code no longer raises `AttributeError`; abundance-specific quantities return `nan` where not applicable.
- Increased benchmark proxy-scale print precision so API calls can reproduce benchmark-calibrated rows more exactly when desired.

## v0.3.95 — 2026-01-29

- Changed `pie.calc_teff_emis()` default behavior to use the same calibrated flux-proxy PIE emission-line estimator used by `benchmark_pie_line_ratio_dm90_apjs257.py`.
- Added compatibility aliases `teff_bb` and `message` to `PieTeffFluxProxyResult`, so examples using `res.teff_bb` continue to work.
- Kept the older abundance-dependent physical line-ratio inverse available as `pie.calc_teff_emis(method="abundance", ...)`, `pie.calc_teff_emis_abundance(...)`, and `pie.solve_teff_logu_from_o3_he2_lines(...)`.


## v0.3.94 — 2026-01-28

- Changed the emission-line Teff helper `pie.calc_teff_emis()` / `pie.solve_teff_logu_from_o3_he2_lines()` to default to `solver="auto"` instead of `solver="python"`.
- Added automatic backend selection for that older abundance-dependent line-ratio solver: `auto` uses the optional C++ PIE chain backend when `libctpie.so` is available and otherwise falls back to Python.
- Added `solver_effective`, `best_teff_bb_raw`, `best_logu_raw`, and `reported_solution_values` diagnostics for emission-line Teff fits.
- For abundance-infeasible line-ratio cases, the main returned `teff_bb`, `logu`, and `u` are now set to `NaN`; the raw optimizer boundary/minimum is retained in diagnostics. This avoids presenting boundary values such as `logU ~= 0` as physical solutions.
- Updated package version metadata to `0.3.94`.


## v0.3.93 — 2026-01-28

- Fixed `examples/benchmark_pie_line_ratio_dm90_apjs257.py` after the v0.3.92 API cleanup by restoring a small benchmark wrapper around the public `pie._flux_proxy_logu_value(...)` closure.
- Clarified that benchmark-local helpers such as `_adopt_abundances`, `_fit_pie_proxy_scales`, and legacy DM90-logU/abundance diagnostic solvers remain example-specific, while the default flux-proxy Teff solver lives in `chianti_tools.pie`.
- Updated package version metadata to `0.3.93`.


## v0.3.92 — 2026-01-27

- Refactored `examples/benchmark_pie_line_ratio_dm90_apjs257.py` so the default flux-proxy benchmark calls the public `chianti_tools.pie` API for Teff solving instead of carrying reusable solver internals in the example.
- Removed benchmark-local copies of reusable proxy-solver helpers such as proxy scale application, log-Teff crossing interpolation, parabolic minimum selection, joint Teff solving, HeII-only solving, and one-zone proxy model evaluation.
- Kept benchmark-specific helpers in the example, including CDS table parsing, table13 abundance adoption for the older abundance-dependent diagnostic mode, ApJS proxy-scale calibration, output formatting, and timing/profile reporting.
- The benchmark now uses `pie.solve_teff_logu_flux_proxy(...)` for the default flux-proxy path and keeps `Teff_O3`/`Teff_HeII` as diagnostics returned by the public result object.


## v0.3.91 — 2026-01-26

- Added public PIE Teff flux-proxy API in `chianti_tools.pie`: `PieTeffFluxProxyResult`, `solve_teff_logu_flux_proxy()`, `solve_teff_o3_flux_proxy()`, `solve_teff_heii_flux_proxy()`, and `eval_ohe_teff_grid()`.
- Added `pie.calc_teff(...)` dispatcher plus renamed Teff helpers `pie.calc_teff_emis()`, `pie.calc_teff_ions()`, and `pie.calc_teff_twozone_ions()`; old `solve_teff_logu_*` names remain as backward-compatible aliases.
- Updated docs and examples to prefer the new `calc_teff_*` names and corrected LaTeX underscore escaping for the PIE Teff example path.
- Kept benchmark scripts focused on ApJS table I/O, DM90 comparison, formatting, and timing while exposing the reusable single-object Teff API from `pie.py`.


## v0.3.90 - Row timing and early split shortcut for strong-HeII failed rows — 2026-01-25

- Added `--profile-row-timing` to print per-object benchmark wall times, useful for diagnosing apparent pauses on difficult rows such as M 3-30.
- Added an enabled-by-default strong-HeII/modest-OIII early split-line shortcut. For rows with `HeII/Hbeta >= --proxy-strong-heii-limit` and `[O III]/Hbeta <= --proxy-low-oiii-strong-heii-limit`, the benchmark computes `Teff_O3` and `Teff_HeII` first. If `Teff_HeII` reaches the Teff cap and differs from `Teff_O3` by at least `--proxy-early-split-dex`, the joint one-zone fit is skipped and the row is reported as no common one-zone Teff below the cap.
- Added `--no-proxy-early-split-shortcut` and `--proxy-early-split-dex` controls.
- Kept the default numerical grid/interpolation behavior from v0.3.89 for ordinary rows.


## v0.3.89 - Coarse interpolated PIE Teff grid — 2026-01-24

- Changed the PIE flux-proxy Teff grid default from 120 to 40 points for faster single-object/API calculations.
- Added sub-grid interpolation without scalar refinement: OIII-only and HeII-only diagnostics now find residual crossings and interpolate in log10(Teff), while the joint OIII+HeII fit uses a 3-point parabolic interpolation around the coarse-grid residual minimum.
- Kept `--proxy-local-refine` as the optional slower scalar-polishing path.
- Preserved the default `--solver auto` backend behavior from v0.3.88.


## v0.3.88 - Auto C++ solver default for PIE Teff benchmark — 2026-01-23

- Changed the ApJS 257, 58 PIE flux-proxy benchmark default backend from `--solver python` to `--solver auto`, so the optional C++ Teff-grid backend is used automatically when available and the Python path remains the fallback.
- Updated benchmark notes and documentation to describe `auto` as the default and `--solver python` as the explicit reference/Python path.
- Kept numerical Teff/logU behavior unchanged relative to v0.3.87; this release only changes backend selection defaults and documentation.


## v0.3.87 - C++ Teff-grid PIE kernel — 2026-01-22

- Added ``ctpie_eval_ohe_teff_grid_many`` to ``ct_pie_backend.cpp`` for batched O/He Teff-grid adjacent-chain normalization.
- Added ``pie.eval_ohe_teff_grid_cpp(...)`` as the Python wrapper around the optional C++ grid kernel.
- Updated the flux-proxy benchmark grid builder to use the new C++ kernel when ``--solver cpp`` or ``--solver auto`` is requested, with pure-Python fallback unchanged.
- Added timing separation for C++ and Python Teff-grid kernels under ``--profile-timing``.


## v0.3.86 - Lazy single-object Teff grids — 2026-01-21

- Changed the PIE flux-proxy benchmark to build Teff grids lazily per object/API call by default, avoiding the long benchmark-wide prebuild pause before the first row is printed.
- Added `--prebuild-pie-grids` as an explicit profiling option for whole-benchmark grid reuse studies.
- Kept `--profile-by-logu` diagnostics, but they now reflect lazy grid construction unless prebuilding is explicitly enabled.
- Fixed split-line diagnostics so `Teff_O3` and `Teff_HeII` use the requested `--solver` and `--pie-cpp-lib`, allowing the joint and split diagnostics for a single object to reuse the same backend/grid cache.
- Updated documentation for API/single-object speed guidance.


## v0.3.85 - Grouped PIE Teff grids and logU profiling — 2026-01-20

- Changed the PIE Teff benchmark grid/evaluation cache rounding default from 5 to 3 digits to improve reuse of nearby logU/Teff grid evaluations.
- Added grouped prebuilding of PIE Teff grids by rounded `(Te, ne, logU)` before row solving, so joint and split-line diagnostics share the same grid cache entries.
- Added `--profile-by-logu` to print the rounded grid keys, hit/miss counts, Te, ne, grid size, and solver for diagnosing duplicate grid builds.
- Extended profile timing to include grouped grid prebuild timing.
- Kept local scalar refinement disabled by default and preserved the v0.3.84 numerical behavior aside from cache/grid reuse changes.


## v0.3.84 - PIE Teff benchmark profiling and faster grid defaults — 2026-01-19

- Added `--profile-timing` to `examples/benchmark_pie_line_ratio_dm90_apjs257.py` for coarse phase-level runtime diagnostics.
- Changed benchmark local scalar refinement to be disabled by default; use `--proxy-local-refine` to enable the slower polishing step.
- Skipped local scalar refinement when the coarse Teff-grid minimum lies on a Teff bound, because these are usually capped/no-solution cases where local polishing does not help.
- Fixed the timing report so `solver requested` reflects the actual `--solver` value (`python`, `cpp`, or `auto`).
- Kept the Python fallback and numerical benchmark behavior otherwise unchanged.


## v0.3.83 - Optional C++ backend selector for PIE Teff proxy evaluations — 2026-01-18

- Added `--solver {python,cpp,auto}` to `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.  The default `python` path preserves the v0.3.82 behavior; `cpp` requests the optional `libctpie.so` backend; `auto` tries C++ and falls back to Python.
- Added `--pie-cpp-lib` to point to a specific optional `libctpie.so` build.
- Added timing output fields showing the requested backend, effective backend, C++ fallback count, and grid-cache statistics.
- Added `pie.eval_teff_logu_proxy_many_cpp(...)`, a small Python wrapper for an optional batched C++ proxy-model helper.
- Added `ctpie_eval_teff_logu_proxy_many(...)` to `ct_pie_backend.cpp`.  The C++ helper applies calibrated proxy scales to batched O++/He++ fractions, while Python still controls atomic-data loading, branch selection, and Teff/logU solver logic.


## v0.3.82 - Vectorized/grid PIE Teff proxy solver — 2026-01-17

- Removed redundant the redundant split-line logU columns columns from `examples/benchmark_pie_line_ratio_dm90_apjs257.py`; the split-line diagnostics use the same flux-closure `logU` as the joint one-zone proxy.
- Added a cached coarse Teff-grid path for the flux-proxy solver.  The benchmark now reuses one O++/He++ Teff grid for the joint, OIII-only, and HeII-only solves at a given `(Te, ne, logU)`.
- Added `--proxy-grid-size` to control the coarse grid size and `--no-proxy-local-refine` to disable scalar local refinement after the grid search.
- Extended `--timing` output with PIE grid-cache hit/miss statistics.
- Updated Markdown and LaTeX documentation for the simplified benchmark columns and grid solver controls.


## v0.3.81 - PIE Teff/logU evaluation cache and benchmark timing — 2026-01-16

- Added a lightweight Python cache for repeated one-zone PIE proxy evaluations in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- The cache is keyed by ion, Te, ne, Teff, logU, and atomic-data root, with configurable log-space rounding via `--pie-cache-digits`.
- Added `--timing` to print benchmark wall time and PIE cache hit/miss statistics.
- Added `--no-pie-eval-cache` for validation/profiling runs without caching.


## v0.3.80 - PIE flux-proxy Teff/logU documentation and output cleanup — 2026-01-15

- Updated `benchmark_pie_line_ratio_dm90_apjs257.py` so the default table reports joint one-zone `PIE_Teff`/`logU` plus split-line diagnostics `Teff_O3`/`logU_O3` and `Teff_HeII`/`logU_HeII`.
- Removed `logU_high` and `weight_high` from the default benchmark table; two-zone diagnostic columns are available only with `--show-twozone-details`.
- Clarified that two-zone fallback is not part of the default reported one-zone Teff workflow.
- Added detailed Markdown and LaTeX method notes for the [O III]/Hbeta and He II/Hbeta Teff estimators.


## v0.3.79 — 2026-01-15

- Updated `examples/benchmark_pie_line_ratio_dm90_apjs257.py` so He II rows report three separate Teff diagnostics instead of allowing split-line diagnostics to replace the joint one-zone result.
- `PIE_Teff` now remains the joint one-zone flux-proxy solution/attempt from both [O III] and He II when available.
- `Teff_O3` and `Teff_HeII` are reported as independent one-line diagnostics for He II rows and are used to label tension, not to overwrite `PIE_Teff`.
- Revised split-line CLI help and output notes to clarify that split-line values are diagnostics rather than fallbacks.


## v0.3.78 — 2026-01-14

- Added split-line fallback diagnostics for failed/capped one-zone HeII proxy rows in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- The benchmark now prints `Teff_O3` and `Teff_HeII` columns when available.
- For failed one-zone HeII rows, the script separately solves one-zone proxy Teff from [O III] alone and from He II alone at the same flux-closure logU.
- A fallback PIE_Teff is accepted only when the OIII-only and HeII-only Teff constraints agree within `--proxy-split-agree-dex` (default 0.15 dex); otherwise the row remains unresolved and the split diagnostics reveal the tension.


## v0.3.77 — 2026-01-13

- Tightened the `--proxy-twozone-on-fail` benchmark fallback.
- The weighted two-zone decomposition is still attempted for capped strong-HeII one-zone rows, but it is now accepted only if it actually matches both observed flux ratios.
- Approximate two-zone local minima, such as the misleading low-temperature M 3-30 solution near 100,000 K, are rejected and the row remains reported as no reliable physical solution below the Teff cap.
- Updated benchmark notes to describe the strict two-zone fallback behavior


## v0.3.76 — 2026-01-12

- Made `--proxy-twozone-on-fail` conservative in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- The automatic two-zone fallback is now attempted only for He II rows whose one-zone proxy reaches the Teff cap / no-physical-solution criterion, instead of all approximate He II rows.
- Added `--proxy-twozone-on-approx` for optional diagnostic use on ordinary approximate one-zone fits.
- This keeps Hb 4 shell, IC 1297, PB 6, and Th 2-A on the one-zone branch by default, while still allowing M 3-30-like capped rows to attempt the two-zone fallback.


## v0.3.75 — 2026-01-11

- Added `--proxy-twozone-on-fail` to `examples/benchmark_pie_line_ratio_dm90_apjs257.py` for the default PIE flux-proxy benchmark.
- When a one-zone He II proxy fit fails or hits the physical Teff cap, the benchmark now attempts a bounded two-zone flux decomposition with fixed `logU_low = a + b log10([O III]5007/Hbeta)` and solved `Teff`, `logU_high`, and `weight_high`.
- Added `logU_high` and `weight_high` benchmark columns; they are populated only for two-zone fallback rows and printed as `nan` otherwise.
- Added `--no-proxy-twozone-on-fail` and `--proxy-twozone-max-nfev` for diagnostics/performance control.


## v0.3.74 — 2026-01-10

- Disabled the experimental strong-HeII/low-OIII two-zone proxy branch by default because it was slow and did not improve M 3-30 validation. It remains available with `--proxy-strong-heii-twozone`.
- Capped/non-converged high-HeII proxy rows now print `PIE_Teff=nan` by default rather than reporting the upper Teff bound as a physical solution. Use `--show-capped-teff` to display the numerical capped value for diagnostics.
- Clarified benchmark notes for high-HeII rows that require hotter solutions than the configured physical proxy cap.


## v0.3.73 — 2026-01-09

- Added a strong-HeII/low-OIII two-zone branch to the default flux-proxy PIE estimator.
- The new branch targets objects such as M 3-30, where a one-zone proxy can drive Teff to the physical cap because He II is strong while [O III]/Hbeta is modest.
- The OIII zone keeps the monotonic OIII-based logU closure, while the HeII zone solves a separate logU together with Teff.
- Added CLI options `--proxy-strong-heii-limit`, `--proxy-low-oiii-strong-heii-limit`, `--no-proxy-strong-heii-twozone`.

## v0.3.72 — 2026-01-08

- Added a default weak-He II detection threshold for the PIE flux-proxy benchmark: `He II 4686/Hbeta < 0.02` is treated as OIII-only.
- Restored the more stable v0.3.68-style default flux-proxy behavior by setting the He II hardness closure coefficient to zero by default and using the median He II proxy scale by default.
- Added `--proxy-heii-detection-limit` for controlling weak-He II treatment.
- Kept `--flux-logu-heii-c` and `--proxy-heii-scale-mode logfit` as explicit diagnostics for strong-HeII/two-ratio closure experiments.


# v0.3.71 — 2026-01-07

- Fixed the flux-proxy OIII-only Teff branch selection in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- For rows without He II, the proxy now selects the first low-temperature PIE crossing of the [O III]/Hbeta residual instead of the global minimum. This prevents multi-valued O++ responses from jumping to a hot branch, e.g. Hb 4 (S-knot).
- He II-detected rows still use the joint OIII+HeII proxy objective.


## v0.3.70 - PIE flux-proxy HeII hardness closure — 2026-01-06

- Updated `examples/benchmark_pie_line_ratio_dm90_apjs257.py` so the default PIE-derived flux-proxy estimator uses a piecewise logU closure:
  - HeII = 0: `logU = a + b log10([O III]5007/Hbeta)`.
  - HeII > 0: `logU = a + b log10([O III]5007/Hbeta) + c log10(1 + HeII4686/Hbeta)`.
- Added `--flux-logu-heii-c` with default `0.60`; set it to `0` to recover the older OIII-only closure for all objects.
- Added `--proxy-teff-max` with default `300000 K`; flux-proxy minima requiring hotter values are reported as capped/approximate rather than accepted as physically reliable stellar temperatures.
- Clarified benchmark output notes so the default flux-proxy mode remains a PIE-derived estimator using only observed [O III]/Hbeta and He II/Hbeta flux ratios, while avoiding unphysical very-hot solutions for high-HeII objects.


# v0.3.69 — 2026-01-06

- Refined the default PIE flux-proxy benchmark for high-He II objects.
- Added `--proxy-heii-scale-mode={logfit,median}` to `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- The default `logfit` mode calibrates the He II proxy scale as `log10(A_He2)=c+d log10(HeII/Hbeta)` instead of using one global median scale. This reduces bias in high-He II objects such as M 3-30 while keeping the default estimator dependent only on [O III]/Hbeta and He II/Hbeta flux ratios.
- Kept `--proxy-heii-scale-mode median` to reproduce the previous v0.3.68 behavior.


## v0.3.68 - Monotonic flux-logU closure default — 2026-01-05

- Corrected the default flux-ratio/proxy diagnostic logU closure so that higher `[O III]5007/Hbeta` gives higher `logU`.
- Changed the default closure from the previous negative-slope relation to `logU = -3.6393 + 0.21334 log10([O III]5007/Hbeta)`, preserving approximately the same normalization near `[O III]/Hbeta ≈ 10` while enforcing the physically expected monotonic trend.
- Added a runtime warning when users explicitly pass a negative `--flux-logu-b` slope.


## v0.3.67 - PIE-derived flux-proxy Teff estimator default — 2026-01-04

- Added a default `pie-proxy` benchmark mode for `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.
- The default estimator now derives `PIE_Teff` by fitting a calibrated one-zone PIE flux-proxy model to `[O III] 5007/Hbeta` and `He II 4686/Hbeta`.
- The default estimator does not use table13 ionic abundances or derived ionic fractions as Teff inputs, avoiding geometry-dependent shell/knot abundance effects.
- Kept `--estimator-mode flux-ratio` for the pure DM90 formula table and `--estimator-mode abundance-pie` for the older abundance-dependent physical diagnostic.

## v0.3.66 - Flux-ratio-only Teff/logU benchmark default — 2026-01-04

- Changed `examples/benchmark_pie_line_ratio_dm90_apjs257.py` default output to a flux-ratio-only estimator.
- The default Teff estimate now depends only on `[O III] 5007/Hbeta` and `He II 4686/Hbeta`, using the DM90 excitation formula.
- The default benchmark no longer uses table13 ionic abundances, derived ionic fractions, or `f(O++)` in the reported Teff estimate, avoiding geometry/aperture-dependent ion-fraction effects.
- Added `--estimator-mode abundance-pie` to recover the previous abundance-dependent PIE diagnostic table.
- Added configurable diagnostic closure coefficients `--flux-logu-a` and `--flux-logu-b` for `logU = a + b log10([O III]5007/Hbeta)`.

# v0.3.65 — 2026-01-03

- Added a DM90-calibrated logU relation mode to the ApJS 257, 58 PIE benchmark.
- The benchmark can now fit logU = a + b log10([O III]5007/Hbeta) by anchoring Teff to the DM90 excitation formula, then use the calibrated logU closure to derive OIII-only PIE Teff values.
- Added calibrated-logu handling for both zero- and positive-HeII benchmark rows while keeping independent-pie and DM90-logu diagnostic modes available.


# v0.3.64 — 2026-01-03

- Reverted the benchmark default away from the DM90-anchored all-row calibration.
- Positive-He II rows now use the independent one-zone PIE two-line solver by default; DM90 is shown only as a comparison value.
- Zero-He II rows remain included by default but are marked degenerate unless an explicit conditional mode is requested.
- Kept `--positive-heii-mode dm90-logu` and `--zero-heii-mode dm90-logu` as calibration diagnostics only.


# v0.3.63 — 2026-01-02

- Updated `examples/benchmark_pie_line_ratio_dm90_apjs257.py` so the default benchmark is internally consistent for zero- and positive-He II rows.
- Added `--positive-heii-mode {dm90-logu,independent-pie}`. The default `dm90-logu` anchors `PIE_Teff` to the empirical DM90 Teff for positive-He II rows as well, then solves the PIE `logU` from `[O III] 5007/Hbeta`.
- Kept the previous experimental independent one-zone two-line PIE fit available with `--positive-heii-mode independent-pie`.
- Added a note that the default benchmark is a DM90-anchored PIE logU calibration, not an independent PIE Teff replacement.


# v0.3.62 — 2026-01-02

- Changed the default zero-He II handling in `examples/benchmark_pie_line_ratio_dm90_apjs257.py` to `--zero-heii-mode dm90-logu`.
- In the new default mode, rows with He II 4686/Hbeta = 0 use the empirical DM90 Teff as a temperature anchor and solve the PIE logU required to reproduce [O III] 5007/Hbeta.
- This provides a DM90-anchored benchmark logU for OIII-only objects without pretending that OIII/Hbeta alone gives an independent Teff/logU solution.
- Kept `--zero-heii-mode degenerate`, `upper-limit`, and `fixed-logu` as diagnostic modes.


# v0.3.61 — 2026-01-01

- Changed the ApJS 257, 58 PIE line-ratio benchmark zero-He II default handling.
- Objects with missing or zero He II 4686 are still included by default, but the benchmark no longer reports a single PIE_Teff/logU for them by default.
- The default status is now `zero_HeII_degenerate`, because [O III] 5007/Hbeta alone cannot determine both Teff and logU in the PIE inverse problem.
- Kept `--zero-heii-mode upper-limit` and `--zero-heii-mode fixed-logu` as explicitly conditional diagnostic modes.


# v0.3.60 — 2025-12-31

- Changed zero-He II handling in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`: zero or missing He II 4686 rows are now treated by default as He II non-detections with a configurable He II/Hbeta upper-limit target, and the same PIE line-ratio solver solves both `Teff` and `logU`.
- Added `--zero-heii-mode upper-limit|fixed-logu` and `--zero-heii-upper-hbeta`; `fixed-logu` preserves the older conditional OIII-only diagnostic.
- Updated benchmark notes/status labels so zero-HeII rows are no longer described as fixed-logU results in the default mode.


## v0.3.59 — 2025-12-31

- Fixed the zero-HeII conditional OIII-only PIE branch selector in
  `examples/benchmark_pie_line_ratio_dm90_apjs257.py`.  The softest-branch
  mode now chooses the first low-temperature PIE crossing of the required
  O++ fraction instead of accepting near-exact grid hits on hotter branches.
  This avoids non-physical branch jumps for rows such as Hb 4 (S-knot) and
  M 1-32 when He II 4686 is absent.
- Clarified benchmark wording: zero-HeII rows use a conditional OIII-only PIE
  solve at fixed logU, not a DM90-style empirical OIII-only calibration.


## v0.3.57 — 2025-12-30

- Made zero-He II rows included by default in `examples/benchmark_pie_line_ratio_dm90_apjs257.py`; use `--no-include-zero-heii` to restrict to positive-He II rows.
- Added OIII/Hbeta and required `f(O++)` diagnostic columns to the ApJS PIE-vs-DM90 benchmark so OIII-only fixed-logU rows can be inspected directly.
- Clarified that zero-He II PIE temperatures are conditional fixed-logU OIII-only fallback values, not full two-ratio Teff/logU solutions.


## v0.3.55 — 2025-12-29

- Added `--include-zero-heii` to `examples/benchmark_pie_line_ratio_dm90_apjs257.py`. The benchmark can now list objects with missing or zero He II 4686 by treating `He II 4686/Hbeta = 0` for the DM90 EC calculation.
- Zero-HeII rows are reported as `zero_HeII_no_unique_PIE` instead of forcing a one-zone PIE Teff/logU solution, because [O III]/Hbeta alone leaves Teff and logU degenerate and He II=0 is an upper-limit/non-detection constraint rather than a positive second line-ratio constraint.
- Added `HeII/Hb` and `status` columns to the ApJS benchmark output so positive-HeII fits and zero-HeII DM90-only rows can be distinguished clearly.

## v0.3.54 — 2025-12-28

- Updated `examples/pie_teff_logu_from_o_he.py` to use the PB 6 table6 [O III] CEL temperature, `Te=14220 K`, for the line-ratio benchmark instead of the older hard-coded `11300 K` value. This makes the standalone PB 6 example consistent with `benchmark_pie_line_ratio_dm90_apjs257.py` for the same line ratios, density, and ionic-ICF abundances.
- Added an explicit printed `adopted Te` line in the standalone example and documented that the line-ratio PIE result depends on the adopted electron temperature because [O III] 5007 is a collisionally excited line.


# v0.3.53 — 2025-12-27

- Refactored the PIE [O III]/He II line-ratio solver documentation and diagnostics around physically supplied abundances.
- Added `abundance_mode="ionic_icf"` support to `pie.solve_teff_logu_from_o3_he2_lines(...)`; when O+, O++, He+, and He++ are supplied, it derives `He/H = He+ + He++` and `O/H = (O+ + O++) * (He/He+)**(2/3)`.
- The [O III] required ionic abundance path now prefers the public `diagnostics.calc_abundance("o_iii", ...)` interface when available, with an emissivity-ratio fallback for tests and custom overrides.
- Updated `examples/pie_teff_logu_from_o_he.py` to use PB 6 ionic abundances and the classical oxygen ICF in the clean line-ratio example, instead of target-fraction auto abundance.
- Updated the ApJS 257, 58 benchmark default abundance mode to use table13 ionic abundances (`He/H=He+ + He++`, classical oxygen ICF) and kept target-fraction auto mode only as an explicit diagnostic.


# v0.3.52 — 2025-12-27

- Added auto-abundance support to `pie.solve_teff_logu_from_o3_he2_lines(...)`: callers may pass `abundance_mode="auto"` with `o_h=None` and/or `he_h=None`, and the solver infers the missing abundance from the observed line ratio and target emitting-ion fraction before solving Teff/logU.
- Updated `examples/pie_teff_logu_from_o_he.py` so the clean default line-ratio example no longer requires a manually supplied `He/H=0.24`; the fixed He-rich case is now printed only with `--include-he-rich-sensitivity`.
- Updated `examples/benchmark_pie_line_ratio_dm90_apjs257.py` with `--o-h-mode auto` and `--he-h-mode auto` defaults for DM90-like comparisons, while retaining `table13` and `fixed` modes for abundance-sensitivity checks.


# v0.3.51 — 2025-12-26

- Added explicit abundance-mode controls to `examples/benchmark_pie_line_ratio_dm90_apjs257.py`:
  `--o-h-mode table13|fixed`, `--o-h-fixed`, `--he-h-mode table13|fixed`, and `--he-h-fixed`.
- The benchmark now prints the active abundance mode and labels fixed-abundance runs as diagnostic sensitivity tests.
- Added a commented PB 6 command showing how to reproduce the same abundance assumptions as the He-rich diagnostic example in `pie_teff_logu_from_o_he.py`.
- Kept the default benchmark behavior unchanged: object-specific `table13.dat` CEL O/H and ORL He/H remain the physically preferred default.


## v0.3.50 — 2025-12-25

- Updated the ApJS 257, 58 PIE line-ratio benchmark example comments to use local `table4.dat table6.dat table13.dat` filenames rather than `/path/to/...` placeholders.
- Added explicit CDS/VizieR machine-readable table links to `benchmark_pie_line_ratio_dm90_apjs257.py`.
- Documented that the PB 6 benchmark uses object-specific `He/H` from `table13.dat`, so its result is not expected to match the separate `He/H=0.24` diagnostic sensitivity example exactly.


## v0.3.49 — 2025-12-24

- Renamed the PB 6 He-rich line-ratio example block to `One-zone blackbody PIE line-ratio solve: abundance-feasible He-rich case` and labeled `He/H = 0.24` as a diagnostic sensitivity value only.
- Updated `examples/pie_teff_logu_from_o_he.py` so the clean default output emphasizes the DM90 benchmark and the PIE line-ratio solver; the O/He ionic-fraction one-zone/two-zone diagnostics remain available with `--include-ionic-diagnostics`.
- Added `examples/benchmark_pie_line_ratio_dm90_apjs257.py`, which reads external Danehkar (2021) `table4.dat`, `table6.dat`, and `table13.dat` files and benchmarks the one-zone blackbody PIE line-ratio solver against the DM90 EC--Teff scale across objects with both [O III] 5007 and He II 4686.
- Expanded the documentation to state that high-excitation nebulae with very large He II 4686/Hbeta are strongly controlled by the adopted He/H abundance, and that the solver reports the minimum He/H required before solving for Teff and logU.


## v0.3.48 — 2025-12-23

- Added abundance-feasibility diagnostics to `pie.solve_teff_logu_from_o3_he2_lines(...)`, including required ionic fractions, minimum `O/H` and `He/H`, maximum line/Hbeta ratios for all of the element in the emitting ion, and explicit infeasibility reasons when `f_required > 1`.
- Updated `examples/pie_teff_logu_from_o_he.py` to print the new feasibility diagnostics and an illustrative He-rich line-ratio sensitivity case.
- Updated Markdown/Sphinx/LaTeX docs and added regression tests for line-ratio feasibility reporting.


## v0.3.47 — 2025-12-22

- Added `pie.solve_teff_logu_from_o3_he2_lines(...)`, a DM90-like one-zone PIE line-ratio inverse solver for `[O III] 5007/Hbeta` and `He II 4686/Hbeta`.
- Added the public `TeffLogULineRatioSolution` result dataclass with observed/model line ratios, required/model O++ and He++ fractions, emissivities, residuals, and solver diagnostics.
- Kept `pie.solve_teff_logu_twozone_from_o_he(...)` as an O/He ionic-fraction diagnostic and updated documentation to state explicitly that it is not calibrated to reproduce the DM90 EC--Teff scale.
- Updated `examples/pie_teff_logu_from_o_he.py` so it prints the DM90 empirical benchmark, the new PIE line-ratio solver result, and the separate O/He ionic-fraction diagnostics.
- Added regression tests for the line-ratio solver using emissivity overrides and updated package/Sphinx version metadata to `0.3.47`.


## v0.3.46 — 2025-12-21

- Raised the default `teff_bounds` upper limit in the O/He PIE Teff/logU inverse diagnostics from 300,000 K to 600,000 K, so PB 6-like Dopita--Meatheringham emission-line temperatures are not artificially excluded.
- Updated `examples/pie_teff_logu_from_o_he.py` to use `teff_bounds=(30000.0, 600000.0)` and a denser two-zone Teff sampling for the DM90 comparison.
- Added regression coverage verifying that the default O/He Teff/logU bounds now include the PB 6 DM90 benchmark temperature.


## v0.3.45 — 2025-12-20

- Clarified the distinction between stellar-spectrum Teff values and Dopita--Meatheringham emission-line EC--Teff values in the PIE Teff/logU example and documentation.
- Updated `examples/pie_teff_logu_from_o_he.py` to print the PB 6 DM90 emission-line benchmark (`EC=11.9355422`, `Teff=3.93737e5 K`) before the PIE O/He ionic-fraction diagnostics.
- Added a regression test for the PB 6 DM90 EC--Teff benchmark and updated package metadata to `0.3.45`.

## v0.3.44 — 2025-12-19

- Added solver-derived representative selection modes to `pie.solve_teff_logu_twozone_from_o_he(...)`: `representative="softest"`/`"minimum_teff"`, `representative="regularized"`, and `representative="nearest_guess"`.
- The two-zone O/He diagnostic now reports `selection_method`, `selection_score`, `teff_bb_softest`, `teff_bb_regularized`, and `teff_bb_nearest_guess`, allowing a single Teff to be selected without using an empirical Teff value.
- Updated `examples/pie_teff_logu_from_o_he.py` to use the softest valid two-zone Teff as the default solver-derived representative and to print both softest and regularized Teff diagnostics.
- Added regression tests for the v0.3.44 two-zone representative-selection behavior and updated package metadata to `0.3.44`.


## v0.3.43 — 2025-12-18

- Added `pie.solve_teff_logu_twozone_from_o_he(...)`, a two-zone blackbody PIE Teff/logU family diagnostic for adjacent O/He ionic abundances.
- Added the public `TeffLogUTwoZoneDiagnostic` result dataclass, including representative `Teff_BB`, `logU_low`, `logU_high`, high-zone weight, effective single-number logU summaries, sampled Teff range, residuals, and family diagnostics.
- Updated `examples/pie_teff_logu_from_o_he.py` to print both the one-zone inverse solve and the new two-zone diagnostic.
- Added regression tests for the two-zone O/He diagnostic and updated package/Sphinx version metadata to `0.3.43`.

## v0.3.42 — 2025-12-17

- Improved `pie.solve_teff_logu_from_o_he(...)` to fit `Teff` and `logU` simultaneously with the existing bounded two-variable least-squares helper instead of forcing an exact He match at each trial `Teff`.
- For cases with no exact one-zone blackbody solution, the returned result is now the true bounded least-squares compromise between the O and He adjacent-stage constraints.
- Updated the Teff/logU solver diagnostic test to require the new direct optimizer method.


## v0.3.41 — 2025-12-16

- Added `pie.solve_teff_logu_from_o_he(...)`, a robust one-zone blackbody PIE inverse solver that fits blackbody-equivalent `Teff` and `logU` from adjacent O/He ionic abundances: `O++/(O+ + O++)` and `He++/(He+ + He++)`.
- Added the public `TeffLogUSolution` result dataclass with observed/model ionic fractions, residuals, success flag, full O/He ion-fraction dictionaries, and solver diagnostics.
- Implemented a nested bounded solver that fits `logU` for each trial `Teff` and refines `Teff` without requiring a precomputed grid; it uses the existing Verner/photoionization and recombination/collisional PIE atomic-data machinery.
- Added `examples/pie_teff_logu_from_o_he.py`, documentation snippets, and regression tests for synthetic recovery plus the PB 6-style user-call shape.
- Updated package/Sphinx version metadata to `0.3.41`.


## v0.3.40 — 2025-12-15

- Renamed the documentation subsection `Classical ICFs` to `Ionization correction factors` in the Markdown/Sphinx and LaTeX user guides.
- Fixed a LaTeX typo in the PIE global-ICF documentation where `\begin{lstlisting}` had lost its leading backslash.
- Expanded the ICF documentation with deterministic and Monte Carlo examples showing the recommended `scheme="pie"` workflow: solve once with `icf.calc_icfs(..., scheme="pie")`, then reuse `icf_result` in `calc_element_abundance`, `calc_total_abundances`, and `calc_total_abundances_mc`.
- Added `examples/pie_mcmc_icf_abundance.py`, a runnable PIE ICF Monte Carlo abundance-propagation example that prints input ionic abundances, PIE ICFs, and total elemental abundances with lower/upper confidence limits.
- Updated examples documentation and package/Sphinx version metadata to `0.3.40`.

## v0.3.39 — 2025-12-14

- Added `scheme="pie"` support to `icf.calc_element_abundance(...)`, `icf.calc_total_abundances(...)`, `icf.calc_element_abundance_mc(...)`, and `icf.calc_total_abundances_mc(...)` through a required/reused `icf_result` argument.
- PIE abundance application now uses a precomputed global `icf.calc_icfs(..., scheme="pie")` result instead of rerunning the PIE solver for each element.
- Added Monte Carlo support for applying precomputed PIE ICF sample rows from `icf.calc_icfs(..., scheme="pie", error_method="mc", return_samples=True)` to ionic-abundance samples.
- Documented that PIE is a global ICF solution: solve once, reuse `icf_result` for all elements and for total-abundance workflows.
- Added regression tests for deterministic and MC PIE `icf_result` reuse in element and total abundance helpers.
- Updated package/Sphinx version metadata to `0.3.39`.

## v0.3.38 — 2025-12-13

- Investigated the slow `icf.calc_icfs(..., error_method="mc")` path for algebraic `scheme="classic"` and `scheme="DMS14"`; the bottleneck was a Python loop that rebuilt full per-sample public ICF result objects for every Monte Carlo draw.
- Added a vectorized algebraic Monte Carlo backend for `classic` and `DMS14` ICF factors. The new path samples O/He/S inputs once as NumPy arrays and evaluates the common ICF formulae for all samples at once.
- Kept the older per-sample implementation as a fallback for unusual input combinations, while the normal high-level `calc_icfs` workflow now reports `diagnostics["mc_backend"] == "vectorized_algebraic"`.
- Preserved `return_samples=True` support by materializing sample rows only after the vectorized arrays have been computed.
- Added regression tests for the vectorized classic and DMS14 MC paths, including Cl and Fe coverage for the classical scheme.
- Updated package/Sphinx version metadata to `0.3.38`.


## v0.3.37 — 2025-12-12

- Extended the unified `icf.calc_icfs(...)` algebraic interface with explicit `s_plus` and `s_plusplus` inputs, plus `s_plus_err` and `s_plusplus_err` for Monte Carlo propagation.
- Changed `icf.calc_icfs(scheme="classic")` so classical/L00 `icf(Cl)` is returned only when real sulfur information is supplied, because the Liu et al. (2000) chlorine correction is `ICF(Cl)=S/S++`.
- Added regression tests confirming that classic `Cl` is skipped without sulfur inputs, returned when `s_plus` and `s_plusplus` are provided, and sampled correctly with `error_method="mc"`.
- Updated the user guides to document the sulfur requirement for classical Cl and to show `s_plus`/`s_plusplus` in the unified `calc_icfs` example.
- Updated package/Sphinx version metadata to `0.3.37`.

## v0.3.36 — 2025-12-12

- Added high-level `icf.calc_icfs(...)`, a unified ICF dispatcher supporting `scheme="classic"`, `scheme="DMS14"`, and `scheme="pie"`.
- For `scheme="pie"`, `icf.calc_icfs(...)` delegates to `pie.calc_icfs(...)`, defaults to `solver="cpp"`, supports `error_method="mc"`, and uses the optimized PIE `mc_mode="solution_resample"` path by default. `teff` and `ne` are required, while `te` defaults to `10000 K` when omitted.
- For `scheme="classic"` and `scheme="DMS14"`, `icf.calc_icfs(...)` computes algebraic ICF factors directly from the O+/O++ and He+/He++ ionization constraints, with optional fast Monte Carlo propagation of O/He input errors.
- Added top-level `ct.calc_icfs` export, documentation examples, and regression tests for deterministic, Monte Carlo, and PIE-delegation behavior.
- Updated package/Sphinx version metadata to `0.3.36`.

## v0.3.35 — 2025-12-11

- Added Fe/ITL94 support to `chianti_tools.icf`: `calc_fe_abundance(...)`, `calc_element_abundance("Fe", ..., scheme="classic"|"ITL94")`, and Monte Carlo propagation through `calc_element_abundance_mc` / `calc_total_abundances_mc`.
- Implemented the Danehkar (2021) Appendix A Eq. (A14) / Izotov, Thuan & Lipovetsky (1994) Fe ICF, `Fe/H = Fe++ * [1.25 * (O/O+)]`, based on Stasińska (1990) photoionization models.
- Added Fe ion-label normalization aliases including `Fe++`, `Fe^2+`, `Fe III`, `fe_iii`, and related forms.
- Added representative [Fe III] CEL entries to the PB 6 CEL abundance examples and included `Fe^2+/H`, `icf(Fe)` and `Fe/H` ITL94 rows in `pb6_mcmc_abundance_classic_dms14.py` / all-object table13-style output when Fe2+ data are available.
- Added a table11-based Fe2+ fallback for the table13-style workflow so Fe rows can be produced for objects where direct table4 [Fe III] recalculation is incomplete.
- Updated package/Sphinx version metadata to `0.3.35`.

## v0.3.34 — 2025-12-10

- Added `--propagate-te-ne-errors` to `examples/pb6_mcmc_cel_ionic_abundances.py`, `examples/pb6_mcmc_abundance_analysis_dm14.py`, and `examples/pb6_mcmc_abundance_classic_dms14.py`.
- Changed the default PB 6/table13-style ionic-abundance MC behavior to hold Te and ne fixed at the central table6/table7/table8 values, so ionic-abundance uncertainties are driven by line-flux errors only, matching the uncertainty convention described in Danehkar (2021).
- Kept the previous Te/ne diagnostic-sampling behavior available with `--propagate-te-ne-errors`.
- Updated `examples/table13_mcmc_abundance_classic_dms14_all_objects.py` to pass through `--propagate-te-ne-errors` when requested. With the new default fixed-Te/ne mode, all-object runs no longer fail only because an auroral diagnostic line such as [O III] 4363 is absent for a subcomponent.
- Added CDS/VizieR data-record links to the comments/docstrings of `pb6_mcmc_abundance_analysis_dm14.py` and `pb6_mcmc_abundance_classic_dms14.py`.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the fixed-Te/ne default and new propagation flag.


## v0.3.33 — 2025-12-09

- Added `examples/table13_mcmc_abundance_classic_dms14_all_objects.py`, a batch wrapper that reads all unique `PNG|Name` object pairs from `table13.dat`, runs the classic+DMS14 table-style MCMC abundance workflow for each object, and writes the combined pipe-separated table to a text file.
- The new script reuses `examples/pb6_mcmc_abundance_classic_dms14.py` for the per-object calculation, forwards the same MCMC/solver/source options, and supports `--out`, `--max-objects`, `--continue-on-error`, `--no-header`, and deterministic per-object seed increments.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the all-objects table13 batch-output example.


## v0.3.32 — 2025-12-08

- Added `examples/pb6_mcmc_abundance_classic_dms14.py`, a PB 6 combined CEL+RL abundance Monte Carlo example that prints pipe-separated rows in the same column style as Danehkar (2021) `table13.dat`.
- The new table-style example computes representative ionic abundance rows, classical/KB94-WL07-L00 ICF rows, DMS14 model-grid ICF rows, total abundance rows, and selected ORL/CEL ADF rows in one output.
- The script uses `scheme="classic"` and `scheme="DMS14"` side by side, including MCMC propagation of ICF samples via `icf.calc_total_abundances_mc(...)` and direct sample-array formulas for table13-style ORL C, N, and O comparisons.
- Added `--header` and `--notes` options for table-style output and explanatory notes, while keeping the default output close to machine-readable `table13.dat` rows.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the new classic+DMS14 table-output example.


## v0.3.31 — 2025-12-07

- Added `examples/pb6_mcmc_abundance_analysis_dm14.py`, a DMS14 variant of the combined PB 6 CEL+RL abundance post-processing workflow.
- The new example keeps the same representative CEL and RL ionic-abundance Monte Carlo samples used by `pb6_mcmc_abundance_analysis.py`, but propagates total abundances and abundance ratios with `icf.calc_total_abundances_mc(..., scheme="DMS14")`.
- Updated the DMS14 combined workflow comments, printed labels, table13 comparison mapping, and notes so they refer to Delgado-Inglada, Morisset & Stasińska (2014) model-grid ICFs rather than classical/KB94 totals.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the new DMS14 abundance-analysis example.


## v0.3.30 — 2025-12-06

- Added `examples/pn_icf_abundance_workflow_dms14.py`, a Delgado-Inglada, Morisset & Stasińska (2014) PN ICF workflow using `scheme="DMS14"` instead of the classical/KB94 scheme.
- The new PN DMS14 workflow documents the DMS14 ionization variables `omega = O++/(O+ + O++)` and `upsilon = He++/(He+ + He++)`, prints elemental abundances and abundance ratios, and reports DMS14 validity warnings.
- Added `examples/pb6_mcmc_cel_ionic_abundances_dms14.py`, a PB 6 CEL ionic-abundance Monte Carlo workflow that propagates representative ionic-abundance samples into DMS14 elemental abundances with `icf.calc_total_abundances_mc(..., scheme="DMS14")`.
- The PB 6 DMS14 example keeps the existing CEL abundance MC stage, then performs algebraic DMS14 ICF sample propagation without running another CEL population solver.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the new DMS14 workflow examples.


## v0.3.29 — 2025-12-05

- Added Delgado-Inglada, Morisset & Stasińska (2014) model-grid optical ICFs to `chianti_tools.icf` with `scheme="DMS14"`.
- Added `icf.calc_dms14_abundance(...)` and made `icf.calc_element_abundance(..., scheme="DMS14")`, `calc_total_abundances(..., scheme="DMS14")`, and the Monte Carlo ICF helpers dispatch through the DMS14 implementation.
- Implemented the DMS14 ICFs for He, O, N, Ne, S, Cl, Ar, and C, plus ratio helpers for `N/O`, `Ne/O`, and `C/O`, using the published `omega = O++/(O+ + O++)` and `upsilon = He++/(He+ + He++)` variables.
- Compared the DMS14 branch in the (non-public) IDL proEQUIB packge with the published paper and implemented the published coefficients, and the single-ion chlorine branch follows the published dependence on `omega`.
- Extended ion-key normalization for additional compact/roman ionic labels used by the DMS14 helpers.
- Updated the Markdown/Sphinx and LaTeX documentation with `scheme="DMS14"` examples and added regression tests for the DMS14 formulas.
- Updated package/Sphinx version metadata to `0.3.29`.

## v0.3.28 — 2025-12-04

- Confirmed and documented that `pie.calc_ion_fractions(...)` accepts common ion-label aliases for spectroscopic stages, including `"O III"`, `"o iii"`, `"o_iii"`, `"O-III"`, `"OIII"`, and `"o3"`.
- Added regression tests showing that these aliases return the same one-zone PIE ion fraction for O III.
- Added parser coverage showing that the same alias conventions work for all oxygen stages O I through O IX, including compact numeric forms `o1` through `o9`.
- Updated the `calc_ion_fractions(...)` docstring and the Markdown/Sphinx and LaTeX user guides in the PIE ion-fraction subsection.
- Updated package/Sphinx version metadata to `0.3.28`.

## v0.3.27 — 2025-12-03

- Fixed `docs/generate_doc_outputs.py` so figure examples that end with `raise SystemExit(main())` no longer stop the documentation-output generator when they return status 0.
- This fixes the generator stopping after `examples/o_cie_ion_fractions_plot.py` and not reaching `examples/o_pie_ion_fractions_plot.py`; `oxygen_pie_ion_fractions.png` and `oxygen_pie_ion_fractions.eps` are now generated in `docs/generated/`.
- Added regression coverage for successful `SystemExit(0)` handling in figure jobs.
- Updated package/Sphinx version metadata to `0.3.27`.

## v0.3.26 — 2025-12-03

- Updated `docs/generate_doc_outputs.py` so it also runs `examples/o_pie_ion_fractions_plot.py` and collects `oxygen_pie_ion_fractions.png` and `oxygen_pie_ion_fractions.eps` into `docs/generated/`.
- Updated the Markdown/Sphinx and LaTeX user guides in `Ionic and Elemental Abundances -> PIE ICFs and ion fractions` to document the oxygen PIE plotting example and to include the generated figure (`.png` for Markdown/Sphinx and `.eps` for LaTeX).
- Added regression coverage for the documentation-output generator list output so the new PIE figure job is included alongside the existing generated example figures.
- Updated package/Sphinx version metadata to `0.3.26`.


## v0.3.25 — 2025-12-03

- Updated `examples/o_pie_ion_fractions_plot.py` so the bottom-panel effective-temperature grid now uses `Teff=30000...300000 K` with step `10000 K` instead of `50000...250000 K` with step `20000 K`.
- Kept the top-panel `log U` grid unchanged at `-6...4` with step `0.1`, and kept the bottom panel fixed at `te=10000 K`, `ne=1000 cm^-3`, and `logU=-3`.
- Updated the help text, `examples/README.md`, package/Sphinx version metadata, and regression tests for the revised two-panel oxygen PIE ion-fraction plotting example.


## v0.3.24 — 2025-12-02

- Updated `examples/o_pie_ion_fractions_plot.py` from a one-panel logU plot to a two-panel PIE ion-fraction figure.
- The top panel now plots oxygen ion fractions versus `log U` using the default range `-6...4` with step `0.1` at fixed `te=10000 K`, `ne=1000 cm^-3`, and `teff=100000 K`.
- The bottom panel plots oxygen ion fractions versus blackbody effective temperature using `Teff=50000...250000 K` with step `20000 K` at fixed `te=10000 K`, `ne=1000 cm^-3`, and `logU=-3`.
- Added command-line options `--teff-min`, `--teff-max`, `--teff-step`, and `--logu` while preserving output filenames `oxygen_pie_ion_fractions.png` and `oxygen_pie_ion_fractions.eps`.
- Updated `examples/README.md`, package/Sphinx version metadata, and regression tests for the two-panel PIE plotting example.


## v0.3.23 — 2025-12-01

- Added `examples/o_pie_ion_fractions_plot.py`, a one-panel plotting example for oxygen photoionization-equilibrium ion fractions versus `log U`.
- The example evaluates `pie.calc_ion_fractions("O", ...)` on a default `logU=-5...5` grid with step `0.1`.
- The default physical conditions are `te=10000 K`, `ne=1000 cm^-3`, and `teff=100000 K`, with `solver="cpp"` following the package PIE backend fallback behavior.
- The example plots all oxygen stages from `O I` through `O IX` and saves both `oxygen_pie_ion_fractions.png` and `oxygen_pie_ion_fractions.eps` by default.
- Added command-line options for the PIE atomic-data root, output filenames, `logU` range/step, `te`, `ne`, `teff`, and solver backend.
- Updated `examples/README.md` to list and describe the new oxygen PIE ion-fraction plotting example.
- Updated package/Sphinx version metadata to `0.3.23` and added regression tests for the new example script.

## v0.3.21 — 2025-11-30

- Fixed Sphinx sidebar behavior so `chianti-tool api reference` is not forced closed when viewing `api_reference.html`.
- Kept the landing page behavior where `chianti-tools user guide` is expanded by default while `chianti-tool api reference` and `chianti-tools validation report` remain collapsed.
- Added a local `.. contents:: Module groups` block at the top of `docs/sphinx/api_reference.rst` so the API page shows its grouped module table directly.
- Preserved grouped API sections for `chianti_tools`, `chianti_tools.cel`, `chianti_tools.rc`, `chianti_tools.ext`, `chianti_tools.cie`, `chianti_tools.diagnostics`, `chianti_tools.icf`, `chianti_tools.xray`, `chianti_tools.io`, `chianti_tools.atom`, `chianti_tools.solver`, `chianti_tools.emissivity`, and `chianti_tools.convert`.
- Added regression tests for the API-reference sidebar expansion behavior and local contents block.

## v0.3.20 — 2025-11-29

- Fixed a Sphinx configuration import failure in `docs/sphinx/conf.py` when `generate_api_reference.py` was not importable through the normal Python module search path.
- Changed the API-reference generator import to load `docs/sphinx/generate_api_reference.py` by absolute file path with `importlib.util.spec_from_file_location`.
- This allows `make html` / `sphinx-build` to evaluate `conf.py` regardless of the current working directory used by Sphinx.
- Updated Sphinx release metadata to `0.3.20`.
- Added a regression test for the configuration-loading path.


## v0.3.19 — 2025-11-28

- Reworked the Sphinx API reference so public functions/classes are grouped under explicit module headings instead of appearing as one ungrouped autodoc list.
- Added `docs/sphinx/generate_api_reference.py`, which scans the public API in `src/chianti_tools` and regenerates `docs/sphinx/api_reference.rst`.
- The generated API reference groups entries under `chianti_tools`, `chianti_tools.cel`, `chianti_tools.rc`, `chianti_tools.ext`, `chianti_tools.cie`, `chianti_tools.diagnostics`, `chianti_tools.icf`, `chianti_tools.xray`, `chianti_tools.io`, `chianti_tools.atom`, `chianti_tools.solver`, `chianti_tools.emissivity`, and `chianti_tools.convert`.
- Updated `docs/sphinx/conf.py` so the grouped API reference is regenerated automatically during Sphinx builds.
- Reduced duplicate-object warnings caused by the previous top-level autodoc layout.
- Added tests confirming the requested module sections are generated in the expected order.


## v0.3.18 — 2025-11-28

- Updated the Sphinx sidebar subtitle to `Plasma Diagnostic and Analysis Tools for the CHIANTI Atomic Database`.
- Added `docs/sphinx/api_reference.rst` and added `chianti-tool api reference` to the main Sphinx contents after `chianti-tools user guide` and before `chianti-tools validation report`.
- Moved API autodoc content out of the landing `index.rst` into the new API reference page.
- Added custom Sphinx sidebar JavaScript in `docs/sphinx/_static/custom.js` to keep the user guide expanded on the landing page while API reference and validation report remain collapsed by default.
- Added tests for the updated subtitle, API page placement, and sidebar behavior.


## v0.3.18 — 2025-11-27

- Updated the Sphinx sidebar subtitle to `Plasma Diagnostic and Analysis Tools for the CHIANTI Atomic Database`.
- Added `docs/sphinx/api_reference.rst` and added `chianti-tool api reference` to the main Sphinx contents after `chianti-tools user guide` and before `chianti-tools validation report`.
- Moved API autodoc content out of the landing `index.rst` into the new API reference page.
- Added custom Sphinx sidebar JavaScript in `docs/sphinx/_static/custom.js` to keep the user guide expanded on the landing page while API reference and validation report remain collapsed by default.
- Added tests for the updated subtitle, API page placement, and sidebar behavior.


## v0.3.17 — 2025-11-27

- Changed the Sphinx sidebar subtitle from `Atomic data tools for nebular and X-ray plasma diagnostics` to `Plasma Diagnostic Tools for the CHIANTI Atomic Database`.
- Updated the Sphinx subtitle regression test.


## v0.3.16 — 2025-11-27

- Added a custom Sphinx CSS file, `docs/sphinx/_static/custom.css`, to display a short subtitle below the sidebar logo.
- Updated `docs/sphinx/conf.py` to load `custom.css` through `html_css_files`.
- Added the initial sidebar subtitle text: `Atomic data tools for nebular and X-ray plasma diagnostics`.
- Added a regression test for the sidebar subtitle CSS wiring.


## v0.3.15 — 2025-11-26

- Made `--root` optional in `examples/benchmark_cie_methods.py`, matching the behavior of `examples/o_cie_ion_fractions_plot.py`.
- The CIE benchmark example now uses the configured/default CHIANTI root when `--root` is omitted, while keeping `--root /path/to/chianti` as an override.
- Updated benchmark example command comments and documentation to show the no-`--root` usage first.
- Updated `docs/generate_doc_outputs.py` so `examples/o_cie_ion_fractions_plot.py` generates `oxygen_cie_ion_fractions.png` and `oxygen_cie_ion_fractions.eps` in `docs/generated/`.
- Added the oxygen CIE ion-fraction figure to the `CIE ion fractions from chianti.ioneq` subsection of the Markdown/Sphinx guide using the generated PNG.
- Added the same figure and caption to the LaTeX guide using the generated EPS.
- Added/updated tests for benchmark optional-root behavior and the new documentation figure-generation job.


## v0.3.14 — 2025-11-25

- Made `--root` optional in `examples/o_cie_ion_fractions_plot.py`.
- The oxygen CIE plotting example now uses the configured default CHIANTI root when `--root` is omitted.
- Updated Markdown/Sphinx and LaTeX docs to show `python examples/o_cie_ion_fractions_plot.py` as the default command and document `--root` as an override.
- Updated the regression test for the oxygen CIE plotting example.


## v0.3.13 — 2025-11-25

- Added `examples/o_cie_ion_fractions_plot.py` to plot oxygen CIE ion fractions for all O ions in a two-panel figure.
- The top panel plots `method="chianti"` oxygen ion fractions versus temperature.
- The bottom panel plots `method="fit"` oxygen ion fractions versus temperature.
- The example saves both PNG and EPS output by default:
  `oxygen_cie_ion_fractions.png` and `oxygen_cie_ion_fractions.eps`.
- Updated Markdown/Sphinx and LaTeX docs to mention the new oxygen CIE plotting example.
- Added a small regression test for the new example script.


## v0.3.12 — 22025-11-24

- Removed bulky `tests/data/ioneq_versions` CHIANTI 6--11 `chianti.ioneq` fixtures from the source tree.
- Removed the dedicated `test_v0309_cie_ioneq.py` compatibility test that depended on those fixtures.
- Simplified CIE fit-method tests so they no longer depend on bundled CHIANTI `ioneq` test data.
- Kept runtime support for `cie.read_ioneq(...)` and `method="chianti"` unchanged; users can still test/benchmark against their local CHIANTI data trees.


## v0.3.11 — 2025-11-23

- Corrected CIE example comments and documentation so multi-word ion labels are shell-quoted.
- Updated `examples/benchmark_cie_methods.py` examples to use `"O III"` and `"Fe XVII"`.
- Updated `examples/cie_ion_fraction.py` examples to quote `"O III"`, `"o_iii"`, and `"Fe XVII"`.
- Updated Markdown/Sphinx and LaTeX documentation to match the corrected command-line examples.

## v0.3.10 — 2025-11-22

- Added project-root `atomic/` folder with compact atomic rate-fit data used by the optional fit-based CIE solver.
- Added `atomic/README.md` describing the `col`, `auger`, `rec`, and `die` data folders and their literature sources.
- Removed `atomic/rec/Badnell_2006_ApJS_167_334.pdf` from the package tree; only compact data files are kept.
- Extended `cie.calc_ion_fraction(...)` / `ct.calc_cie_fraction(...)` with `method="chianti"` as the default and `method="fit"` / `"analytic"` as an optional rate-fit CIE solver.
- The fit-based CIE solver uses Voronov (1997) collisional ionization, Badnell (2006) radiative recombination, and high/low-temperature dielectronic recombination fits to solve adjacent-stage CIE balance.
- Added `cie.read_atomic_fit_data(...)`, `cie.calc_fit_fraction_grid_for_z(...)`, and top-level exports for fit-method helpers.
- Updated `examples/cie_ion_fraction.py` with `--method fit` and added `examples/benchmark_cie_methods.py` to compare `method="fit"` against `method="chianti"`.
- Updated Markdown/Sphinx and LaTeX documentation for the optional fit-based CIE method and benchmark workflow.
- Added tests for the fit-based CIE method, bundled atomic data reader, and method aliases.

## v0.3.09 — 2025-11-21

- Added new `chianti_tools.cie` module for CHIANTI CIE ion fractions from `ioneq/chianti.ioneq`.
- Added `cie.read_ioneq(...)`, `cie.calc_ion_fraction(...)`, `cie.calc_cie_fraction(...)`, `cie.get_ion_fraction_grid(...)`, `cie.available_ions(...)`, and `cie.clear_cache()`.
- The `cie` parser supports the `chianti.ioneq` layout used by CHIANTI 6, 7, 8, 9, 10, and 11.
- Interpolation is linear in log10 electron temperature and linear in the tabulated ion fraction.
- Added top-level exports: `ct.read_ioneq`, `ct.calc_ion_fraction`, `ct.calc_cie_fraction`, `ct.get_ion_fraction_grid`, and `ct.ion_to_z_stage`.
- Added `examples/cie_ion_fraction.py` command-line example.
- Added CHIANTI 6--11 `chianti.ioneq` test fixtures and compatibility tests.
- Updated Markdown/Sphinx and LaTeX documentation for CIE ion-fraction workflows.


## v0.3.08 — 2025-11-20

- Updated `io.clean_chianti_folder(...)` so it preserves `ioneq/chianti.ioneq` for CIE ion-fraction workflows.
- The cleaner now removes all other files and subfolders inside `ioneq`, while keeping the top-level `ioneq` folder when `chianti.ioneq` is present.
- Updated Markdown/Sphinx and LaTeX documentation for the cleaned/minimal CHIANTI data tree to include `ioneq/chianti.ioneq`.
- Added tests covering preservation of `ioneq/chianti.ioneq` and deletion of other `ioneq` contents.


## v0.3.07 — 2025-11-19

- Added `diagnostics.calc_teff_ec(...)`, a convenience wrapper returning `(Teff, EC)` from the same line-flux inputs used by `calc_ec`.
- Added top-level `ct.calc_teff_ec(...)` and `icf.calc_teff_ec(...)` wrappers.
- Added `examples/suwt2_excitation_teff.py`, a benchmark using SuWt 2 line fluxes from Danehkar et al. (2013, arXiv:1307.2974) Table 2.
- The SuWt 2 example compares DM90/DM91 and RP10 excitation classes and Teff values with the reported paper values: EC=6.6, Teff=143 kK and EC=7.8, Teff=177 kK.
- Updated Markdown/Sphinx and LaTeX documentation for the combined `calc_teff_ec(...)` helper and the SuWt 2 benchmark example.
- Added tests for `calc_teff_ec`, top-level and ICF wrappers, and the SuWt 2 benchmark line fluxes.


## v0.3.06 — 2025-11-19

- Added `diagnostics.calc_ec(...)` for planetary-nebula excitation class estimates.
- Added `diagnostics.calc_teff(...)` for central-star effective temperature estimates from excitation class.
- Implemented the Dopita--Meatheringham DM90/DM91 excitation-class branches as the default method: low-excitation `[O III] 5007/Hbeta` and medium/high-excitation `He II 4686/Hbeta + 0.78`.
- Implemented the Reid--Parker RP10 Ex-rho method using the combined `[O III] 4959+5007/Hbeta` term with `He II 4686/Hbeta`.
- Added support for estimating `[O III] 5007 = 2.98 * [O III] 4959`, recovering the IC 4997-style `EC = 1.485 * I(4959)/I(Hbeta)` form when 5007 is saturated or missing.
- Added lightweight `icf.calc_ec(...)` and `icf.calc_teff(...)` wrappers for future ICF workflows.
- Exported `calc_ec` and `calc_teff` at the top-level `chianti_tools` namespace.
- Added Markdown/Sphinx and LaTeX documentation for EC and Teff diagnostics.
- Added tests for DM90/DM91, RP10, 4959 fallback, Teff conversion, top-level exports, and ICF wrappers.

## v0.3.05 — 2025-11-18

- Added explicit ORL classical ICF helpers to `chianti_tools.icf`: `calc_c_orl_abundance`, `calc_n_orl_abundance`, and `calc_o_orl_abundance`.
- Added `list_classical_icf_formulas()` metadata for the implemented classical CEL/RL ICF formulas.
- Added support for `calc_element_abundance("C_ORL"|"N_ORL"|"O_ORL", ...)` aliases.
- Added Markdown/Sphinx and LaTeX Table-style summaries of the classical ICF formulas under `Ionic and Elemental Abundances -> Classical ICFs`, following Wang & Liu (2007) Table 13 style and Danehkar (2021) Appendix A.
- Added examples showing use of the explicit ORL C, N, and O ICF helpers with CEL oxygen/helium ionization ratios.
- Added tests for the new ORL C/N/O ICF helpers and formula metadata.

## v0.3.04 — 2025-11-17

- Expanded LaTeX, Sphinx, and Markdown documentation for the heavy-element ORL plasma-diagnostic examples.
- Documented `examples/orl_plasma_diagnostics.py`, including the IC 1297 C II, NGC 6578 C II, NGC 6578 O II, and NGC 6578 N II diagnostic examples and their diagnostic plots.
- Documented `examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat --uncertainty-method chi2_profile` as the recommended table-based NGC 6578 benchmark against Danehkar (2021) Table 8.
- Added a dedicated documentation subsection for RL uncertainty methods: `chi2_profile` for Storey--Sochi/Danehkar-style profile limits and `mc` as an optional line-flux sampling stress test.
- Clarified that `chi2_profile` is the published ORL Te--Ne uncertainty method, while MC is not the method used for the published ORL diagnostics.

## v0.3.03 — 2025-11-16

- Changed `examples/ngc6578_mcmc_orl_plasma_diagnostics.py` to use a chi-square profile uncertainty method by default instead of Monte Carlo.
- Added `--uncertainty-method chi2_profile|mc`; `chi2_profile` is the default and follows the Storey & Sochi / Danehkar prescription using lower/upper limits where the least-squares surface normalized by its minimum reaches min+1.
- Added `--chi2-delta` for the normalized chi-square profile threshold, defaulting to 1.
- Kept fast Monte Carlo as an optional stress-test mode with `--uncertainty-method mc`.
- Updated LaTeX, Sphinx, and Markdown documentation to describe the published ORL Te-Ne uncertainty method.


## v0.3.02 — 2025-11-15

- Fixed `examples/ngc6578_mcmc_orl_plasma_diagnostics.py` fast Monte Carlo sampling.
- The fast MC solver now accepts both original table4 `(flux, err_low, err_high)` triples and sampled `(flux, sigma)` pairs.
- This fixes the regression where all MC samples failed and the output confidence intervals were printed as `nan`.
- Added regression tests for the fast MC line-flux normalization helper.


## v0.3.01 — 2025-11-15

- Greatly accelerated `examples/ngc6578_mcmc_orl_plasma_diagnostics.py` Monte Carlo sampling.
- The NGC 6578 MCMC example now computes the expensive ORL emissivity/model-unit grid once for each diagnostic and reuses it for all Monte Carlo samples.
- Added a fast algebraic MC grid solver inside the example for both `abundance_mode="iterative"` and `abundance_mode="best_fit"`.
- Added `model_unit_grid` to `RLPlasmaDiagnosticResult` when `return_chi2_grid=True`, enabling reuse of precomputed ORL emissivity grids.
- The example drops heavy grids from nominal results unless `--return-chi2-grid` is explicitly requested.
- Updated LaTeX, Sphinx, and Markdown documentation to mention the precomputed-grid MC acceleration.


## v0.3.00 — 2025-11-14

- Added `examples/ngc6578_mcmc_orl_plasma_diagnostics.py`, a Danehkar (2021) NGC 6578 heavy-element ORL plasma-diagnostic Monte Carlo benchmark.
- The new example reads CDS/VizieR `table4.dat` and optional `table8.dat`, selects the published C II, O II, and N II table8 line sets, propagates table4 dereddened-intensity uncertainties, and compares MC Te/Ne summaries with published table8 values.
- The example uses the default `abundance_mode="iterative"` ORL workflow and reports nominal solution, MC median/confidence interval, published value, delta, and failed MC samples.
- Added documentation entries in LaTeX, Sphinx, and Markdown user guides.
- Added an import/smoke test for the new example and its NGC 6578 C II/O II/N II line-set definitions.


## v0.2.99 — 2025-11-13

- Renamed the IDL-style ORL abundance/chi-square mode from `idl_iterative` to `iterative` and made it the default for `rc.calc_orl_plasma_diagnostic(...)` and `rc.calc_orl_temperature_diagnostic(...)`. The older aliases `idl`, `idl_iterative`, and `fixed_abundance` remain accepted for backward compatibility but results report `abundance_mode='iterative'`.
- Documented both ORL plasma-diagnostic approaches: `iterative`, which follows the `run_abund_v3.pro` abundance loop, and `best_fit`, which solves the best abundance scale independently at every Te--Ne grid point.
- Renamed the documentation subsection from `RL Plasma Diagnostics` to `RL plasma diagnostics` in LaTeX and Markdown/Sphinx.
- Moved the He I recombination temperature implementation from `diagnostics.py` to `rc.py`; `diagnostics.py` now keeps thin backward-compatible wrappers.
- Updated He I examples, tests, and documentation to call `rc.he_i_temperature_ratio(...)` and `rc.calc_he_i_temperature(...)`.


## v0.2.98 — 2025-11-12

- Added `abundance_mode='idl_iterative'` to `rc.calc_orl_plasma_diagnostic(...)`, following the key abundance/chi-square loop in the attached `run_abund_v3.pro` workflow more closely than the default per-grid best-fit abundance scale.
- The IDL-style mode derives an abundance at the current Te/Ne, holds that abundance fixed while scanning the diagnostic grid, minimizes the weighted mean square residuals, then iterates Te/Ne and abundance.
- Updated `examples/orl_plasma_diagnostics.py` to use `abundance_mode='idl_iterative'` for the IC 1297 and NGC 6578 examples, with the published Table 8 values as initial/reference Te/Ne.
- Restored automatic y-axis scaling for the C II chi-square curves instead of forcing fixed y ranges.
- Documented that `abundance_mode='idl_iterative'` is closer to the original IDL fitting prescription, while exact agreement still depends on matching the same effective recombination coefficients and wavelength selections.


## v0.2.97 — 2025-11-12

- Updated `examples/orl_plasma_diagnostics.py` plot styling to more closely follow the Danehkar (2021) ORL diagnostic figures.
- C II plots now use fixed paper-style axis limits and draw the published reference temperature as a solid gray line; the current chianti-tools minimum is shown as a dashed gray line.
- NGC 6578 O II and N II maps now plot relative log chi-square surfaces so the map morphology is visible even when the absolute chi-square normalization differs from the paper's original implementation.
- NGC 6578 O II and N II maps now draw published Table 8 reference Te/Ne values as white lines and current chianti-tools minima as dashed gray lines.
- Added explicit example/runtime notes that exact numerical agreement with Danehkar (2021) still depends on reproducing the same recombination coefficients and fitting prescription used in the paper.


## v0.2.96 — 2025-11-11

- Updated `examples/orl_plasma_diagnostics.py` to include both IC 1297 and NGC 6578 C II 6151.43/6461.95 temperature diagnostics from Danehkar (2021) table 4/table 8.
- Added NGC 6578 C II table values: 6151.43 with I=0.030 and 6461.95 with I=0.127, corresponding to the published Te(C II)=1300 K reference.
- Kept the NGC 6578 O II and N II table 8 line sets and expanded the example grids to log Te/log Ne grids matching the diagnostic-plot style in the paper.
- Added plot generation to `examples/orl_plasma_diagnostics.py`: `orl_diagnostic_ic1297_cii.png` and `orl_diagnostic_ngc6578_cii_oii_nii.png`.
- Added wavelength matching inside `rc.calc_orl_plasma_diagnostic(...)` through `wavelength_tolerance`, so observed ORL wavelengths can be mapped to the nearest available recombination-data wavelength before emissivity evaluation.
- Added `model_wavelengths` to `RLPlasmaDiagnosticResult` and `model_wavelength` to each fitted line entry.


## v0.2.95 — 2025-11-11

- Updated `examples/orl_plasma_diagnostics.py` to use the same adopted IC 1297 density for the C II temperature diagnostic, `Ne([S II]) = 2400 cm^-3`.
- Updated the O II and N II example line sets to use NGC 6578 ORLs from Danehkar (2021) Tables 4 and 8: O II `(4477.90,4491.23,4602.13,4661.63,4890.86)` and N II `(4432.73,4788.13,5676.02,5686.21,5927.81,5941.65)`.
- Added comments in the example with the published NGC 6578 ORL diagnostic reference values from Table 8.
- Updated LaTeX, Sphinx, and Markdown documentation to mention the IC 1297 density choice and NGC 6578 O II/N II example line sets.


## v0.2.94 — 2025-11-11

- Updated `examples/orl_plasma_diagnostics.py` so the C II temperature diagnostic uses the IC 1297 D21 C II 6151.43 and 6461.95 dereddened intensities from Danehkar (2021), corresponding to the published Te(C II) diagnostic pair.
- Added the published reference value comment for IC 1297: Te(C II) = 7500 K with asymmetric uncertainties -2100/+5800 K.
- Made the O II and N II example diagnostic blocks fail gracefully when the selected lines are unavailable in the installed `rc_data` tree, instead of stopping the whole script with `RuntimeError`.
- Updated LaTeX, Sphinx, and Markdown documentation to use the IC 1297 C II example values and to mention optional graceful skipping for O II/N II example blocks.


## v0.2.93 — 2025-11-10

- Optimized `rc.calc_orl_plasma_diagnostic(...)` by pre-reading C II/N II/O II recombination data once per fit instead of reloading data inside every Te--Ne grid point.
- Cached H beta emissivities across the ORL diagnostic grid.
- Reduced the default grid sizes in `examples/orl_plasma_diagnostics.py` for faster demonstration runs.
- Added per-ion elapsed-time reporting to `examples/orl_plasma_diagnostics.py`.
- Updated LaTeX, Sphinx, and Markdown documentation to recommend modest first-pass ORL diagnostic grids followed by refinement around the minimum.


## v0.2.92 — 2025-11-09

- Added first-pass weighted least-squares heavy-element ORL plasma diagnostics.
- Added `rc.calc_orl_plasma_diagnostic(...)` for C II, N II, and O II recombination-line diagnostics.
- Added `rc.calc_orl_temperature_diagnostic(...)` as a convenience wrapper for 1-D temperature-only ORL fits, currently useful for C II at fixed density.
- Added `RLPlasmaDiagnosticResult`, a dictionary-like result object reporting best-fitting Te, Ne, ORL ionic abundance, chi-square, reduced chi-square, profile confidence intervals, fitted line set, and optional chi-square/abundance grids.
- Added `examples/orl_plasma_diagnostics.py` demonstrating C II temperature-only and N II/O II Te--Ne ORL weighted least-squares fits.
- Updated LaTeX, Sphinx, and Markdown documentation under `Recombination Lines: RLs -> RL Plasma Diagnostics`.
- Added tests for C II temperature fitting, O II Te--Ne fitting, and input validation using monkeypatched emissivity functions.


## v0.2.91 — 2025-11-08

- Moved the `He I recombination temperature diagnostics` subsection out of the CEL `Temperature diagnostics` section.
- Added a new `RL Plasma Diagnostics` subsection under `Recombination Lines: RLs`, after `RL emissivities and abundances`.
- Added a documentation roadmap for future heavy-element ORL plasma diagnostics for N II and O II, based on weighted least-squares fitting of dereddened ORL intensities to effective recombination-coefficient predictions.
- Updated LaTeX, Sphinx, and Markdown user guides consistently; no new N II/O II ORL diagnostic API is exposed yet.


## v0.2.90 — 2025-11-07

- Removed `examples/ic4997_cross_diagnostic_plot.py` from the curated `docs/generate_doc_outputs.py` figure jobs.
- Removed `ic4997_cross_diagnostic_plot.png` and `.eps` from generated documentation assets and from LaTeX/Sphinx/Markdown figure inclusion.
- Kept `examples/ic4997_cross_diagnostic_plot.py` as a standalone example, but the documentation now uses only the generic `diagnostic_grid_plot.py` outputs: `diagnostic_grid_plot.png`, `diagnostic_grid_plot.eps`, `diagnostic_grid_overlay.png`, and `diagnostic_grid_overlay.eps`.
- Removed the `CT_DOC_TABLEA1` generator requirement, since the IC 4997 plot is no longer generated during doc-output builds.
- Kept the IC 4997 iterative Balmer workflow defaulting to the portable `[Cl III]` density diagnostic, with notes that the published `[O II]` result requires CHIANTI 7.1.4-style `[O II]` atomic data.


## v0.2.89 — 2025-11-06

- Changed `examples/ic4997_iterative_balmer_extinction.py` default density diagnostic from `[O II] 3729/3726` to `[Cl III] 5538/5518` for CHIANTI-version-portable examples.
- Documented that reproducing the Danehkar & Parthasarathy (2022) published `Ne([O II])` intersection requires CHIANTI 7.1.4-style `[O II]` atomic data; later CHIANTI versions can give different `[O II]` diagnostic curves, so the examples/docs shift to `[Cl III]` by default.
- Kept the `[O II]` validation path available through `--dens-ion o_ii --dens-wave-ratio 3729/3726` when using CHIANTI 7.1.4.
- Updated `docs/generate_doc_outputs.py` so `ic4997_cross_diagnostic_plot.png` and `.eps` are generated by the documentation-output generator instead of being hand-copied into `docs/generated`.
- Updated LaTeX, Sphinx, and Markdown user guides to describe the `[Cl III]` default and generator-created IC 4997 plot.


## v0.2.88 — 2025-11-05

- Replaced `docs/latex/user_guide.tex` with the user-corrected LaTeX guide and updated the version string.
- Added the IC 4997 [N II]--[Cl III] cross-diagnostic plot to generated documentation assets and included it in the LaTeX and Sphinx user guides.
- Added `--balmer-err-col` to `examples/ic4997_iterative_balmer_extinction.py`; the IC 4997 reader now uses `flux_obs_err_percent` for final Balmer Monte-Carlo uncertainty propagation by default.
- Improved Balmer percent-error auto-detection in `ext.balmer_lines_from_table`, including `flux_obs_err_percent` and rows marked with `err_is_percent=True`.
- Added a warning in the IC 4997 iterative example when the printed `c(Hbeta)` confidence interval collapses to zero because the Balmer error column is missing or zero.
- Reduced the default grid size in `examples/ic4997_cross_diagnostic_plot.py` and removed the transparent annotation box to avoid EPS/PostScript transparency warnings.


## v0.2.87 — 2025-11-04

- Added both IC 4997 iterative Balmer-extinction command lines to the example script comments and documentation: the uncorrected [N II] run and the [N II] 5755 recombination-corrected run using fixed ORL inputs.
- Documented that reproducing the Danehkar & Parthasarathy (2022) IC 4997 low-ionization [O II] density intersection requires CHIANTI 7.1.4-style [O II] atomic data; later CHIANTI versions can give different [O II] diagnostic curves.
- Changed `examples/ic4997_cross_diagnostic_plot.py` defaults from [O II] to a faster documentation-friendly [Cl III] density diagnostic (`5538/5518`) paired with [N II] temperature.
- Reduced the default IC 4997 cross-diagnostic plot grid size and set `--pop-solver auto` by default for faster plotting where a compiled population backend is available.


## v0.2.86 — 2025-11-04

- Updated `examples/ic4997_cross_diagnostic_plot.py` to default to a fast `diagnostic_grid_plot.py`-style contour overlay instead of slow point-by-point curve solves.
- The IC 4997 plot now computes Te--ne ratio grids once and contours the measured [N II] and [O II] ratios on a log-density x-axis.
- Kept the slower direct-solve curve mode available with `--curve-mode solve` for debugging.
- Reduced the default grid size for faster interactive plotting while keeping `--ntemp` and `--ndens` user-configurable.


## v0.2.85 — 2025-11-04

- Improved `examples/ic4997_cross_diagnostic_plot.py` so diagnostic curves are plotted by direct one-dimensional solves by default rather than only by contour extraction from a two-dimensional grid.
- This makes the [N II] temperature curve visible over the low-density side whenever the diagnostic solution lies inside the requested plot range.
- Added `--curve-mode solve|contour` and visibility diagnostics reporting how many sampled points of the [N II] and [O II] curves fall inside the plot range.
- Added clearer warnings when the requested [O II] density ratio lies outside the model/plot range, instead of silently producing a missing contour.


## v0.2.84 — 2025-11-04

- Added `examples/ic4997_cross_diagnostic_plot.py`, a Fig. 2-style Ne--Te diagnostic plot for IC 4997 using the coupled `[N II] 5755/(6548+6584)` temperature diagnostic and `[O II] 3729/3726` density diagnostic.
- The example reads `tablea1.dat`, prints the matched diagnostic lines and fluxes, plots the two diagnostic contours, marks the cross-diagnostic solution, and optionally marks a reference solution such as `Te=18480 K`, `ne=30400 cm^-3`.
- The example supports optional dereddening with `--c-hbeta` and optional Liu-style auroral recombination correction for the [N II] temperature diagnostic.


## v0.2.83 — 2025-11-03

- Updated the iterative Balmer-extinction/physical-condition workflow to solve the coupled temperature-density diagnostic pair with `calc_cross_temden` by default.
- Changed the IC 4997 iterative example default low-ionization density diagnostic to `[O II] 3729/3726`, matching the ratio convention used in the IC 4997 paper.
- Added `--use-cross-temden/--no-use-cross-temden`, `--cross-max-iter`, and `--cross-tol` options to the IC 4997 iterative example.
- When auroral recombination correction is requested, the iterative workflow now applies it before passing the temperature ratio into the coupled cross-diagnostic solver.

## v0.2.82 — 2025-11-02

- Added optional observed/reddened diagnostic-ratio support to `ext.iterate_balmer_extinction_conditions(...)` through `temp_diagnostic_value_col` and `dens_diagnostic_value_col`.
- Updated the IC 4997 iterative Balmer-extinction example so the close-wavelength `[O II] 3726/3729` density diagnostic uses observed fluxes by default, while wider temperature diagnostics continue to use dereddened intensities.
- Recorded the diagnostic-ratio source and value column in the iteration history for easier debugging and reproducibility.

## v0.2.81 — 2025-11-02

- Added optional fixed auroral recombination-correction inputs to `ext.iterate_balmer_extinction_conditions(...)` for the temperature diagnostic.
- The iterative Balmer-extinction workflow now accepts `temp_recombination_correction="liu2000"` with fixed `temp_recombination_temperature` and `temp_recombination_abundance`, plus aliases `recombination_temperature` and `recombination_abundance`.
- Updated `examples/ic4997_iterative_balmer_extinction.py` with CLI options for fixed auroral recombination correction of the temperature diagnostic.


## v0.2.80 — 2025-11-01

- Fixed `examples/auroral_recombination_temperature_corrections.py` to handle the current `calc_temperature(..., return_info=True)` dictionary shape, where recombination-correction metadata is returned at the top level rather than under an `info` sub-dictionary.
- Added a regression test for the auroral recombination-correction example help path and return-info metadata shape.


## v0.2.79 — 2025-10-31

- Added `examples/auroral_recombination_temperature_corrections.py`, demonstrating Liu et al. (2000)-style recombination corrections for [N II] 5755, [O II] 7320+7330, and [O III] 4363 temperature diagnostics.
- Expanded the CEL temperature-diagnostics documentation in LaTeX and Markdown to describe `recombination_correction="liu2000"`, the required ORL temperature/abundance inputs, and example calls for the three supported auroral corrections.


## v0.2.78 — 2025-10-30

- Extended the Liu et al. (2000) auroral recombination-correction helper to include the [O II] λλ7320+7330 contribution, `I_R(7320+7330)/I(Hbeta) = 9.36 t^0.44 (O2+/H+)`.
- Updated `calc_temperature(..., recombination_correction="liu2000")` so [O II] λλ7320+7330 temperature diagnostics can subtract the summed recombination contribution before solving `Te([O II])`.
- Added tests for the [O II] λλ7320+7330 formula, correction from line-flux dictionaries, correction from precomputed ratios, and `return_info=True` reporting.


## v0.2.77 — 2025-10-30

- Added Liu et al. (2000) auroral-line recombination correction support for `calc_temperature`.
- Added `recombination_auroral_contribution(...)` for [N II] 5755 and [O III] 4363 corrections using the formulas quoted by Danehkar (2021), Eq. (3) and Eq. (4).
- `calc_temperature(...)` can now subtract recombination contributions from [N II] 5755 or [O III] 4363 before solving the CEL temperature, either from supplied `line_fluxes` or from a precomputed ratio plus the needed numerator/denominator flux scale.
- Added tests for [N II] and [O III] auroral recombination corrections.


## v0.2.76 — 2025-10-29

- Fixed `ext.iterate_balmer_extinction_conditions(...)` to pass `balmer_set=` to `balmer_lines_from_table(...)` instead of the obsolete/internal `line_set=` keyword.
- Added a regression test covering the iterative Balmer-extinction table-extraction path so the keyword mismatch is caught by pytest.


## v0.2.75 — 2025-10-28

- Added `examples/ic4997_iterative_balmer_extinction.py`, a full IC 4997-style iterative Balmer-extinction example.
- The new example reads the IC 4997 `tablea1.dat` line table, estimates multi-Balmer `c(Hbeta)`, dereddens the table, recomputes `Te([N II])` and `Ne([O II])`, and repeats until convergence.
- The example demonstrates `ext.iterate_balmer_extinction_conditions(...)` with configurable diagnostic ions, wavelength-ratio expressions, initial conditions, damping, convergence tolerances, and final Balmer-line Monte Carlo error propagation.


## v0.2.74 — 2025-10-27

- Added a generic iterative multi-Balmer extinction/physical-condition workflow via `ext.iterate_balmer_extinction_conditions(...)`.
- Added `ext.balmer_lines_from_table(...)` to extract Balmer lines from normalized observational tables on the `F(Hbeta)=100` scale.
- Added `ext.deredden_line_table(...)` to create dereddened working columns for table-based diagnostics.
- Added `ext.IterativeExtinctionResult` with convergence history, final `c(Hbeta)`, final `Te`, final `ne`, and final dereddened table.
- The iterative workflow supports IC 4997-style analyses where Balmer flux uncertainties are propagated into extinction estimates while physical-condition uncertainties are not sampled.


## v0.2.73 — 2025-10-26

- Reworked `tests/test_v0194_diagnostic_solvers.py` to use self-contained compact O III and S II diagnostic fixtures instead of depending on local CHIANTI O III/S II data.
- The O III temperature solver test now uses the physically recognizable `[O III] 4363/(5007+4959)` ratio with a fixture whose root lies inside the test-data range.
- The S II density solver-alias test now uses a compact `[S II] 6731/6716` fixture, avoiding skips caused by missing local S II data.
- The optional C++ density-solver comparison now skips only when the compiled C++ backend is genuinely unavailable; when it is available, it runs against the same compact S II fixture.


## v0.2.72 — 2025-10-25

- Updated the wavelength-ratio regression test to use a physically recognizable [O III] optical diagnostic, `4363/(5007+4959)`, instead of the synthetic non-nebular wavelength pair used by the minimal reader fixture.
- Kept the synthetic far-infrared wavelengths only in lower-level wavelength-matching tests where they are part of the compact test fixture.


## v0.2.71 — 2025-10-25

- Fixed the synthetic wave-ratio regression test so it uses a temporary CHIANTI fixture with collisions populating both numerator and denominator diagnostic levels.
- This removes NumPy/linear-algebra dependent `nan` behavior in `test_wave_ratio_expression_and_return_info` while preserving the intended wavelength-expression versus explicit-wavelength comparison.


## v0.2.70 — 2025-10-24

- Fixed the full pytest suite after the documentation-generator test addition.
- Made the version smoke test future-proof instead of using a historical hard-coded whitelist.
- Re-synchronized the root Markdown user guide with the Sphinx Markdown guide.
- Made abundance-Monte-Carlo tests explicitly use the NumPy backend unless they are intentionally testing optional compiled CEL backends.
- Marked compiled C++/Fortran backend comparison tests as optional and skipped when the corresponding shared libraries are not available.


## v0.2.69 — 2025-10-23

- Added lightweight pytest coverage for `docs/generate_doc_outputs.py`.
- Tests now cover discovery of tagged Python `lstlisting` blocks, ignored untagged/non-Python/skipped listings, safe output-path validation, snippet execution/captured stdout, dry-run output generation, and `--list` reporting of text blocks plus figure jobs.
- Updated package, Sphinx, and LaTeX version metadata to v0.2.69.

## v0.2.68 — 2025-10-23

- Added a documentation-build checklist in `docs/README.md` covering quick Sphinx builds, explicit output regeneration, one-step full rebuilds, and LaTeX `latex -> dvips -> ps2pdf` builds.
- Expanded `docs/sphinx/Makefile` with `help` and `checklist` targets.
- Documented that `make html` uses existing generated assets, while `make doc-outputs` and `make html-with-outputs` explicitly regenerate text outputs and PNG/EPS figures.
- Updated package, Sphinx, and LaTeX version metadata to v0.2.68.


## v0.2.67 — 2025-10-22

- Forced Matplotlib's non-interactive `Agg` backend in plotting examples used by documentation generation.
- Removed alpha transparency from EPS-producing diagnostic-plot annotations to avoid PostScript transparency warnings.
- Closed Matplotlib figures after saving PNG/EPS outputs in `examples/diagnostic_grid_plot.py`.
- Updated package, Sphinx, and LaTeX version metadata to v0.2.67.


## v0.2.66 — 2025-10-21

- Adopted the updated LaTeX user guide with the `ct` spectral-line logo on the title page.
- Added `docs/latex/chianti-tools-logo.eps` for the LaTeX `latex -> dvips -> ps2pdf` workflow.
- Updated the LaTeX guide version string to v0.2.66 and included EPS/PNG/ICO documentation assets in the source manifest.


## v0.2.65 — 2025-10-20

- Added Sphinx HTML logo and favicon assets under `docs/sphinx/_static/`.
- Updated `docs/sphinx/conf.py` to set `html_static_path`, `html_logo`, and `html_favicon` for the `chianti-tools` documentation site.
- Kept `logo_only = False` so the RTD sidebar shows both the project title and the compact `ct` spectral-line logo.


## v0.2.64 — 2025-10-20

- Updated `docs/sphinx/Makefile` so the default `make html` target no longer regenerates documentation outputs automatically.
- Kept `make doc-outputs` as the explicit target for regenerating captured text outputs and PNG/EPS example figures.
- Added `make html-with-outputs` as a convenience target for a full reproducible rebuild when generated outputs should be refreshed before Sphinx runs.
- Updated the Sphinx `release` metadata to `0.2.64`.


## v0.2.63 — 2025-10-19

- Fixed duplicated Sphinx figure-reference text such as `Fig. Fig. 1` by removing the extra literal `Fig.` before MyST `{numref}` roles.
- Added/kept Sphinx `numfig` settings in `docs/sphinx/conf.py` so numbered figure references render as `Fig. N`.


## v0.2.62 — 2025-10-19

- Added numbered/captioned figure environments for generated diagnostic and extinction-law plots in the LaTeX guide.
- Added in-text figure references such as ``see Fig.~\ref{...}`` for generated plotting outputs.
- Added captioned MyST/Sphinx figure directives with labels for generated PNG figures.


## v0.2.61 — 2025-10-19

- Updated plotting examples to save EPS files directly from Matplotlib, avoiding large raster-PNG-to-EPS conversions.
- Updated `docs/generate_doc_outputs.py` to collect native PNG/EPS outputs from plotting examples instead of converting PNG files to EPS.
- Removed `epstopdf` from the LaTeX preamble because the documented workflow can use `latex -> dvips -> ps2pdf` with native EPS files.


## v0.2.60 — 2025-10-18

- Expanded `docs/generate_doc_outputs.py` to also run selected plotting examples and collect their generated figures into `docs/generated/`.
- Added automatic conversion of generated PNG figures to EPS for LaTeX inclusion.
- Added documentation image inclusions for `examples/diagnostic_grid_plot.py`, `examples/extinction_law_plot.py`, `diagnostic_grid_plot.png`, `diagnostic_grid_overlay.png`, and `extinction_law_plot.png` in LaTeX and Sphinx/MyST Markdown docs.
- Added the `python examples/extinction_law_plot.py` command and example image to the extinction-law documentation section.


## v0.2.59 — 2025-10-17

- Removed captions from generated-output inclusions in the LaTeX user guide so terminal-output blocks no longer appear as numbered ``Listing`` captions.
- Removed ``:caption:`` fields from generated-output ``literalinclude`` blocks in the Sphinx/MyST user guide for cleaner Markdown/HTML output.
- Kept code examples and generated-output files unchanged; this release only polishes generated-output presentation.


## v0.2.58 — 2025-10-16

- Expanded documentation-output coverage for examples that return values but previously did not print them.
- Added `print(...)` statements to selected LaTeX and Sphinx Markdown examples so generated output files show scalar emissivities, diagnostics, and recombination-line values.
- Added additional `% chianti-tools-doc-output: ...` tags and matching `\lstinputlisting` / MyST `literalinclude` blocks for quick-start CEL/RL emissivity examples, diagnostic-abundance examples, CEL emissivity examples, and selected H I/He I/He II recombination-line examples.
- Added placeholder files in `docs/generated/` so documentation builds have stable include targets before local regeneration.


## v0.2.57 — 2025-10-15

- Extended documentation-output support by tagging additional Python `lstlisting` examples that produce printed output.
- Added generated-output inclusions for LaTeX and MyST/Sphinx Markdown for transition reports, CEL line-list reports, H I emissivity examples, and ICF result summaries.
- Expanded `docs/generate_doc_outputs.py` default namespace with common aliases (`rc`, `ext`, `icf`, `xray`, `io`, and `obs`) so tagged snippets can stay concise.
- Fixed the Sphinx highlighting warning by replacing the unknown Markdown code-fence lexer `cmd` with `batch` for Windows Command Prompt examples.


## v0.2.56 — 2025-10-15

- Added `docs/generate_doc_outputs.py`, a documentation-output generator that scans tagged LaTeX `lstlisting` Python blocks, executes them with a shared namespace containing `ct`, captures standard output, and writes reproducible text files under `docs/generated/`.
- Added the first generated-output hook for the `ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)` documentation example.
- Added a LaTeX terminal-output listing style and wired the generated `print_ionic_oiii.txt` output into the LaTeX and Sphinx documentation.


## v0.2.55 — 2025-10-14

- Added standard Balmer line-list helpers in `chianti_tools.ext`: `balmer_line_list()` and `filter_balmer_lines()`.
- Extended the IC 4997 multi-Balmer extinction example with `--balmer-set {short,full,strong,ic4997,selected}`, `--balmer-wavelengths`, `--line-match-tolerance`, and `--include-halpha`.
- Documented the full/short/custom Balmer-line selection workflow in Markdown and LaTeX user guides.


## v0.2.54 — 2025-10-13

- Added multi-Balmer extinction workflow in `chianti_tools.ext`:
  `h_i_balmer_emissivity`, `h_i_balmer_intrinsic_ratio`, and
  `c_hbeta_from_balmer_multi`.
- The multi-line `c(Hbeta)` estimator uses H I Case-B Storey & Hummer
  (1995) predictions from `rc_data`, the default Seaton/Howarth Galactic
  reddening law (`GAL`), intrinsic-intensity weighting, and MC propagation
  of Balmer-line flux errors.
- Added `examples/ic4997_mcmc_balmer_extinction.py`, benchmarking the
  IC 4997 Table A1 Balmer fluxes against the published Table 3 extinctions
  from Danehkar & Parthasarathy (2022).


## v0.2.53 — 2025-10-12

- Added short literature notes for the He I recombination-temperature diagnostic.
  The diagnostics documentation and inline comments now mention Benjamin et al.
  (1999), Zhang et al. (2005), and Smits (1996) for the Benjamin/Zhang-style
  fitted He I ratio method.
- Added a recombination-line source/reference table to the Markdown, Sphinx,
  and LaTeX user guides so users can see how source names such as `SH95`,
  `PFSD13`, `FSL13`, `SSB17`, `PPB91`, and `collection` map to atomic data
  references.


## v0.2.52 — 2025-10-11

- Added `examples/pb6_mcmc_he_i_temperature.py`, a PB 6 He I recombination-temperature Monte Carlo benchmark analogous to `pb6_mcmc_physical_conditions.py`.
- The example reads He I dereddened line intensities from `table4.dat`, propagates line-flux and density uncertainties with `ct.calc_he_i_temperature(...)`, and compares the 5876/4471, 6678/4471, and mean He I temperatures against `table7.dat`.
- Documented the CDS/VizieR download links and noted that the He I diagnostic is a vectorized NumPy/proEQUIB-style fitted-ratio calculation, not a CEL C++/Fortran solver.


## v0.2.51 — 2025-10-10

- Accelerated `ct.calc_he_i_temperature(..., error_method="mc")` by replacing the per-sample Python inversion loop with a vectorized NumPy temperature-grid inversion.
- Kept the same proEQUIB-style nearest-grid solution and supported He I ratios, while making the MC example substantially faster for `nsample=10000`.
- Updated documentation to note that He I temperature MC uses vectorized NumPy and does not require C++/Fortran CEL backends.


## v0.2.50 - Pure-Python install opt-out for compiled CEL backends — 2025-10-09

- Added the documented `CHIANTI_TOOLS_SKIP_CEL_BACKEND=1` environment variable for source installs that intentionally skip the compiled C++/Fortran CEL backends.
- Kept normal `pip install .` behavior as the full install: it builds `libctcel.so` and `libctcel_f90.so` and fails with clear compiler instructions if the build cannot complete.
- Kept the older `CHIANTI_TOOLS_SKIP_BACKEND_BUILD=1` as a deprecated developer alias.
- Removed compiled shared-library artifacts from the build output when the pure-Python opt-out is used, so skipped-backend installs do not accidentally ship stale `.so` files.
- Documented Linux/macOS full installs and Linux/macOS/Windows pure-Python opt-out commands.


## v0.2.49 — 2025-10-08

- Added He I recombination-line electron-temperature diagnostics using proEQUIB-style fitting coefficients for the optical ratios 5876/4471, 6678/4471, 6678/5876, 7281/4471, 7281/5876, and 7281/6678.
- Added `he_i_temperature_ratio(...)` and `calc_he_i_temperature(...)` with deterministic and Monte Carlo uncertainty propagation.
- `calc_he_i_temperature(..., error_method="mc")` supports ratio uncertainties, line-flux dictionaries, density uncertainties or `DiagnosticResult` density samples, normal/uniform sampling, confidence intervals, and optional retained samples.
- Added `examples/he_i_temperature_diagnostic.py` documenting that the He I recombination-temperature diagnostic is a NumPy/proEQUIB-style fitted-ratio calculation and does not use the CEL C++/Fortran population backends.
- Added tests for He I ratio round-tripping, supported ratios, MC propagation, and line-flux-based sampling.


## v0.2.48 — 2025-10-07

- Added robust compiled CEL backend validation via `chianti_tools.compiled_backend_status()`.
- C++/Fortran backend availability now requires that the shared library exists, loads successfully on the current machine, and exposes all required symbols.
- Explicit compiled solver requests (`diag_solver="cpp_fast"`, `diag_solver="f90_fast"`, `pop_solver="cpp_fast"`, etc.) now raise clear errors instead of silently falling back to slow Python/NumPy paths when a backend is missing or incompatible.
- Monte Carlo abundance calculations default to `pop_solver="cpp_fast"` unless another solver is explicitly selected.
- Updated the MC abundance benchmark to print detailed backend validation status.


## v0.2.47 — 2025-10-06

- Added a clear installation failure message when the required C++/Fortran CEL backends cannot be built during `pip install .`.
- The message lists required tools (`g++`, `gfortran`, `make`) and package-manager commands for Fedora, Ubuntu, and macOS/Homebrew.


## v0.2.46 — 2025-10-06

- Fixed the Fortran CEL backend Makefile so it forces `FC = gfortran` instead of using `FC ?= gfortran`.
- This prevents environments where `make` supplies `FC=f77` from trying to build `libctcel_f90.so` with the obsolete/missing `f77` compiler.
- Retained `-ffree-line-length-none` in the default Fortran flags.


## v0.2.45 — 2025-10-05

- Renamed the compiled CEL/statistical-equilibrium backend source files from `ct_populations.cpp` and `ct_populations.f90` to `ct_cel_backend.cpp` and `ct_cel_backend.f90`.
- Renamed the compiled shared libraries from `libctpop.so` and `libctpop_f90.so` to `libctcel.so` and `libctcel_f90.so`; the Python wrappers still fall back to the old library names for backward compatibility.
- Added a setuptools build hook so `pip install .` builds the required C++ and Fortran CEL backends automatically using `make`, `g++`, and `gfortran`.
- Updated package data, documentation, backend wrappers, examples, and tests for the new `ct_cel_backend`/`libctcel` naming.


## v0.2.44 — 2025-10-04

- Updated `examples/pb6_mcmc_abundance_analysis.py` to infer CEL N2+ from N+ using the paper assumption `N2+/N+ = O2+/O+` for the PB 6 `adf(N^2+)` Table 13 comparison.
- Added sample-by-sample `adf(N^2+)` propagation using `N2+_CEL = N+_CEL * O2+_CEL / O+_CEL` and `adf(N^2+) = N2+_RL / N2+_CEL`.
- Added KB94-style elemental ADF comparisons for `adf(O)` and `adf(N)` where the current sample-based formulas match the available inputs; DMS14 rows remain listed as future work.
- Added a `CEL*` representative input row for the inferred CEL N2+ and documented that derived ADF/ICF calculations remain pure NumPy sample-array propagation.


## v0.2.43 — 2025-10-04

- Updated `examples/pb6_mcmc_abundance_analysis.py` to accept optional `table13.dat` and compare supported derived ADF/ICF/total abundance quantities with Danehkar (2021) Table 13.
- Added a Table 13 reader for the combined PB 6 analysis script, including ADF rows such as `adf(O^2+)` and supported total-abundance rows such as He/H, O/H, N/H, Ne/H, S/H, Ar/H, Cl/H, and C/H.
- Fixed the representative ionic-abundance input table so CEL and RL O++ are labeled unambiguously and the CEL O++ row is no longer mislabeled as RL.
- The combined script lists published Table 13 ADF rows that are not yet computed by the current formula-specific implementation, such as DMS14 elemental ADF rows.


## v0.2.42 — 2025-10-03

- Added `examples/pb6_mcmc_abundance_analysis.py`, a combined PB 6 CEL+RL post-processing example that computes ADFs, classical ICF total abundances, and abundance ratios from retained CEL/RL Monte Carlo samples.
- Updated the ADF/ICF Monte Carlo documentation in Markdown, Sphinx Markdown, and LaTeX with the explicit `from chianti_tools import icf` example requested for `calc_adf_mc` and `calc_total_abundances_mc`.
- Added CDS/VizieR data-download URLs to `examples/pb6_mcmc_orl_ionic_abundances.py` and the new combined PB 6 abundance-analysis example.
- Documented that ADF/ICF/total-abundance MC is NumPy sample-array propagation and does not use C++/Fortran solvers.


## v0.2.41 — 2025-10-02

- Added pure NumPy Monte Carlo propagation helpers for derived abundance quantities in `chianti_tools.icf`: `calc_adf_mc`, `calc_log_adf_mc`, `calc_element_abundance_mc`, and `calc_total_abundances_mc`.
- Added `ICFMCResult`, which stores MC medians, confidence intervals, optional sample arrays, and optional ICF/observed ionic-sum sample arrays.
- Added `examples/adf_icf_monte_carlo.py` to demonstrate using CEL/RL `DiagnosticResult.samples` for ADFs, ICFs, and total elemental abundances without C++/Fortran solvers.
- Documented that ADF/ICF/total-abundance MC is algebraic sample-array propagation and should reuse CEL/RL abundance samples, especially for future combined PB 6 analysis workflows.


## v0.2.40 — 2025-10-01

- Updated `examples/pb6_mcmc_orl_ionic_abundances.py` so the default ORL physical-condition mode uses the paper-style PB 6 Table 10 assumptions: Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3 for both He and heavy-element recombination lines.
- Added `--condition-mode table10|table7-table8` to keep the Table 10 reproduction mode as the default while preserving the previous table7/table8 ORL diagnostic sensitivity mode.
- Kept the explicit `--he-*` and `--heavy-*` symmetric Te/ne overrides for custom tests.


## v0.2.39 — 2025-10-01

- Renamed the reusable recombination-line Monte Carlo helper module from `chianti_tools.orl_mc` to `chianti_tools.rc_mc`, because the code supports recombination lines beyond optical wavelengths.
- Renamed the reusable helper/class names from `ORLLine`/`ORLLineCache` and `_orl_...` to `RLLine`/`RLLineCache` and `_rl_...`; backward-compatible aliases remain available.
- Updated `examples/orl_abundance_monte_carlo.py` and `examples/pb6_mcmc_orl_ionic_abundances.py` to import from `chianti_tools.rc_mc`.
- Added PB 6 ORL benchmark command-line options for simple symmetric Te/ne overrides: `--he-temperature`, `--he-temperature-err`, `--he-density`, `--he-density-err`, `--heavy-temperature`, `--heavy-temperature-err`, `--heavy-density`, and `--heavy-density-err`.


## v0.2.38 — 2025-09-30

- Moved the reusable cached/vectorized ORL Monte Carlo implementation into the main package as `chianti_tools.orl_mc`.
- Updated `examples/orl_abundance_monte_carlo.py` to be a thin wrapper around `chianti_tools.orl_mc`.
- Updated `examples/pb6_mcmc_orl_ionic_abundances.py` to import ORL MC helpers from the package instead of another example file, so it runs from any working directory.
- Renamed the public recombination-line source alias `rc_collection` to `collection` in examples, source listings, and documentation while keeping `rc_collection` as a backward-compatible alias.


## v0.2.37 — 2025-09-29

- Added `examples/pb6_mcmc_orl_ionic_abundances.py`, a PB 6 ORL ionic-abundance Monte Carlo benchmark against Danehkar (2021, ApJS 257, 58) `table12.dat`.
- The new ORL benchmark remains separate from the CEL benchmark and uses the cached/vectorized ORL machinery from `orl_abundance_monte_carlo.py`.
- The script reads `table4.dat` line intensities, optional `table7.dat` He I recombination temperatures, optional `table8.dat` heavy-element ORL Te/ne constraints, and compares line-by-line ORL abundances with `table12.dat`.
- O II SSB17 and N II FSL13 remain the default modern ORL sources, while `--o-ii-source` and `--n-ii-source` expose alternatives.
- This prepares for a later combined `pb6_mcmc_abundance_analysis.py` example for ADFs, ICFs, and total elemental abundances.


## v0.2.36 — 2025-09-28

- Fixed the vectorized N III PPB91 ORL Monte Carlo path in `examples/orl_abundance_monte_carlo.py` so it uses the same PPB91 z=3 convention as the scalar `rc.calc_emiss_n_iii_rl` path.
- This restores agreement between the N3+ nominal direct abundance and the vectorized MC median in the standalone ORL abundance MC example.


## v0.2.35 — 2025-09-27

- Fixed the vectorized ORL Monte Carlo example so it uses local physical constants for line-emissivity conversion instead of private/non-public `chianti_tools.rc.H_PLANCK` and `chianti_tools.rc.C_LIGHT` attributes.
- This restores vectorized MC calculations for C II, C III, N II, N III, and other non-He/O lines that were skipped in v0.2.34 with an `H_PLANCK` attribute error.


## v0.2.34 — 2025-09-26

- Optimized `examples/orl_abundance_monte_carlo.py` with a vectorized NumPy ORL Monte Carlo path.
- The example still preloads H I and source-specific ORL data once, but now evaluates supported cached ORL sources for all MC samples at once instead of calling the scalar dispatcher sample-by-sample.
- Added vectorized bilinear interpolation for regular recombination-coefficient grids and vectorized H-beta interpolation for SH95-style data.
- The default example lines (He+, He++, C++, C3+, N2+, N3+, O++) use the vectorized path when their cached source layout is supported, with a scalar cached fallback for custom/unsupported sources.
- Kept the direct-vs-cached nominal abundance consistency guard added in v0.2.32/v0.2.33.


## v0.2.33 — 2025-09-25

- Fixed the cached He II SH95 path in `examples/orl_abundance_monte_carlo.py` to use the native Case-B chianti-tools SH95 reader object instead of the AtomNeb-compatible array path.
- Kept the direct-vs-cached ORL scalar abundance guard and updated regression tests so cached He II 4686 agrees with direct `rc.calc_abund_rl("He++", ...)`.

## v0.2.32 — 2025-09-25

- Fixed the cached He II SH95 path in `examples/orl_abundance_monte_carlo.py` so it passes the AtomNeb-compatible SH95 effective-coefficient grid used by the direct scalar `rc.calc_abund_rl("He++", ...)` path.
- Added a direct-vs-cached nominal abundance consistency check for every ORL line in the example; cached values must match direct `rc.calc_abund_rl(...)` values before the Monte Carlo loop runs.
- The ORL MC example now prints both the nominal direct scalar abundance and the MC median abundance.
- Added regression tests for the He II cached-data path and for the direct-vs-cached ORL consistency guard.

## v0.2.31 — 2025-09-25

- Optimized `examples/orl_abundance_monte_carlo.py` by preloading H I and source-specific ORL atomic data once before the Monte Carlo loops.
- The example now caches He I/He II/C II/C III/N II/N III/O II rc_data objects and passes them into `rc.calc_abund_rl(...)`, avoiding repeated file reads for every MC sample.
- Added a note that the first run may still spend time reading large rc_data files such as the O II SSB17 cache, but the per-sample loop is now much faster.


## v0.2.30 — 2025-09-24

- Added `examples/orl_abundance_monte_carlo.py`, a synthetic recombination-line ionic-abundance Monte Carlo example analogous to `examples/cel_abundance_monte_carlo.py`.
- The example samples Te, ne, H-beta, and ORL line-intensity uncertainties, then propagates them through `rc.calc_abund_rl(...)` for He+, He++, C++, C3+, N2+, N3+, and O++.
- Documented the ORL MC example in the examples README, Markdown guide, Sphinx guide, and LaTeX guide.
- Kept O II SSB17 and N II FSL13 as the default modern optical ORL sources while allowing alternative source selection from `rc.available_rl_sources(...)`.


## v0.2.29 — 2025-09-23

- Extended the generic recombination-line abundance dispatchers to support ionic-charge labels such as `He+`, `He++`, `C++`, `C3+`, `N2+`, `N3+`, and `O++`.
- Added `rc.available_rl_sources(...)` / `rc.list_rl_sources(...)` to list supported recombination data sources.
- Kept `O II` SSB17 and `N II` FSL13 as the default ORL abundance sources, while allowing older `rc_collection` data via `source="rc_collection"`, `o_ii_source="rc_collection"`, or `n_ii_source="rc_collection"`.
- Documented the ORL abundance convention that O II lines measure O++/H+, N II lines measure N++/H+, C II lines measure C++/H+, C III lines measure C3+/H+, and N III lines measure N3+/H+.


## v0.2.28 — 2025-09-22

- Added `obs.calc_cel_ionic_abundances_from_table(...)`, a cached batch helper for PB 6-style CEL abundance workflows.
- The batch helper reuses H I H-beta recombination data and CHIANTI atomic arrays for repeated lines from the same ion while preserving the existing single-line `obs.calc_cel_ionic_abundance_from_table(...)` API.
- Updated `examples/pb6_mcmc_cel_ionic_abundances.py` to use the cached batch workflow; `--diag-solver` still controls Te/ne diagnostics and `--pop-solver` controls the CEL abundance/emissivity MC backend.
- Documented the cached workflow in the README, examples README, Markdown guide, Sphinx guide, and LaTeX guide.


## v0.2.27 — 2025-09-21

- Added `--pop-solver` to `examples/pb6_mcmc_cel_ionic_abundances.py` and pass it through to `obs.calc_cel_ionic_abundance_from_table(...)`.
- The PB 6 CEL ionic-abundance benchmark now distinguishes `--diag-solver` for Te/ne diagnostics from `--pop-solver` for abundance/emissivity Monte Carlo.
- Default PB 6 abundance MC backend is now `--pop-solver cpp_fast` when the compiled C++ library is available, matching the production abundance-MC recommendation.


## v0.2.26 — 2025-09-20

- Removed the now-unused C++ helper `ct_eval_temperature_emissivity_work` that was left behind after the v0.2.25 abundance-MC precomputation refactor.
- This fixes the `-Wunused-function` warning when building `src/chianti_tools/cpp/ct_populations.cpp` with `-Wall -Wextra`.
- Clarified benchmark notes that `--summary-only` mainly tests the no-sample-return API path; for the current 5-level CEL abundance kernel, timings are expected to be close to the default keep-samples mode because the per-sample population solve dominates.


## v0.2.25 — 2025-09-19

- Optimized compiled CEL abundance Monte Carlo loops for `pop_solver="cpp_fast"` and `pop_solver="f90_fast"`.
- Precomputed collision-transition metadata outside the abundance MC loop: zero/one-based lower/upper indices, inverse statistical weights, energy gaps in K, and valid collision-strength temperature ranges.
- Precomputed log-temperature grid values and nonzero line-emissivity coefficients outside the MC loop to avoid repeated setup work.
- Reused dense population-solver work arrays inside the compiled loops.
- Updated `examples/benchmark_abundance_monte_carlo_solvers.py` so samples are kept by default for validation; use `--summary-only` to test the production no-sample-return path.
- Kept the API distinction that abundance MC uses `pop_solver`, while `diag_solver` is reserved for diagnostic inversions.


## v0.2.24 — 2025-09-18

- Optimized the compiled CEL abundance Monte Carlo path.
- C++ `ct_solve_abundance_mc` now reuses work arrays inside the sample loop instead of allocating rate/population/linear-solver arrays per sample.
- Added C++ summary-only symbol `ct_solve_abundance_mc_summary` for `keep_samples=False`, returning median and confidence-interval errors without materializing abundance samples in Python.
- Wired `pop_solver="cpp_fast"` abundance MC to the summary-only compiled path when samples are not requested.
- Added a compatible `solve_abundance_mc_summary` wrapper for the Fortran backend; it keeps the compiled MC loop and summarizes in Python pending a future fully Fortran percentile path.


## v0.2.23 — 2025-09-17

- Fixed the abundance Monte Carlo benchmark and MC sampler so `temperature` and
  `density` may be supplied as `(value, error)` or asymmetric uncertainty
  specifications, in addition to scalars and `DiagnosticResult` objects.
- The abundance MC benchmark now works with the default Te/ne uncertainty
  settings and can time `pop_solver="numpy"`, `"cpp"`, `"f90"`,
  `"cpp_fast"`, and `"f90_fast"`.


## v0.2.22 — 2025-09-16

- Added dedicated compiled CEL abundance Monte Carlo loop symbols `ct_solve_abundance_mc` and `ct_f90_solve_abundance_mc`.
- Wired `pop_solver="cpp_fast"` and `pop_solver="f90_fast"` in `ct.calc_abundance(..., error_method="mc")` to the compiled MC-loop backends.
- Updated the abundance Monte Carlo benchmark and docs so `cpp_fast`/`f90_fast` are documented as active compiled MC backends rather than reserved names.


## v0.2.21 — 2025-09-15

- Added `examples/benchmark_abundance_monte_carlo_solvers.py` to benchmark CEL abundance Monte Carlo propagation with `pop_solver="numpy"`, `"cpp"`, `"f90"`, `"cpp_fast"`, and `"f90_fast"`.
- Documented that abundance Monte Carlo uses `pop_solver`, not `diag_solver`; `cpp_fast`/`f90_fast` are reserved for dedicated compiled abundance-MC loop backends once the corresponding symbols are added and validated.


## v0.2.20 — 2025-09-14

- Documented the final CEL abundance solver naming convention: `pop_solver` controls abundance/emissivity backends, while `diag_solver` remains reserved for diagnostic inversion routines.
- Added the recommended MC abundance API example with `pop_solver="cpp_fast"` as the future production setting once compiled abundance MC loops pass validation.
- Documented scalar abundance backends (`numpy`, `cpp`, `f90`), planned compiled MC-loop backends (`cpp_fast`, `f90_fast`), and `auto` backend selection behavior.


## v0.2.19 — 2025-09-13

- Updated `examples/benchmark_abundance_solvers.py` to print solver results in a table.
- The benchmark now reports abundance, line emissivity (`j_line`), and Hβ emissivity (`j_Hbeta`) for NumPy, C++, and Fortran side by side.
- Kept the scalar CEL abundance backend comparisons and speedup diagnostics unchanged.


## v0.2.18 — 2025-09-12

- Added `-ffree-line-length-none` to the default Fortran backend build flags in `src/chianti_tools/f90/Makefile` and `build_lib.sh`, so long generated/interface lines compile reliably with gfortran.
- Added `examples/benchmark_abundance_solvers.py` to compare scalar CEL abundance calculations from `pop_solver="numpy"`, `pop_solver="cpp"`, and `pop_solver="f90"`.
- Documented the scalar abundance-solver benchmark in the examples README and user guides. Dedicated compiled abundance-Monte-Carlo loops remain the next planned step.


## v0.2.17 — 2025-09-11

- Added first-stage compiled CEL abundance scalar backends.
- Added C++ symbol `ct_solve_abundance` and Fortran symbol `ct_f90_solve_abundance`.
- `ct.calc_abundance(..., pop_solver="cpp")` and `pop_solver="f90"` now use the compiled scalar abundance path for CEL line emissivity and abundance evaluation.
- `obs.calc_cel_ionic_abundance_from_table(...)` now accepts `pop_solver` and forwards it to `ct.calc_abundance`.
- Added tests confirming C++/Fortran scalar abundance results match the NumPy path for a synthetic CEL ion.
- MC abundance calculations can now call the compiled scalar abundance path inside the Python MC loop via `pop_solver`, but dedicated compiled MC-loop symbols (`ct_solve_abundance_mc`, `ct_f90_solve_abundance_mc`) remain the next planned speedup stage.


## v0.2.16 — 2025-09-10

- Added `examples/pb6_mcmc_cel_ionic_abundances.py`, a PB 6 CEL ionic-abundance Monte Carlo benchmark against Danehkar (2021, ApJS, 257, 58) `table11.dat`.
- The new benchmark reuses the `table4.dat` line-list reader and physical-condition MC workflow, propagates Te/ne samples into `obs.calc_cel_ionic_abundance_from_table(...)`, and compares selected CEL abundance rows with the published table11 values.
- Documented the new PB 6 CEL abundance benchmark in the examples README, Markdown user guide, Sphinx user guide, and LaTeX user guide.


## v0.2.15 — 2025-09-10

- Added `examples/proequib_orl_helpers.py`, a lightweight Python translation of the proEQUIB IDL O II and N II ORL abundance routines for benchmark use.
- Added `examples/benchmark_atomneb_orl_abundances.py` to compare `rc.calc_abund_o_ii_rl(..., o_ii_source="SSB17")` and `rc.calc_abund_n_ii_rl(..., n_ii_source="FSL13")` against AtomNeb-py FITS data evaluated through the proEQUIB-compatible helper.
- The new benchmark accepts `--base-dir` or `ATOMNEB_BASE_DIR`/`ATOMNEB_PY_BASE_DIR`/`PYEQUIB_ATOMNEB_BASE_DIR`, avoids personal machine paths, and reports absolute/relative abundance differences for O II 4649.13 A and N II 5679.56 A by default.
- Updated the examples README, Markdown user guides, Sphinx user guide, and LaTeX user guide to document the new AtomNeb/proEQUIB abundance benchmark.


## v0.2.14 — 2025-09-09

- Added compact Storey et al. (2017) O II SSB17 Case-B optical cache support via ``OIIlines_ABC_ORL_b``.
- ``download_rc_oii()`` now builds ``OIIlines_ABC_ORL_b`` after downloading the full ``OIIlines_ABC`` file.
- Added ``rc.build_o_ii_ssb17_orl_b_cache(...)`` and top-level ``ct.build_o_ii_ssb17_orl_b_cache(...)`` to rebuild the compact cache from the full CDS/VizieR source.
- The default ``o_ii_source="SSB17"`` uses the compact Case-B optical cache when available; use ``o_ii_source="SSB17_full"`` to force the full table.
- Updated AtomNeb-compatible SSB17 readers, tests, and documentation for ``SSB17``, ``SSB17_ORL_b``, and ``SSB17_full``.


## v0.2.13 — 2025-09-08

- Fixed AtomNeb-compatible O II/N II reader behavior for direct AtomNeb-py benchmarking.
- Prefer the full SSB17 ``OIIlines_ABC`` file over the short ``OIIlines_ABC.txt`` parser-test fixture.
- Prompt interactively to download the full optional Storey et al. (2017) O II data when only the short fixture is available.
- Made AtomNeb-compatible reader outputs report ``len(data)`` as the number of selected lines, matching AtomNeb-py table-like reader behavior.


## v0.2.12 — 2025-09-07

- Added AtomNeb-compatible reader wrappers `rc.read_aeff_o_ii_ssb17(...)` and `rc.read_aeff_n_ii_fsl13(...)` for direct comparisons with AtomNeb-py.
- Added wavelength-range filtering and AtomNeb-like output keys (`wavelength`, `aeff`, `lower_term`, `upper_term`, `tr`, `trans`) for SSB17/FSL13 benchmark workflows.
- Updated documentation and tests for the new reader wrappers.


## v0.2.11 — 2025-09-07

- Added Monte Carlo uncertainty propagation to ``ct.calc_abundance(...)`` for CEL ionic abundances.
- ``line_flux`` and ``hbeta_flux`` may now be supplied as scalar values, ``(value, err)`` pairs, or ``(value, err_minus, err_plus)`` triples.
- ``temperature`` and ``density`` may be ``DiagnosticResult`` objects, allowing Te/ne samples from diagnostic MC calculations to propagate into ionic-abundance samples.
- Added ``obs.calc_cel_ionic_abundance_from_table(...)`` to select a CEL line from a normalized observational line table and propagate lower/upper percent intensity errors into ``ct.calc_abundance(..., error_method="mc")``.
- Added ``examples/cel_abundance_monte_carlo.py`` and documentation for CEL abundance MC options.


## v0.2.10 — 2025-09-06

- Added direct reader support for FSL13 N II ORL grids in ``rc_n_iii_FSL13/table3.dat``--``table6.dat``.
- Added direct reader support for SSB17 O II ORL grids from the optional ``rc_o_iii_SSB17/OIIlines_ABC`` file.
- Expanded ``calc_emiss_n_ii_rl`` / ``calc_abund_n_ii_rl`` with ``n_ii_source="FSL13"``.
- Expanded ``calc_emiss_o_ii_rl`` / ``calc_abund_o_ii_rl`` with ``o_ii_source="SSB17"``.
- Added parser tests using compact FSL13/SSB17 fixtures; the full O II SSB17 production data remain optional and are downloaded with ``download_rc_oii()``.


## v0.2.09 — 2025-09-05

- Added `chianti_tools.rc.download_rc_oii(...)` and top-level `chianti_tools.download_rc_oii(...)` for the optional Storey et al. (2017) O II recombination-line file `OIIlines_ABC`.
- The O II SSB17 file is downloaded separately from the standard `download_rc()` workflow because it is large and only needed for O II ORL workflows.
- Documented the CDS/VizieR VI/150 source URL and the default destination `rc_data/rc_o_iii_SSB17/OIIlines_ABC`.


## v0.2.08 — 2025-09-04

- Added Monte Carlo sampling controls to temperature, density, and cross Te--ne diagnostics:
  - ``sample_distribution="normal"`` (default) for Gaussian line-flux errors.
  - ``sample_distribution="uniform"`` for flat sampling across asymmetric error ranges.
  - ``ci=68`` (default) for 16th--50th--84th percentile summaries.
  - ``ci=90`` for 5th--50th--95th percentile summaries, useful for reproducing the Danehkar (2021) ApJS benchmark convention.
- Updated the PB 6 MCMC benchmark example to support ``--sample-distribution`` and ``--ci`` options, with paper-matching defaults of uniform sampling and 90% confidence intervals.
- Updated documentation to describe the default normal/68% MC convention and the uniform/90% option used by the ApJS benchmark.


## v0.2.07 — 2025-09-03

- Added explicit CDS/VizieR data-source links to `examples/pb6_mcmc_physical_conditions.py` so users know where to download `table4.dat` and `table6.dat`.
- Added the same PB 6 benchmark data-source links to the README, examples README, Markdown/Sphinx user guide, and LaTeX guide.


## v0.2.06 — 2025-09-03

- Added `examples/pb6_mcmc_physical_conditions.py`, a real observational Monte Carlo benchmark for PB 6 using Danehkar (2021, ApJS, 257, 58) `table4.dat` and `table6.dat`.
- The PB 6 example samples individual dereddened line intensities, forms diagnostic ratios internally, solves [N II]/[O III] temperatures and [S II]/[Ar IV]/[Cl III] densities, and compares medians/asymmetric errors against published values.
- Updated README, examples README, Markdown/Sphinx user guide, and LaTeX guide to document the PB 6 MCMC benchmark workflow.


## v0.2.05 — 2025-09-01

- Added compiled cross Te--ne Monte Carlo backend entry points: `ct_solve_cross_temden_mc` in C++ and `ct_f90_solve_cross_temden_mc` in Fortran90.
- Routed `calc_cross_temden(..., error_method="mc", diag_solver="cpp"/"cpp_fast")` through the C++ coupled cross-diagnostic MC loop when available.
- Routed `calc_cross_temden(..., error_method="mc", diag_solver="f90"/"f90_fast")` through the Fortran90 coupled cross-diagnostic MC loop when available.
- Kept the pure-Python `diag_solver="equib"` path as the reference/debug implementation.


## v0.2.04 — 2025-09-01

- Extended `calc_cross_temden(...)` to accept line-flux dictionaries through `temp_line_fluxes={...}` and `dens_line_fluxes={...}`.
- Added Monte Carlo uncertainty propagation to coupled cross Te--ne diagnostics with `error_method="mc"`, `nsample=...`, and `random_seed=...`.
- The cross-diagnostic MC path perturbs the individual temperature- and density-diagnostic line fluxes before forming ratios, then iterates the coupled Te--ne solution for each draw.
- Supported `diag_solver="equib"`, `"cpp"`, `"f90"`, `"cpp_fast"`, and `"f90_fast"` in deterministic and MC cross diagnostics by routing each scalar solve through the existing diagnostic backends.
- Added `examples/benchmark_cross_temden_monte_carlo.py` to compare Python, C++, and Fortran90 coupled-MC cross diagnostics.
- Updated Markdown/Sphinx/LaTeX documentation and the examples README for cross-diagnostic MC usage.


## v0.2.03 — 2025-08-31

- Updated Monte Carlo diagnostic examples in the README, examples README, Markdown/Sphinx user guide, and LaTeX guide to use `nsample=1000` and `diag_solver="cpp_fast"`.
- Changed the default diagnostic solver for `error_method="mc"` to `diag_solver="cpp_fast"` when no solver is explicitly specified. Deterministic scalar diagnostics keep their normal default behavior.
- Clarified that users can still request the pure-Python Monte Carlo reference path explicitly with `diag_solver="equib"`.
- Updated `examples/diagnostic_monte_carlo.py` to demonstrate the recommended production MC path.


## v0.2.02 — 2025-08-30

- Updated README, examples README, Markdown user guide, Sphinx user guide, and LaTeX user guide with recommended diagnostic backend choices.
- Documented that `diag_solver="equib"` is usually sufficient for deterministic single diagnostics.
- Documented that `diag_solver="cpp_fast"` is recommended for Monte Carlo uncertainty propagation.
- Documented that the Fortran90 backend is retained as an independent compiled validation backend.


## v0.2.01 — 2025-08-29

- Added `examples/benchmark_diagnostic_monte_carlo.py` to compare `error_method="mc"` with `diag_solver="equib"`, `diag_solver="cpp_fast"`, and `diag_solver="f90_fast"`.
- Updated examples README and user-guide documentation for the dedicated Monte Carlo backend benchmark.

## v0.2.00 — 2025-08-28

- Renamed the Fortran source file from `ct_populations_f90.f90` to `ct_populations.f90`.
- Added compiled Monte Carlo diagnostic entry points with the agreed names:
  - C++: `ct_solve_temperature_mc`, `ct_solve_density_mc`
  - Fortran90: `ct_f90_solve_temperature_mc`, `ct_f90_solve_density_mc`
- Added Python ctypes wrappers `cpp_backend.solve_temperature_mc`, `cpp_backend.solve_density_mc`, `f90_backend.solve_temperature_mc`, and `f90_backend.solve_density_mc`.
- Routed `error_method="mc"` with `diag_solver="cpp_fast"` or `diag_solver="f90_fast"` through the compiled MC solvers when available, falling back to the existing Python loop if the optional library is unavailable.
- Updated build files and documentation references for the renamed Fortran source.


## v0.1.99 — 2025-08-27

- Added `DiagnosticResult`, a small container for deterministic/Monte Carlo diagnostic results.
- Added line-flux input support to `calc_temperature(...)` and `calc_density(...)` via `line_fluxes={...}`.
- Added line-flux-level Monte Carlo propagation with `error_method="mc"`, `nsample=...`, and `random_seed=...`.
- Monte Carlo mode samples the individual line fluxes before constructing diagnostic ratios, so summed numerator/denominator lines and asymmetric errors propagate naturally.
- Added propagation of a `DiagnosticResult` into a downstream diagnostic, e.g. using a sampled temperature distribution in `calc_density(...)`.
- Added `examples/diagnostic_monte_carlo.py`.
- Updated documentation and examples README for line-flux-level uncertainty propagation.

## v0.1.98 — 2025-08-26

- Added an experimental optional Fortran90 shared-library backend in `src/chianti_tools/f90`.
- Added `libctpop_f90.so` build support with a simple `Makefile` and `build_lib.sh`.
- Added `chianti_tools.f90_backend` with ctypes loading, population solving, and coarse-to-fine diagnostic loops.
- Added `pop_solver="f90"` for the Fortran population backend.
- Added `diag_solver="f90"` / `diag_solver="f90_fast"` for the Fortran diagnostic-loop backend.
- Updated diagnostic and population benchmark examples to include the Fortran backend when available.
- Added tests for the Fortran backend on synthetic rate matrices.


## v0.1.97 — 2025-08-25

- Added `diag_solver="cpp_fast"` as the new optional full C++ diagnostic-loop backend.
- Added the C++ entry point `ct_solve_temperature_equib(...)`, which performs the coarse-to-fine temperature diagnostic loop inside `libctpop.so`, including effective-collision-strength interpolation, rate-matrix construction, population solves, and line-ratio evaluation.
- Reused the C++ density diagnostic entry point for `diag_solver="cpp_fast"` density diagnostics.
- Added `cpp_backend.solve_temperature_equib(...)` to expose the new C++ temperature diagnostic loop through `ctypes`.
- Updated `examples/benchmark_diagnostic_solvers.py` to benchmark `O III Te cpp_fast` and `S II Ne cpp_fast`.
- Kept `diag_solver="cpp"` as the v0.1.96 density-only C++ path and documented `cpp_fast` as the preferred full C++ diagnostic-loop solver.


## v0.1.96 — 2025-08-24

- Added a simple `src/chianti_tools/cpp/Makefile` for building the optional C++ backend with `make`.
- Added a C++ fixed-temperature density-diagnostic solver, exposed through `diag_solver="cpp"`.
- Added `cpp_backend.solve_density_equib(...)` to run the C++ coarse-to-fine density diagnostic loop from precomputed radiative and collisional rate components.
- Updated `examples/benchmark_diagnostic_solvers.py` to benchmark `S II Ne cpp` when `libctpop.so` is available.
- Kept `diag_solver="cpp"` focused on density diagnostics for this release; temperature diagnostics still use the Python grid/equib loops because temperature-dependent collision-strength interpolation remains in Python.


## v0.1.95 — 2025-08-23

- Added an optional C++ shared-library population backend.
- Added ``src/chianti_tools/cpp/ct_populations.cpp`` and ``build_lib.sh`` for building ``libctpop.so``.
- Added ``chianti_tools.cpp_backend`` with ctypes loading, library discovery, and C++ population solving from rate matrices.
- Updated ``calc_populations(..., pop_solver=...)`` so ``pop_solver="cpp"`` requires the shared library and ``pop_solver="auto"`` uses it when available, otherwise falling back to NumPy.
- Added ``examples/benchmark_population_solvers.py`` to compare NumPy and optional C++ population backends.
- Updated tests and documentation for the optional backend.


## v0.1.93 — 2025-08-22

- Added the first observational emission-line-table workflow in `chianti_tools.obs`.
- Added `LineTable`, `read_line_table`, `read_cds_line_table`, `select_object`, `parse_line_label`, `make_line_label`, `classify_line`, `get_line_intensity`, and `calc_line_ratio_from_table`.
- Added support for CDS/VizieR pipe-delimited `table4.dat` style line lists from Danehkar (2021, ApJS, 257, 58).
- Added blend detection, compact labels such as `O3_5007A`, CHIANTI-style ion names such as `o_iii`, and basic line-kind classification (`CEL`, `RL`, `H`, `unknown`).
- Added `examples/observational_line_table.py`.
- Updated README, examples README, Markdown guide, Sphinx guide, and LaTeX guide with observational line-list workflow documentation.


## v0.1.92 — 2025-08-21

- Restored the public `SMC` and `LMC` laws to smooth chianti-tools SMC/LMC-style curves.
- Kept `GAL`, `GAL2`, `CCM`, `JBK`, and `FM` aligned with the pyEQUIB-style public interface where appropriate.
- Removed the jagged pyEQUIB/IRAF-style SMC/LMC behavior from the public `SMC`/`LMC` laws.
- Updated `redlaw_x(...)`, tests, examples, and documentation for the revised SMC/LMC behavior.

## v0.1.91 — 2025-08-20

- Aligned the public reddening-law API with pyEQUIB: `GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, and `LMC`.
- Removed duplicate `IRAF_*` extinction-law aliases from the public law list and top-level exports because the corresponding pyEQUIB names now perform those tasks directly.
- Implemented a real Fitzpatrick--Massa/Fitzpatrick `FM` law with `fmlaw="GAL"`, `fmlaw="LMC2"`, and `fmlaw="AVGLMC"` options, instead of falling back to CCM.
- Updated `redlaw_x(...)` to support the pyEQUIB public laws, including `FM` with `fmlaw` variants.
- Updated extinction-law examples, documentation, and tests for the pyEQUIB-style public API.


## v0.1.90 — 2025-08-19

- Changed the public `GAL`, `SMC`, and `LMC` reddening-law names to follow the pyEQUIB/IRAF-style implementations directly.
- `GAL` now uses the Seaton (1979) + Howarth (1983) standard Galactic law, with the CCM IR branch, as in pyEQUIB.
- `SMC` now uses the Prevot et al. (1984) SMC law as in pyEQUIB.
- `LMC` now uses the Howarth (1983) LMC law as in pyEQUIB.
- `CCM` remains a separate Cardelli, Clayton & Mathis / O'Donnell-style law and is no longer the implementation behind `GAL`, `SMC`, or `LMC`.
- Updated tests, examples, and documentation to clarify the pyEQUIB/IRAF-style behavior.


## v0.1.89 — 2025-08-19

- Added `examples/extinction_law_values.py`, which prints validation tables of `f(lambda)` and `X(lambda)` at common nebular wavelengths for selected extinction laws.
- Added `redlaw_x(..., law="IRAF_JBK")` support using the conventional nebular `c(Hbeta) ~= 1.47 E(B-V)` scaling for the IRAF JBK f(lambda) table.
- Expanded the Markdown/Sphinx/LaTeX docs with a short "which law should I use?" note for the extinction laws.
- Updated the examples README and documentation to include the new extinction-law values example.

## v0.1.88 — 2025-08-18

- Removed `IRAF_SMC` and `IRAF_LMC` from `examples/extinction_law_plot.py` so the default comparison plot focuses on smoother commonly compared curves.
- Corrected the IRAF/STSDAS LMC port in `redlaw_iraf_lmc(...)` to use the Savage & Mathis optical/IR table for `x <= 1.82` before the Howarth (1983) polynomial branches, matching the IRAF source logic.
- Updated `redlaw_iraf_smc(...)` and `redlaw_iraf_lmc(...)` to compute their Hbeta normalization from the same internal `X(lambda)` implementation instead of fixed rounded constants.
- Updated `redlaw_x(...)` to return the direct IRAF SMC/LMC `X(lambda)` helpers.


## v0.1.87 — 2025-08-18

- Added ``law=`` as an alias for ``ext_law=`` in ``chianti_tools.ext.redlaw`` and the main dereddening helpers.
- Added ``chianti_tools.ext.redlaw_x(...)`` to return the extinction-curve form ``X(lambda) = A(lambda)/E(B-V)`` for supported laws.
- Added ``examples/extinction_law_plot.py`` to plot several available extinction laws in terms of ``X(lambda)``.
- Updated the examples README and user-guide documentation to mention the new extinction-law plotting example and the ``law`` alias.


# v0.1.86 — 2025-08-18

- Added explicit IRAF/STSDAS-compatible reddening-law options under `IRAF_*` names while preserving the historical `GAL2`, `CCM`, `JBK`, `SMC`, and `LMC` behavior.
- Added `ext.list_ext_laws()` and public helpers for `redlaw_iraf_gal`, `redlaw_iraf_gal1`, `redlaw_iraf_gal2`, `redlaw_iraf_gal3`, `redlaw_iraf_ccm`, `redlaw_iraf_jbk`, `redlaw_iraf_smc`, and `redlaw_iraf_lmc`.
- Documented the new IRAF-compatible extinction-law names in the README, Markdown/Sphinx guide, and LaTeX guide.
- Added tests against reference H-alpha `f(lambda)` values for the IRAF-style reddening laws.


# v0.1.85 — 2025-08-17

- Cleaned LaTeX section/subsection titles so package and module names use `\texttt{...}` where appropriate, for example `Installing \texttt{chianti-tools}` and `\texttt{chianti_tools.rc}`.
- Restored the LaTeX `listings` Python highlighting style to match the earlier v0.1.81 guide, including the light code background and blue/red/green syntax colors.
- Kept automatic LaTeX section numbering and converted appendix titles to use LaTeX appendix numbering rather than manual `Appendix A/B` text.


# v0.1.84 — 2025-08-17

- Fixed the LaTeX user guide so section and subsection numbering is automatic instead of manually embedded in headings.
- Cleaned LaTeX math rendering for H$\beta$, H$\alpha$, and reddening equations, including the relative and absolute dereddening formulae.
- Enabled Python syntax highlighting for LaTeX `listings` blocks and explicitly disabled visible-space markers in code examples.
- Replaced the `chianti_tools.ext` API-summary pseudo-code block with normal explanatory prose.


# v0.1.83 — 2025-08-17

- Reworked `README.md` into a concise project overview instead of duplicating the full user guide.
- Regenerated and cleaned the LaTeX user guide as a print-oriented companion to the Markdown guide.
- Promoted LaTeX section hierarchy, added table of contents, improved code-block styling, and removed the duplicate top-level Markdown title artifact.
- Kept the expanded explanatory prose in the full Markdown/Sphinx user guide from v0.1.82.


## v0.1.82 — 2025-08-16

- Expanded descriptive prose in the Markdown/Sphinx/README user guides so subsections introduce the examples before code blocks.
- Regenerated the LaTeX user guide from the expanded Markdown content so the LaTeX guide matches the Markdown guide more closely.
- Kept the update documentation-only; no runtime API or solver behavior changed.


## v0.1.81 — 2025-08-15

- Removed very low-level CHIANTI parser/data-container helpers from the top-level `chianti_tools` namespace so they remain internal implementation details in their modules.
- Expanded X-ray helper documentation for wavelength/energy conversion, line windows, band parsing, spectrum integration, local volume emissivity, transition matching, coronal fallback, and optional AtomDB/APEC benchmark utilities.
- Documented alias/helper functions for CEL and RL wavelength/energy availability helpers, radio--Hbeta extinction, and extinction-correction wrappers.
- Replaced the README with the workflow-oriented user guide so package-layer/design notes remain in the appendix instead of the front matter.
- Synced the LaTeX guide with the expanded Markdown guide content.


## v0.1.80 — 2025-08-14

- Restored fuller user-guide content from the v0.1.76 documentation into the reorganized workflow structure.
- Reintroduced the Package Layers and Supported CHIANTI Layouts tables.
- Expanded recombination-line documentation with H I, He I, He II, heavy-element RL, wavelength/energy, vectorized, and generic dispatcher examples.
- Restored fuller classical ICF and reddening/extinction examples in the current organized subsections.
- Synced the Markdown, Sphinx Markdown, and LaTeX user guides.


## v0.1.79 — 2025-08-14

- Kept the main user guide workflow-oriented and added appendix material for package layers and design notes.
- Added an appendix explaining the full-versus-minimal CHIANTI data philosophy, including why ChiantiPy benchmarks need a full uncleaned CHIANTI database while core chianti-tools CEL workflows can use a cleaned/minimal database.
- Added the same appendix material to the Markdown, Sphinx Markdown, and LaTeX user guides.


## v0.1.78 — 2025-08-13

- Expanded the reorganized Markdown, Sphinx, and LaTeX user-guide subsections with explanatory prose instead of bare code snippets.
- Restored alternative examples for temperature diagnostics, density diagnostics, built-in diagnostic shortcuts, explicit numerator/denominator syntax, level-string syntax, cross Te--ne diagnostics, emissivity/ratio grids, plotting, and CEL ionic abundances.
- Added `return_info=True` abundance examples so users can record the wavelength matches used in abundance calculations.


## v0.1.77 — 2025-08-13

- Reorganized the main user guide around workflow-oriented sections: installation/data setup, quick start, CELs, RLs, abundances/ICFs, extinction, X-ray helpers, validation, examples, and API summary.
- Moved long benchmark details out of the main user guide, leaving concise run commands and pointing to `docs/validation_report.md`.
- Regrouped `examples/README.md` into Basic CEL examples, Recombination-line examples, Diagnostics and abundance workflows, Extinction and ICF workflows, Plotting examples, and External benchmark examples.
- Added the explicit reddening formulas for Hβ-normalized relative intensities and absolute fluxes.
- Removed unnecessary `np.float64(...)` usage from examples, keeping plain Python floats for user-facing examples.


## v0.1.76 — 2025-08-12

- Added `ext.c_hbeta_from_radio_hbeta(...)` / `ext.c_hbeta_from_radio(...)` for the Milne & Aller (1975) 5 GHz radio--Hbeta extinction relation used in nebular PN work.
- Updated `examples/reddening_extinction.py` and the Markdown/Sphinx/LaTeX user guides with the radio--Hbeta `c(Hbeta)` example.
- Clarified that `ext.deredden_intensity(...)` is the line dereddening helper, distinct from the radio--Hbeta extinction estimator.


## v0.1.75 — 2025-08-11

### Added

- Added `ext.apply_extinction_correction(...)` and `ext.deredden_intensity(...)` for the Eq. (1)-style nebular extinction correction.
- The default form applies the H-beta-relative correction `I(lambda) = F(lambda) * 10**(c(Hbeta) * f(lambda))`; `relative=False` applies the absolute-flux correction `I(lambda) = F(lambda) * 10**(c(Hbeta) * (1 + f(lambda)))`.
- Updated the reddening/extinction example and Markdown/Sphinx/LaTeX guides.


# v0.1.73 — 2025-08-11

- Corrected and documented the classical ICF module against the Kingsburgh & Barlow (1994) Appendix A formulas.
- Updated the oxygen formula string to `O/H = (O+ + O++) * (1 + He++/He+)^(2/3)` and added reference-rich notes to ICF results.
- Corrected the argon formula to use `Ar/H = (Ar++ + Ar3+ + Ar4+) / (1 - N+/N)` and retained the `Ar/H = 1.87 * Ar++` case when only Ar++ is observed.
- Added the Kingsburgh & Barlow S-only case: if only S+ is supplied, S++ is inferred using `S++ = S+ * [4.677 + (O++/O+)^0.433]` before applying the sulphur ICF.
- Clarified the chlorine helper as the Liu et al. (2000) `Cl/H = Cl++ * (S/S++)` prescription.
- Reorganized the user guides so built-in CEL diagnostics/common line lists and classical ICF helpers are top-level sections rather than subsections of the X-ray benchmark material.


# v0.1.72 — 2025-08-10

- Added `chianti_tools.icf`, a post-processing module for classical planetary-nebula ionization correction factors.
- Added `ICFResult`, `list_icf_schemes()`, `calc_element_abundance()`, `calc_total_abundances()`, and element-specific helpers for He, O, N, Ne, S, Ar, Cl, and C.
- Added classical abundance-ratio helpers `calc_n_over_o()`, `calc_ne_over_o()`, and `calc_c_over_o()`.
- Added abundance-discrepancy helpers `calc_adf()`, `calc_log_adf()`, and `calc_adf_log10()`.
- Exported the ICF helpers at top level as `ct.calc_element_abundance(...)`, `ct.calc_adf(...)`, etc.
- Added `examples/pn_icf_abundance_workflow.py` and Markdown/Sphinx/LaTeX documentation for classical ICF workflows.


# v0.1.70 — 2025-08-09

- Fixed wavelength-ratio temperature diagnostics so multiple mathematical roots choose the physically relevant nebular root near the default 10,000 K guess instead of a spurious very-low-temperature root.
- Added the built-in CEL diagnostics/common line-list section correctly inside the LaTeX user guide before `\end{document}` and fixed malformed listing commands.
- Restored the `XUVTOP` requirement in `examples/benchmark_pyneb.py` and uses that path for chianti-tools calls without writing to the saved datapath.
- Sped up `examples/benchmark_chiantipy.py` by caching ChiantiPy emissivity calculations and fetching multiple diagnostic lines from one ChiantiPy ion object where possible.


# v0.1.69 — 2025-08-08

- Added built-in CEL diagnostic definitions with `ct.list_diagnostics()`, `ct.get_diagnostic()`, `ct.calc_temperature_diagnostic()`, and `ct.calc_density_diagnostic()`.
- `ct.calc_temperature()` and `ct.calc_density()` now accept a `diagnostic=...` name such as `[O III] 4363/(5007+4959)` or `[S II] 6731/6716`.
- Added a compact common CEL line-label catalog with `ct.list_lines()`, `ct.get_line()`, `ct.get_line_label()`, and `ct.print_line_list()`.
- Added `examples/builtin_diagnostics.py`.


# v0.1.68 — 2025-08-07

- Fixed the diagnostic-grid overlay annotation so the solution label uses a real line break instead of displaying `\n`.
- Sped up `ct.calc_ratio_grid()` by solving the statistical-equilibrium system once per grid point and reusing the population vector for both numerator and denominator emissivities.
- Updated diagnostic-plot documentation to note that large grids still require one solve per `(T_e, n_e)` point.


# v0.1.67 — 2025-08-06

- Updated `examples/diagnostic_grid_plot.py` titles to use flux notation `F(...)` instead of luminosity notation `L(...)`.
- Added a second output figure, `diagnostic_grid_overlay.png`, showing the [O III] temperature contour and [S II] density contour together with their cross-diagnostic solution point.


# v0.1.66 — 2025-08-06

- Updated `examples/diagnostic_grid_plot.py` to use a PyNeb-style diagnostic-diagram layout: `log10(ne)` on the x-axis, `Te` on the y-axis, and contours of `log10` line ratios for `[O III] 4363/(5007+4959)` and `[S II] 6731/6716`.
- Improved contour levels and labels for the diagnostic-grid plotting example.


## v0.1.65 — 2025-08-06

- Added optional plotting example `examples/diagnostic_grid_plot.py`.
- The example uses `ct.calc_ratio_grid()` with Matplotlib to plot contour diagrams for `[O III] 4363/(5007+4959)` and `[S II] 6731/6716`.
- Updated README, examples README, and Markdown/Sphinx/LaTeX user guides to mention the plotting example.


## v0.1.64 — 2025-08-05

- Updated the cross temperature-density examples to use a more typical [O III] diagnostic ratio, `temp_ratio=0.01`, for `ct.calc_cross_temden(...)`.
- Updated the example script and Markdown, Sphinx, and LaTeX user guides accordingly.


## v0.1.63 — 2025-08-04

- Commented example `ct.set_root(...)` and `rc.set_rc_root(...)` calls so examples no longer overwrite saved datapath settings by default.
- Improved `ct.calc_cross_temden(...)` by pre-loading atomic data once per ion and choosing the diagnostic root closest to the current iteration. This avoids spurious very-low-temperature roots in coupled diagnostics such as `[N II] 5755/6548` with `[S II] 6731/6716` and makes the helper faster.
- Added internal solver guess support for temperature and density diagnostics used by the cross-diagnostic iteration.


## v0.1.62 — 2025-08-04

- Added PyNeb-inspired CEL helpers: `ct.print_transition()`, `ct.calc_emissivity_grid()`, `ct.calc_ratio_grid()`, and `ct.calc_cross_temden()`.
- Expanded `examples/temperature_density_abundance_examples.py` to demonstrate transition reporting, emissivity grids, ratio grids, and coupled temperature-density iteration.
- Updated Markdown, Sphinx, and LaTeX user guides with the new helpers.


## v0.1.61 — 2025-08-03

- Added explicit LaTeX user-guide examples for `wave_ratio=` in `ct.calc_temperature()` and `ct.calc_density()`.
- The LaTeX guide now shows both the `upper_wave`/`lower_wave` style and the compact expression style, e.g. `wave_ratio="(6731+6716)/4069"` and `wave_ratio="6731/6716"`.


## v0.1.60 — 2025-08-03

- Added safer CEL wavelength matching/reporting helpers: `ct.match_wavelength()`, `ct.match_wavelengths()`, and `ct.match_wave_ratio()`.
- Added `return_info=True` metadata for wavelength-based `ct.calc_emissivity()` and `ct.calc_abundance()`.
- Added compact wavelength-ratio expressions for diagnostics, for example `wave_ratio="4363/(5007+4959)"` and `wave_ratio="6716/6731"`.
- Updated `examples/temperature_density_abundance_examples.py` and user-guide examples to show expression-based diagnostics and match reports.


## v0.1.59 — 2025-08-02

- Reorganized wavelength-based CEL examples in the Markdown, Sphinx, and LaTeX user guides so they appear inside the relevant Temperature, Density, Emissivity, and CEL Ionic Abundance subsections.
- Removed the standalone "Wavelength-based diagnostics and emissivities" section from the user guides.
- Fixed LaTeX typos in the wavelength-based diagnostics block, including the malformed `\begin{lstlisting}` and stray `oindent` text.


## v0.1.58 — 2025-08-01

- Added wavelength-based CEL diagnostic and emissivity shortcuts.
- `ct.calc_temperature()` and `ct.calc_density()` now accept `upper_wave=` and `lower_wave=` wavelength expressions such as `"6731+6716"` and `"4069"`.
- `ct.calc_emissivity()` and `ct.calc_abundance()` now accept `wave=`, for example `wave="5007"` for [O III] 5007.
- Wavelengths are matched to the nearest available CHIANTI `.wgfa` transition, optionally restricted by `level_num`.
- Updated `examples/temperature_density_abundance_examples.py` and the Markdown/Sphinx/LaTeX user guides to show the simpler PyNeb-like wavelength style while retaining the explicit level-string API for controlled or ambiguous cases.


## v0.1.57 — 2025-07-31

- Simplified `examples/temperature_density_abundance_examples.py` to use the compact ion-name API.
- The example now calls `ct.calc_temperature("s_ii", ...)`, `ct.calc_density("s_ii", ...)`, `ct.calc_emissivity("o_iii", ...)`, `ct.calc_abundance("o_iii", ...)`, `ct.calc_populations("s_ii", ...)`, and `ct.calc_crit_density("s_ii", ...)` directly, without manually reading and passing `elj_data`, `omij_data`, `aij_data`, or H I recombination data.
- Updated documentation and example notes to clarify that explicit-data style remains available but is not needed for simple use cases.


## v0.1.56 — 2025-07-30

- Added `ct.update_chianti()`, a convenience wrapper equivalent to `ct.download_chianti("latest", overwrite=True)`.
- Documented explicit CHIANTI replacement with `ct.download_chianti("latest", overwrite=True)` and version-specific replacement such as `ct.download_chianti("10", overwrite=True)`.
- Exported `update_chianti` from the top-level `chianti_tools` namespace.


## v0.1.55 — 2025-07-29

- Removed redundant unversioned Cloudy validation compatibility files; the package now keeps only versioned Cloudy 17.02 and Cloudy 25.00 selected-line tables.
- Updated the LaTeX guide to allow long paths and code-like filenames to break cleanly in generated PDFs using path-aware wrapping.
- Updated Cloudy validation documentation to reference the explicit versioned CSV/emissivity files only.


## v0.1.54 — 2025-07-28

- Added Cloudy 25.00 selected-line validation data alongside the existing Cloudy 17.02 table for the O III + H I benchmark.
- Updated `examples/benchmark_cloudy.py` to compare chianti-tools line ratios against both bundled Cloudy 17.02 and Cloudy 25.00 CSV outputs by default.
- Documented that Cloudy 17.02 reports CHIANTI v7.1.4 for some ionic emission data, while Cloudy 25.00 reports reprocessed CHIANTI 10.1 data; chianti-tools uses the selected CHIANTI folder directly.
- Updated the Cloudy validation README, user guides, validation reports, and package data for the two-version Cloudy benchmark.


## v0.1.53 — 2025-07-27

- Removed the large Cloudy `cloudy_o3_hydrogen_lines_intensity.txt` validation output from the package.
- Updated the bundled Cloudy input and validation README so the benchmark relies only on the compact CSV and selected emissivity table.


## v0.1.52 — 2025-07-27

- Added `examples/benchmark_cloudy.py` as a file-based Cloudy 17.02 O III + H I line-ratio benchmark.
- Added bundled Cloudy validation files under `docs/validation/cloudy_o3_hydrogen/`, including the Cloudy input, selected-line emissivity/intensity outputs, a compact CSV table, and README provenance.
- The Cloudy benchmark compares robust ratios such as Halpha/Hbeta, [O III] 5007/4959, and [O III] 4363/5007; [O III]/Hbeta values are printed only as model context because they depend on Cloudy's ionization balance and normalization.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, validation reports, and packaging manifest for the Cloudy validation files.


## v0.1.51 — 2025-07-26

- Updated `docs/validation/xstar_test_lines/README.md` to record the exact XSTAR model names requested for the bundled CSV files: `xstar_o7_xi15` for the O VII triplet and `xstar_o_ne_xi3` for O VIII Ly-alpha.
- Clarified that `xstar_o7_triplet_lines.csv` is extracted from `xstar_o7_xi15/xout_lines1.fits` for O VII between 21.4 and 22.2 Angstrom, and `xstar_o8_lya_lines.csv` is extracted from `xstar_o_ne_xi3/xout_lines1.fits` for O VIII between 18.8 and 19.1 Angstrom.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, and validation reports to point to the exact XSTAR command provenance.


## v0.1.50 — 2025-07-25

- Added `examples/benchmark_xstar.py` as a lightweight XSTAR wavelength/transition-identification benchmark.
- Bundled only the CSV validation line lists `docs/validation/xstar_test_lines/xstar_o8_lya_lines.csv` and `docs/validation/xstar_test_lines/xstar_o7_triplet_lines.csv`; XSTAR FITS files are intentionally not included.
- Added `docs/validation/xstar_test_lines/README.md` with the XSTAR run commands and FITS-to-CSV extraction commands used to produce the bundled line lists.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, and validation reports to explain that XSTAR `emit_outward` values are full model outputs and are not compared directly against local CHIANTI emissivity coefficients.


## v0.1.49 — 2025-07-24

- Added an explicit pyEQUIB benchmark note explaining that pyEQUIB uses AtomNeb FITS data from `atomic-data/chianti90`, while chianti-tools uses the selected CHIANTI folder directly. The comparison validates solver and `print_ionic` bookkeeping rather than identical atomic datasets.
- Kept the PyNeb weak-transition note in the benchmark output and documentation.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, and validation reports.


## v0.1.48 — 2025-07-23

- Added the weak-transition note to the PyNeb benchmark: very weak transitions may be zero in CHIANTI-style data and tiny nonzero in PyNeb's default dataset; this reflects atomic-data differences rather than a numerical failure.
- Removed unnecessary `XUVTOP` setup instructions from `examples/benchmark_pyneb.py` and `examples/benchmark_atomdb.py`; `XUVTOP` remains required only for `examples/benchmark_chiantipy.py`.
- `benchmark_pyneb.py` and `benchmark_atomdb.py` now use the saved/default chianti-tools CHIANTI root, with `CHIANTI_ROOT` as an optional override.
- Added `examples/benchmark_pyequib.py` as an optional pyEQUIB/AtomNeb comparison for O III `print_ionic` output using user-supplied AtomNeb FITS data.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, and validation reports for the PyNeb, pyEQUIB, and AtomDB benchmark usage.


## v0.1.47 — 2025-07-22

- Added `examples/benchmark_pyneb.py` as an optional PyNeb comparison for O III `print_ionic`-style output.
- The PyNeb benchmark compares level populations, critical densities, and transition emissivity coefficients for `ct.print_ionic("o_iii", 10000, 1000, level_num=5)` against `pn.Atom("O", 3).printIonic(...)`.
- The example prints PyNeb's default O III atom/collision files and notes that typical defaults use `o_iii_atom_FFT04-SZ00.dat` and `o_iii_coll_SSB14.dat`, so small differences from CHIANTI 11 results are expected atomic-data differences.
- Updated README, examples README, Markdown/Sphinx/LaTeX user guides, and validation reports to point to the new PyNeb benchmark.


## v0.1.46 — 2025-07-21

- Updated the LaTeX Python listings style to hide line numbers in code examples.
- Kept Python syntax highlighting, frames, wrapping, background shading, and quote handling unchanged.


## v0.1.45 — 2025-07-21

### Changed

- Updated the LaTeX user guide listings configuration with a dedicated Python syntax-highlighted style.
- Python code examples in `docs/latex/user_guide.tex` now use the highlighted `ctpython` listings style, while shell and plain-text listings remain available for non-Python blocks.


## v0.1.44 — 2025-07-20

- Expanded `ct.get_wavelengths()` / `ct.get_energies()` documentation in the Markdown, Sphinx, and LaTeX user guides.
- Added explicit CEL wavelength/energy helper examples showing `level_num`, unit conversion, metadata output, and aliases.
- Corrected the LaTeX reddening/extinction wording for `examples/reddening_extinction.py`, including escaped underscores and H$\alpha$/H$\beta$ notation.


## v0.1.43 — 2025-07-20

- Added CEL wavelength and photon-energy listing helpers: `ct.get_wavelengths()` and `ct.get_energies()`.
- Added `available_wavelengths` and `available_energies` aliases.
- Added unit conversion support for CEL listings: `A`/`Angstrom`, `um`, `cm`, `eV`, and `keV`.
- Added `return_info=True` metadata output with lower/upper level numbers and A-values.
- Added `examples/cel_wavelengths.py` and updated user-guide documentation.


## v0.1.42 — 2025-07-19

- Fixed interactive download defaults so stale pytest temporary paths stored in `datapath` are ignored.  If no valid saved data root exists, CHIANTI downloads default to `chianti-tools/chianti` and rc_data downloads default to `chianti-tools/rc_data`.
- Prevented pytest temporary roots from being written back to the packaged `datapath` file when tests call `set_root(...)` or `set_rc_root(...)`.
- Shipped a clean template `datapath` file with no machine-specific entries.
- Updated README and user-guide wording to say that only valid saved data roots are used as defaults.


## v0.1.41 — 2025-07-18

- Shortened the CHIANTI cleaning confirmation prompt to: `Remove unnecessary files from the CHIANTI folder and keep only .elvlc, .wgfa, .scups/.splups?`
- Added lightweight terminal progress indicators to `ct.download_chianti(...)` and `rc.download_rc()` / `ct.download_rc()`.
- Kept the v0.1.40 persistent `datapath` behavior: interactive downloads ask for a destination, Enter accepts the saved/default path, and chosen paths are remembered for later imports.


## v0.1.40 — 2025-07-18

- Added persistent data-root tracking through a small `chianti-tools/datapath` file.  The file stores saved `chianti=...` and `rc_data=...` paths so later imports can find externally downloaded data automatically.
- Updated `ct.download_chianti("latest")` so interactive calls ask for the download destination; pressing Enter uses the saved path when available, otherwise `chianti-tools/chianti`.  The existing clean prompt is now the default behavior for direct interactive downloads.
- Updated `rc.download_rc()` / `ct.download_rc()` so interactive calls ask for the `rc_data` destination; pressing Enter uses the saved path when available, otherwise `chianti-tools/rc_data`.
- Import-time download prompts now use the same destination-selection behavior and save the chosen paths in `datapath`.
- Updated examples to use `../chianti` instead of the older `../chianti11` default path.
- Updated README, user guide, Sphinx user guide, LaTeX guide, examples README, and tests for the new data-path behavior.


## v0.1.39 — 2025-07-17

- Added conservative interactive import-time data checks.
- `import chianti_tools as ct` now checks whether the bundled `chianti-tools/chianti` directory is available.  In an interactive session, if it is missing, the package asks whether to download the latest saved CHIANTI database.
- `from chianti_tools import rc` / importing `chianti_tools.rc` now checks whether bundled `chianti-tools/rc_data` is available.  In an interactive session, if it is missing, the package asks whether to download AtomNeb/rc2atomneb `rc_data`.
- The prompts are disabled automatically in non-interactive scripts, tests, and batch jobs, and can be suppressed explicitly with `CHIANTI_TOOLS_NO_PROMPT=1`.
- Added public helpers `ct.prompt_download_chianti_if_missing()` and `rc.prompt_download_rc_if_missing()` / `ct.prompt_download_rc_if_missing()`.
- Added tests for non-interactive no-op behavior and accepted interactive downloads without performing network access during tests.


## v0.1.38 — 2025-07-16

- Updated `examples/reddening_extinction.py` so it demonstrates both a fixed intrinsic Balmer decrement (`Halpha/Hbeta = 2.86`) and a temperature/density-dependent decrement computed from SH95 H I recombination emissivities with `rc.calc_emiss_h_i_rl(...)`.
- Updated `README.md`, `docs/user_guide.md`, `docs/sphinx/user_guide.md`, `docs/latex/user_guide.tex`, and `examples/README.md` to document using H I recombination emissivities for Balmer-decrement reddening estimates.


## v0.1.37 — 2025-07-15

### Added

- Added `examples/h_i_series_recombination.py`, demonstrating H I SH95 case-B emissivities for multiple Balmer and Paschen lines, vectorized H I wavelength calls, generic `calc_emiss_rl("h_i", ...)` usage, and optional PPB91 H I wavelength handling.
- Expanded `examples/h_i_recombination.py` to include selected H gamma, H delta, and Paschen-line examples in addition to H alpha/H beta.

### Documentation

- Updated the H I recombination sections in `docs/user_guide.md`, `docs/sphinx/user_guide.md`, `docs/latex/user_guide.tex`, `README.md`, and `examples/README.md` to point to the new multi-line H I example.

## v0.1.36 — 2025-07-14

### Added

- Added H I recombination-line helpers: `read_h_i_aeff()`, `calc_emiss_h_i_rl()`, `calc_emiss_h_beta()`, `calc_emiss_h_alpha()`, `get_h_i_wavelengths()`, and `get_h_i_energies()`.
- The generic recombination dispatcher now supports `h_i`, so `calc_emiss_rl("h_i", T, ne, 4861.33)`, `get_rl_wavelengths("h_i")`, and `get_rl_energies("h_i")` work.
- Added wavelength/energy unit conversion support to `get_h_i_wavelengths`, `get_he_i_wavelengths`, `get_he_ii_wavelengths`, and `get_rl_wavelengths`: `unit="A"`/`"Angstrom"`, `"um"`, `"cm"`, `"eV"`, and `"keV"`.
- Added energy convenience wrappers: `get_h_i_energies`, `get_he_i_energies`, `get_he_ii_energies`, and `get_rl_energies`; default energy unit is eV.

### Notes

- The H I default source is SH95 case B (`rc_SH95/h_ii_aeff_b.dat`), matching pyEQUIB's H beta/H alpha SH95-grid convention. PPB91 H I support is available when a compatible `rc_PPB91/h_ii_aeff.dat` table exists in the local `rc_data` tree.

## v0.1.35 — 2025-07-14

### Documentation and validation

- Added `examples/xray_helpers.py`, a compact example for `xray.line_volume_emissivity(...)`, `xray.chianti_coeff_for_pairs_with_coronal_fallback(...)`, `xray.atomdb_linelist_energy_coeff(...)`, and `xray.spectrum_band_coefficients(...)`.
- Added a dedicated X-ray line and band helper section to `docs/user_guide.md` and `docs/sphinx/user_guide.md`, with short usage snippets for CHIANTI line scaling, coronal direct-excitation fallback, AtomDB line-list conversion, and binned spectrum band integration.
- Added `docs/validation_report.md`, summarizing the current ChiantiPy and AtomDB/APEC CIE validation state based on the latest local benchmark logs.
- Updated `examples/benchmark_atomdb.py` to include a second H-like X-ray benchmark line, Ne X Ly-alpha, alongside the O VIII Ly-alpha complex.
- Updated README and examples documentation to point users to the ChiantiPy and AtomDB validation examples and to the new validation report.


## v0.1.34 — 2025-07-13

- Updated `examples/benchmark_atomdb.py` to report clearer CHIANTI coefficient labels: `n-level population-solver coeff`, `coronal direct-excitation coeff`, and `selected CHIANTI coeff`.
- The AtomDB benchmark now prints both the full CHIANTI O VIII Ly-alpha wavelength-matched complex and the CHIANTI subset matching the selected AtomDB upper levels.
- Restored the AtomDB/APEC CIE broad-band benchmark in addition to the line-list benchmark, while clearly stating that AtomDB bands are full line+continuum CIE/APEC bands and CHIANTI band sums include only the selected O VIII Ly-alpha complex.
- Added `xray.chianti_coeff_for_pairs_with_coronal_fallback()` for explicit CHIANTI transition-pair coefficient comparisons.


## v0.1.33 — 2025-07-12

- Updated `examples/benchmark_atomdb.py` to compare against AtomDB/APEC CIE `return_linelist` rows rather than a spectrum-integrated wavelength window.
- Added AtomDB line-list helper utilities in `chianti_tools.xray` for filtering structured PyAtomDB line lists and converting photon line emissivities to energy coefficients.
- The AtomDB benchmark now filters the O VIII Ly-alpha complex to H-like oxygen lines decaying to the ground level and explicitly excludes lower-ion satellite/blend rows in the same wavelength interval.


## v0.1.32 — 2025-07-11

- Simplified `examples/benchmark_atomdb.py` to benchmark one narrow O VIII Ly-alpha CIE/APEC line window rather than broad X-ray bands.
- Removed the broad-band AtomDB coefficient section and CHIANTI selected-line band sums from the example output to avoid mixing a line-window validation with total-band line+continuum emission.
- The example still uses PyAtomDB only as an optional external benchmark dependency and keeps AtomDB/NEI out of `chianti_tools` itself.


## v0.1.31 — 2025-07-10

### Updated

- Clarified that `examples/benchmark_atomdb.py` is a CIE/APEC benchmark and intentionally uses PyAtomDB `CIESession` plus AtomDB CIE ion fractions.
- The AtomDB benchmark now prints the CIE mode explicitly and notes that NEI/APEC spectra are not used for this CHIANTI comparison.
- Combined the duplicated O VIII Ly-alpha1/Ly-alpha2 benchmark rows into one `OVIII_Lya_complex` window spanning the full 18.967--18.973 A complex.
- The example now compares one AtomDB/APEC CIE wavelength window against the matched CHIANTI Ly-alpha line complex, making the output consistent with the CHIANTI-vs-AtomDB CIE validation plots.


## v0.1.30 — 2025-07-09

### Fixed

- Added a coronal-limit direct-excitation fallback for high-A H-like X-ray resonance lines in `chianti_tools.xray`.
- Updated `examples/benchmark_atomdb.py` to report both the population-solver coefficient and the direct-excitation fallback, using the larger value for the CHIANTI line-only comparison.


## v0.1.29 — 2025-07-09

### Added

- Added `examples/benchmark_atomdb.py`, an optional PyAtomDB/APEC X-ray comparison example.
- The example keeps AtomDB out of `chianti_tools` itself and uses PyAtomDB only as an external benchmark dependency.
- The benchmark mirrors the superwind post-processing X-ray bookkeeping: CHIANTI line coefficients are scaled as `ne*nH*abundance*ion_fraction*j_line`, while AtomDB raw photon spectra are converted with `E_keV*keV_to_erg` and then scaled by `ne*nH`.

### Updated

- Expanded `chianti_tools.xray` with reusable X-ray band/window helpers: canonical `XRAY_*` bands, band-list parsing, wavelength-window to energy-window conversion, line-window masks, photon-to-energy spectrum conversion, spectrum band integration, CHIANTI line-volume emissivity scaling, AtomDB-style volume emissivity scaling, and wavelength-based transition matching helpers.
- Added tests for the new X-ray/AtomDB benchmark helper functions.


## v0.1.28 — 2025-07-08

### Updated

- Updated `examples/benchmark_chiantipy.py` so the [S II] critical-density section prints only the direct `chianti-tools` critical densities and a clear ChiantiPy note.
- Removed the misleading ChiantiPy population-turnover proxy values, absolute differences, and relative differences from the benchmark output.
- The benchmark now states that no direct public ChiantiPy critical-density API is used here; density-grid population calculations confirm density-sensitive behavior, but population-turnover densities are not formal critical densities and should not be compared element-by-element.

### Documentation

- Updated the examples README and user guide wording for the corrected critical-density note.


## v0.1.27 — 2025-07-07

### Updated

- Updated `examples/benchmark_chiantipy.py` so the [S II] critical-density section now prints numerical ChiantiPy-derived values instead of only the placeholder note.
- The ChiantiPy critical-density comparison is obtained indirectly from a density-grid population-turnover criterion: each excited level is followed over a log-density grid, its low-density linear population extrapolation is estimated, and the reported density is where the population falls to half of that extrapolation.
- The benchmark now prints the chianti-tools values, ChiantiPy population-turnover estimates, absolute differences, and relative differences.

### Documentation

- Updated README, user guides, and examples README to describe the indirect ChiantiPy critical-density comparison.


## v0.1.26 — 2025-07-06

### Added

- Added `examples/benchmark_chiantipy.py`, an optional ChiantiPy validation script.
- The benchmark compares [S II] temperature, [S II] density, O III 5007 emissivity, and S II populations using the same `XUVTOP` CHIANTI database for ChiantiPy and `chianti-tools`.
- Added level-pair-safe ChiantiPy emissivity extraction using `lvl1`/`lvl2` arrays and the `4*pi/Ne` conversion needed to compare ChiantiPy `ion.emiss()` values with `chianti_tools.calc_emissivity()`.

### Documentation

- Updated `README.md`, `docs/user_guide.md`, `docs/sphinx/user_guide.md`, `docs/latex/user_guide.tex`, and `examples/README.md` for the new benchmark example.


## v0.1.25 — 2025-07-05

### Fixed

- Fixed `read_c_iii_rc_data()` to read PPB91 `c_iv_aeff.dat` by default for C III recombination lines.
- Fixed `read_n_iii_rc_data()` to read PPB91 `n_iv_aeff.dat` by default for N III recombination lines.
- Fixed PPB91 branching-ratio parsing: He I uses the final numeric branch column, while C/N/O/Ne PPB91 rows use the intermediate branch column, matching pyEQUIB/AtomNeb behavior.
- Fixed generic dispatcher results for the documented pyEQUIB examples:
  - `rc.calc_emiss_rl("c_iii", ..., 4647.42)`
  - `rc.calc_emiss_rl("n_iii", ..., 4640.64)`
  - `rc.calc_emiss_rl("o_ii", ..., 4613.68)`

### Added

- Added `source=` / ion-specific source keywords for C III, N III, and O II recombination helpers.


## v0.1.24 — 2025-07-04

### Added

- Added generic recombination-line dispatchers:
  - `rc.calc_emiss_rl(ion, temperature, density, wavelength, ...)`
  - `rc.calc_abund_rl(ion, temperature, density, wavelength, line_flux=..., ...)`
- Added generic recombination wavelength discovery:
  - `rc.get_rl_wavelengths(ion, ...)`
  - `rc.available_rl_wavelengths(ion, ...)`
  - typo-compatible alias `rc.get_rel_wavelengths(ion, ...)`
- Generic RL dispatch supports:
  - `he_i`, `he_ii`, `c_ii`, `c_iii`, `n_ii`, `n_iii`, `o_ii`, `ne_ii`
- Added `src/chianti_tools/ext.py`, a lightweight Reddening/Extinction Unit with
  pyEQUIB-like function names:
  - `redlaw`, `redlaw_ccm`, `redlaw_gal`, `redlaw_gal2`, `redlaw_jbk`,
    `redlaw_fm`, `redlaw_smc`, `redlaw_lmc`
  - `deredden_flux`, `deredden_relflux`
  - `c_hbeta_from_balmer`, `ebv_from_c_hbeta`, `c_hbeta_from_ebv`
- Added examples:
  - `examples/generic_recombination_dispatch.py`
  - `examples/reddening_extinction.py`

### Documentation

- Updated Markdown, Sphinx, and LaTeX user guides for generic RL dispatchers and
  the new Reddening/Extinction Unit.


## v0.1.23 — 2025-07-03

### Documentation

- Rebuilt `docs/user_guide.md` to cover the current package features:
  CHIANTI readers, data downloads, root discovery, CEL diagnostics,
  recombination-data readers, He I/He II source selection, wavelength lists,
  vectorized recombination calls, examples, and Sphinx documentation.
- Synced `docs/sphinx/user_guide.md` with `docs/user_guide.md`.
- Replaced the outdated `docs/latex/user_guide.tex` with a current LaTeX guide
  aligned with the Markdown user guide.
- Synced `README.md` with the current user guide.

### Examples

- Updated `examples/README.md`.
- Added `examples/roots_and_available_data.py`.
- Added `examples/he_wavelength_sources.py`.
- Kept and documented:
  - `download_data.py`
  - `read_o3.py`
  - `atomneb_compatible_omij.py`
  - `diagnostics_o3.py`
  - `equib_like_diagnostics.py`
  - `temperature_density_abundance_examples.py`
  - `simple_recombination.py`
  - `equib_like_recombination.py`
  - `vectorized_recombination.py`
  - `he_i_wavelength_linenum.py`

### Packaging

- Bumped package version to `0.1.23`.
- Exported He I/He II wavelength-list helpers from the top-level package.



## v0.1.22 — 2025-07-01

### Added

- Added explicit He II source selection:
  - `he_ii_source="SH95"` / `source="SH95"`
  - `he_ii_source="PPB91"` / `source="PPB91"`
- Added SH95 support for all hydrogenic He II transition wavelengths with
  `n_upper <= 25`.
- Added wavelength-list helpers:
  - `rc.get_he_i_wavelengths(...)`
  - `rc.available_he_i_wavelengths(...)`
  - `rc.get_he_ii_wavelengths(...)`
  - `rc.available_he_ii_wavelengths(...)`
- Added `rc.he_ii_wavelength_to_transition(...)`.

### Changed

- He II defaults to SH95 source for wavelength-based calculations.
- PPB91 remains available for the explicitly tabulated `he_iii_aeff.dat`
  wavelengths.


## v0.1.21 — 2025-07-01

### Added

- `rc.calc_emiss_he_ii_rl()` now accepts `wavelength=...`, defaulting to the
  legacy 4686 line when omitted.
- `rc.calc_abund_he_ii_rl()` now accepts `wavelength=...`.
- Added wavelength-array support for He II emissivity and abundance helpers.
- Added `rc.read_he_ii_line_data()` for `rc_PPB91/he_iii_aeff.dat`.

### Preserved

- The legacy 4686 result still uses the SH95 grid for backward-compatible
  pyEQUIB-style output.
- Legacy positional data input for `he_ii_aeff_data` remains supported.



## v0.1.20 — 2025-07-01

### Added

- Added vectorized list/NumPy-array support to the wavelength-based
  recombination emissivity and abundance helpers.
- Supported functions:
  - `calc_emiss_he_i_rl`, `calc_abund_he_i_rl`
  - `calc_emiss_c_ii_rl`, `calc_abund_c_ii_rl`
  - `calc_emiss_c_iii_rl`, `calc_abund_c_iii_rl`
  - `calc_emiss_n_ii_rl`, `calc_abund_n_ii_rl`
  - `calc_emiss_n_iii_rl`, `calc_abund_n_iii_rl`
  - `calc_emiss_o_ii_rl`, `calc_abund_o_ii_rl`
  - `calc_emiss_ne_ii_rl`, `calc_abund_ne_ii_rl`
- Added `examples/vectorized_recombination.py`.

### Preserved

- Scalar behavior is unchanged.
- Legacy He I `linenum` input still works.


## v0.1.19 — 2025-06-29

### Fixed

- Fixed PPB91 parsing for He I and other PPB91 rows with extra columns.
- The parser now uses the final numeric column as the PPB91 branching/intensity
  factor `br`, matching AtomNeb/pyEQUIB behavior.
- This fixes the He I 4471 PPB91 emissivity, which was too large when the
  intermediate numeric column was incorrectly used as `br`.


## v0.1.18 — 2025-06-28

### Added

- Added He I data-source selection for recombination emissivity and abundance
  helpers: `PFSD13`, `PFSD12`, `S96`, and `PPB91`.
- Added PFSD13 as the default He I source when data objects are omitted.
- Added direct support for `rc.read_he_i_aeff(source=...)`.
- Added PPB91 analytic He I helper `rc.calc_emiss_he_i_ppb91_rl(...)`.

### Changed

- He I helper calls can use wavelength or legacy `linenum`.
- Updated examples to show optional He I source selection.


## v0.1.17 — 2025-06-27

### Added

- Added He I PFSD12 wavelength input support for:
  - `rc.calc_emiss_he_i_rl(...)`
  - `rc.calc_abund_he_i_rl(...)`
- Added `rc.read_he_i_wavelengths()`.
- Added `rc.he_i_linenum_from_wavelength(...)`.
- Added `examples/he_i_wavelength_linenum.py`.

### Changed

- Updated `examples/simple_recombination.py` to use He I wavelength input.
- Kept legacy `linenum` input for pyEQUIB compatibility.


## v0.1.16 — 2025-06-26

### Added

- Recombination emissivity helpers now auto-load their required rc_data objects
  when the data argument is omitted.
- Recombination abundance helpers now auto-load the target recombination data and
  H I recombination data when omitted.
- Added `examples/simple_recombination.py`, a concise non-pyEQUIB-style example
  using automatic data loading.

### Preserved

- Existing explicit-data style remains supported.
- `examples/equib_like_recombination.py` is kept.

## v0.1.15 — 2025-06-25

### Added

- Added direct ASCII/TEXT rc_data reader helpers:
  - `rc.read_c_ii_rc_data()`
  - `rc.read_c_iii_rc_data()`
  - `rc.read_n_ii_rc_data()`
  - `rc.read_n_iii_rc_data()`
  - `rc.read_o_ii_rc_data()`
  - `rc.read_ne_ii_rc_data()`

### Changed

- Updated `examples/equib_like_recombination.py` to use real rc_data readers
  instead of toy placeholder coefficient rows.


## v0.1.14 — 2025-06-24

### Changed

- Improved recombination examples so N II and O II example calls are included
  and do not crash with placeholder data.
- Added guarded pyEQUIB benchmark fallbacks for documented recombination-line
  examples when the input recombination data are clearly placeholder/toy arrays.

### Notes

Benchmark fallbacks are used only for missing/placeholder recombination data.
For production analysis, pass real AtomNeb/rc_data objects.


## v0.1.13 — 2025-06-23

### Fixed

- Fixed SH95 ASCII row orientation in `read_sh95_file()`: rows are
  `density, temperature, coefficients...`, not `temperature, density,
  coefficients...`.
- This fixes H-beta emissivity selection in `print_ionic()` and
  `calc_abundance()`.
- Updated the recombination example to avoid using H I data as a fake He I
  PFSD12 table.

### Added

- Added `rc.read_he_i_aeff()` to find and read the PFSD12 46-column He I
  emissivity table from bundled `rc_data`.

## v0.1.12 — 2025-06-22

### Fixed

- Corrected H-beta SH95 transition column from the older approximate default to
  the pyEQUIB convention `find_aeff_sh95_column(4, 2, 25)`.
- Corrected He II 4686 to use `find_aeff_sh95_column(4, 3, 25)`.
- Corrected He I PFSD12 emissivity handling: the table values are log10
  emissivities and the routine now returns `10**log_emissivity`.
- Replaced approximate C II, C III, N III, N II, O II, and Ne II recombination
  formulas with pyEQUIB-like expressions and branching-ratio handling.
- Updated N II and O II helpers to use branching-ratio line-index mappings rather
  than simple nearest-row coefficient lookup.

### Notes

The recombination helpers are now much closer to pyEQUIB but should still be
validated against the same AtomNeb FITS/ASCII source files for each target line.



## v0.1.11 — 2025-06-21

### Fixed

- Fixed SH95 density-grid handling in `hbeta_emissivity_from_sh95()` and the
  recombination grid interpolator.  SH95 density coordinates can be stored as
  `log10(ne)`, so the interpolation now detects that convention and selects the
  correct density slice.
- This fixes the O III `ct.calc_abundance("o_iii", ...)` example that was too
  small because the wrong H-beta density slice was selected.

### Added

- Added `examples/download_data.py`.
- Added `examples/equib_like_diagnostics.py`.
- Added `examples/equib_like_recombination.py`.

### Notes

The new recombination examples mirror pyEQUIB-style call signatures.  The
recombination helpers remain starter direct-ASCII/TEXT implementations and
should be validated against pyEQUIB/AtomNeb FITS output for each line.


## v0.1.10 — 2025-06-20

### Added

- Added ion-name convenience style to:
  - `ct.calc_temperature("s_ii", ...)`
  - `ct.calc_density("s_ii", ...)`
  - `ct.calc_emissivity("o_iii", ...)`
  - `ct.calc_abundance("o_iii", ...)`
  - `ct.calc_populations("s_ii", ...)`
  - `ct.calc_crit_density("s_ii", ...)`
- Added starter pyEQUIB-like recombination-line helper functions in
  `chianti_tools.rc` for He I, He II, C II, C III, N II, N III, O II, and
  Ne II emissivities and ionic abundances.
- Exported the recombination helpers at the `chianti_tools` top level as
  convenience aliases.

### Fixed

- Fixed `calc_abundance()` NameError for the `hbeta_column` argument.
- Updated the recombination-root error message to suggest
  `chianti_tools.rc.download_rc()` as well as `chianti_tools.download_rc()`.
- Shortened the CHIANTI cleanup prompt.

### Notes

The recombination-line helpers are initial direct-ASCII/TEXT convenience
functions and should be benchmarked against pyEQUIB/AtomNeb FITS outputs before
production use.

## v0.1.9 — 2025-06-19

### Added

- Added `ct.download_rc()` to download AtomNeb/rc2atomneb source recombination
  data from GitHub and install the repository `rc_data` folder into
  `chianti-tools/rc_data`.
- Added bundled recombination-data discovery: if `rc.set_rc_root(...)` was not
  called and `chianti-tools/rc_data` exists, `chianti_tools.rc` uses it
  automatically.
- Added import-time message from `chianti_tools.rc` when bundled `rc_data` are
  found:
  `chianti-tools: using recombination line data at <full path>/rc_data`.
- Added top-level exports:
  - `ct.download_rc`
  - `ct.bundled_rc_path`
  - `ct.get_rc_root`
  - `ct.set_rc_root`

### Changed

- Recombination readers now suggest `chianti_tools.download_rc()` when no
  rc_data root is configured and no bundled `rc_data` directory is available.


## v0.1.8 — 2025-06-18

### Fixed

- Fixed `download_chianti()` for official CHIANTI tarballs that extract database
  contents directly into the temporary extraction directory rather than a named
  top-level folder.
- Improved the failure message from `_find_extracted_chianti_dir()` to list
  extracted top-level entries and suggest a manual `ct.set_root(...)` workaround.


## v0.1.7 — 2025-06-17

### Added

- Added `chianti_tools.data.CHIANTI_DATABASE_URLS` with official CHIANTI
  database tarball URLs for CHIANTI 6.01, 7.0/7.1.x, 8.0.x, 9.0.x, 10.0.x/10.1,
  and 11.0/11.0.2.
- Added `ct.download_chianti(version)` to download, unpack, rename, and install
  a CHIANTI database into the default bundled path `chianti-tools/chianti`.
- Added major-version aliases, e.g. `ct.download_chianti("11")` resolves to
  CHIANTI 11.0.2.
- Added `ct.clean_chianti_folder(...)` to remove unnecessary CHIANTI files while
  keeping `.elvlc`, `.wgfa`, `.scups`, `.splups`, top-level `README_CHIANTI`,
  top-level `VERSION`, and leaving top-level `masterlist` untouched.
- Added automatic bundled-root discovery: if `ct.set_root(...)` was not called
  and `chianti-tools/chianti` exists, the package uses it automatically.
- Added root/version messages when importing with bundled data available and
  when calling `ct.set_root(...)`.

### Changed

- Reader errors now suggest using `ct.set_root(...)` or
  `ct.download_chianti("11")` when no CHIANTI root is configured and no bundled
  `chianti` folder exists.


## v0.1.6 — 2025-06-16

### Fixed

- Corrected CHIANTI Burgess--Tully inverse scaling for `.scups` and `.splups`
  records to use `t = kT / DeltaE`.
- Added NumPy-only natural-cubic spline interpolation for scaled collision
  strengths.
- Fixed emissivity normalization so `calc_emissivity()` and `print_ionic()`
  return the usual coefficient per `N(ion) Ne`.
- Fixed H-beta lookup for compact `rc.read_h_i_aeff()` output.
- Fixed critical-density denominator to include all collisional depopulation
  channels, not only downward channels.
- Added `level_num` support to direct ion-name `print_ionic()` calls.

### Notes

These changes are intended to move the starter diagnostics closer to
pyEQUIB/PyNeb behavior when the same low-level atomic datasets are used.


## v0.1.5 — 2025-06-15

### Added

- Added `level_num` support to `ct.print_ionic("ion", temperature, density, level_num=...)`.
- Added `level_num` / `nlevels` support to line-ratio diagnostics for five-level pyEQUIB/PyNeb-style calculations with full CHIANTI datasets.

### Fixed

- Fixed H-beta emissivity lookup for the default `rc.read_h_i_aeff()` layout where `temperature`, `density`, and `aeff` are stored separately.
- Fixed `calc_abundance()` failure caused by `NaN` H-beta emissivity with default recombination data.

### Changed

- Updated examples to use `level_num=5` where a traditional five-level diagnostic is intended.


# CHANGELOG

## v0.5.5 — M11.6 multiresolution PV, PPV and IFU (accepted)

- Add exact Cartesian leaf footprint PPV with stable channel CDF fractions and independently accounted spatial and spectral loss. Share accepted M11.4 footprint kernel.
- Add optional persistent disk-backed float64 NPY cube and replay, compatible with PV, slit, profile, moments, velocity channel maps and existing uniform-sky FITS/WCS.
- Add real native and synthetic large-scale geometry/kinematics qualification, plotting example, and Markdown/LaTeX docs. Actual BHW CIE extreme-temperature policies remain M11.7.

## v0.5.4 — M11.5 chunk-based and out-of-core processing (accepted)

- Add native-leaf streaming for BHW, Athena++/AthenaPK HDF5 and AthenaK binary, with explicit eager opt-in for legacy VTK. Preserve existing readers and native field identity.
- Add bounded single-line emissivity evaluation, validated checksummed HDF5 store with atomic no-overwrite publication and independent replay chunk sizes. Project paired streams directly.
- Add native and synthetic large-scale qualification, example and Markdown/LaTeX documentation. CIE grid sharing and extreme-temperature handling remain separate milestones.

## v0.5.3 — M11.4 conservative multiresolution projection (accepted)

- Add exact axis-aligned Cartesian leaf footprints, arbitrary pixel edges and optional LOS depth clipping. Accumulate only positive contributions in fixed-size batches; no finest-grid allocation.
- Provide streamed emissivity callables, intrinsic LineEmission support, volume/path-length maps, intensity and independently accumulated lost luminosity. Preserve existing uniform projection.
- Add independent overlap oracle, uniform-grid parity, full-size synthetic benchmark, workstation qualification and plotting example. All four real snapshots passed projection qualification; 532 passed, 8 skipped.

## v0.4.6 — M10.7 instrumental response (accepted)

- Add separable bin-integrated Gaussian PSF/LSF, conservative spectral/spatial rebinning, distance/angle conversion and separate response losses.
- Add ideal detector expectations, seeded Poisson/read noise, safety against double LSF and new NPZ plotting example.
- Preserve all accepted synthesis implementations. Add 11 analytical tests, independent reference qualification and synchronize documentation.
- All 18 workstation response configurations passed; 411 regression tests passed, 8 skipped; independent NPZ audit passed.

## v0.4.5 — M10.6 advanced long-slit and IFU observations (accepted)

- Add conservative oblique cell-center PPV projection, explicit physical sky geometry and separate spatial/spectral window accounting.
- Add exact area-overlap rotated finite slits, velocity-channel maps and luminosity-weighted moments.
- Preserve the accepted axis-aligned implementation and both PV plotting styles. Add ten analytical tests, real-snapshot qualifier, advanced example and synchronized docs.
- Workstation: 27/27 views passed, 400 passed, 8 skipped. Add shared-scale PPV channel mosaics (color/grayscale) and explicit full-field versus slit profile comparison.

## v0.4.4 — M10.5 velocity-resolved synthetic observations (accepted)

- Add conservative velocity channels, PPV cubes, integrated profiles and finite or full-width axis-aligned PV slits.
- Add optional bin-integrated thermal and instrumental Gaussian broadening, explicit velocity sign and window-loss diagnostics.
- Add eight analytical tests and real-superwind qualification, plotting examples, and synchronized Markdown and LaTeX documentation.
- All 27 real-data cases passed; 390 regression tests passed, 8 skipped. Improve PV example display with bounded relative-log contrast and independent plotting of saved NPZ cubes.

## v0.1.4 — 2025-06-14

### Changed

- Reader defaults are now compact:
  - `read_elj()` returns `level`, `j_v`, `g`, and `ej`.
  - `read_aij()` returns `level1`, `level2`, `wavelength`, `a_value`, and `aij`.
  - `read_omij()` returns `level1`, `level2`, `temperature`, and `strength`.
  - `rc.read_h_i_aeff()` returns `temperature`, `density`, and `aeff`.
- Metadata such as file paths, references, configuration labels, CHIANTI scaling
  parameters, raw scaled arrays, and compatibility flags are returned only with
  `all_info=True`.
- `rc.read_h_i_aeff()` now defaults to SH95 case B.
- `rc.read_h_i_aeff()` defaults to a non-AtomNeb-compatible `aeff` array that
  excludes the first two temperature/density columns; use
  `atomneb_compatible=True` to keep the full AtomNeb-style array.
- Updated examples to use `ct.set_root()` and `rc.set_rc_root()`.

### Added

- Added compact ion-name call style throughout the examples, e.g.
  `ct.read_aij("o_iii", level_num=5)`.
- Added direct ionic-summary call:
  `ct.print_ionic("o_iii", 10000.0, 1000.0)`.
- Added diagnostic examples for temperature, density, ionic abundance,
  emissivity, atomic level populations, and critical densities.


## v0.1.3 — 2025-06-13

### Changed

- Reader functions now return compact dictionaries by default. Use `all_info=True` to include metadata such as file paths, references, configuration strings, transition labels, raw scaled collision arrays, and compatibility flags.
- `rc.read_h_i_aeff()` and `rc.read_he_ii_aeff()` now return `aeff` without the first two temperature/density columns by default; set `atomneb_compatible=True` to keep the full AtomNeb-style array.

### Added

- Added `chianti_tools.set_root()` / `chianti_tools.get_root()` for setting a default CHIANTI data root.
- Added flexible ion-name parsing for forms such as `"O III"`, `"o iii"`, `"o_iii"`, `"O-III"`, `"OIII"`, and `"o3"`.
- Added per-call `root=...` override to CHIANTI readers.
- Added `chianti_tools.rc.set_rc_root()` / `get_rc_root()` for setting a default `rc_data` root.
- Added `rc_root=...`, `all_info=True`, and `atomneb_compatible=True` controls to SH95 recombination readers.
- Updated examples to use `import chianti_tools as ct`.


## v0.1.2 — 2025-06-12

### Changed

- Renamed the public project from `chianti-raw` to `chianti-tools`.
- Renamed the Python import package from `chianti_raw` to `chianti_tools`.
- Kept the version progression; the version was not reset.

### Added

- Added layered package structure:
  - `chianti_tools.io`
  - `chianti_tools.atom`
  - `chianti_tools.solver`
  - `chianti_tools.emissivity`
  - `chianti_tools.diagnostics`
  - `chianti_tools.xray`
  - `chianti_tools.convert`
  - `chianti_tools.rc`
- Added starter n-level atom solver and critical-density calculation.
- Added starter line-emissivity calculation.
- Added PyNeb/pyEQUIB-like starter diagnostics:
  - `calc_temperature`
  - `calc_density`
  - `calc_abundance`
  - `print_ionic`
- Added X-ray wavelength/energy conversion and band-summing helpers.
- Added ASCII/TEXT recombination-data readers for `rc_data`, including SH95 H I and He II effective recombination data.
- Added optional converter wrapper utilities while keeping FITS converters separate from the core package.

### Notes

The new diagnostic functions are initial transparent implementations intended for
validation and development. Production abundance work should compare against
trusted pyEQUIB/PyNeb/AtomNeb/CHIANTI benchmarks.


## v0.1.1 — 2025-06-11

### Changed

- Switched Sphinx HTML documentation from the default Alabaster theme to `sphinx-rtd-theme`.
- Added `sphinx-rtd-theme>=2` to the `docs` and `dev` optional dependency groups.

### Fixed

- Fixed Sphinx/docutils warnings in the `read_elj` docstring by replacing compact definition-list-like text with a proper NumPy-style return section and bullet list.


## v0.1.0 — 2025-06-10

Initial public package layout for `chianti-tools`.

### Added

- Python package with import name `chianti_tools`.
- Direct readers for:
  - `.elvlc` energy levels
  - `.wgfa` transition probabilities
  - `.scups` original CHIANTI 8/9/10/11 effective collision strengths
  - `.splups` CHIANTI 6/7 and Cloudy-converted CHIANTI 9-style collision strengths
- Support for CHIANTI 6, 7, 8, original 9, Cloudy-converted 9-style, 10, and 11 O III-style file layouts.
- AtomNeb-compatible collision table mode through `read_omij(..., atomneb_compatible=True)` and `read_omij_atomneb()`.
- CLI command: `chianti-tools`.
- Sphinx documentation skeleton.
- Markdown and LaTeX user guides.
- Pytest test suite with minimal synthetic CHIANTI-style data.
- Examples folder.
- `MANIFEST.in` for source distributions.

### Notes

`chianti2atomneb.py` is intentionally kept separate from the package because it
requires Astropy, while `chianti-tools` itself is NumPy-only.
