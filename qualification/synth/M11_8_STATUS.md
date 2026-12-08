# M11.8 — v0.5.7 multi-line emissivity caching and optimization

**Status: ACCEPTED (2026-12-11).** All 104 workstation gates passed; 580 tests passed, 8 skipped, zero failures in 15.78 s. See `evidence_m11_8/workstation/`. M11.7 is ACCEPTED: 48 real BHW
phase/direct-sample gates, 564 passed, 8 skipped, 15.60 s. Preserve original
workstation artifacts in `evidence_m11_7/workstation/`. No M10/M11.7 atomic
solver or default numerical policy changed.

## Implementation and scientific scope

- `MultiLineCIE` shares normalized CIE tables, charge grid, atomic file
  loads and same-ion/level/support population solutions. Fixed support-based
  log-temperature axis and zero-anchored log-density lattice; sparse
  occupied nodes; explicit max-grid limit per group. Same positive-log/
  zero-linear interpolation convention as M10. No silent regridding.
- Per-line M11.7 support, unknown NaN, status, composition guard and original
  temperature preserved. Cache belongs to one immutable-configuration
  evaluator lifetime; no global/persistent cache or native parallelization.
- HDF5 multi-line v3: geometry once; raw emissivity/status/model temperature
  by line; independent provenance and budgets. Explicit line replay to
  M11.6 PPV; legacy v1/v2 unchanged. One-pass shared-footprint maps and
  phase/status partitions in pickle-free NPZ. Default audit NPZ; explicit
  JSON remains supported. Derived PPV NPZ and PNG/EPS maps; large cube NPY.
- `download_chianti` and cleanup preserve full `abundance/` tree; other
  rules unchanged. No automatic metallicity scaling or recovery of removed
  files. No selected FITS provenance, clipped thermal PPV, oblique AMR,
  relativistic, PIE/NEI or all-line simultaneous PPV qualification.

## Local evidence

Same environment Python 3.13.5: untouched v0.5.6 537 passed/35 skipped;
new v0.5.7 553 passed/35 skipped, zero failures (16 new tests). Additional
skips compared to workstation reflect unavailable optional dependencies and
compiled libraries. The existing tarfile extraction deprecation warning
appeared in six mocked download tests; no change to extraction/other cleanup
rules. Actual small SCUPS/SPLUPS parser fixtures and 15-leaf BHW HDF5 fixture
pass, not real CHIANTI 11.0.2 or full BHW. 68/68 qualification fixture gates,
shared direct L1=0, maximum cached/direct sample L1 ~2.5044e-4, exact fixture
map replay and no additional warmed population solves. Example NPZ phase/map,
shared HDF5, PNG/EPS, selected PPV, moment/profile NPZ round trips passed.
Synthetic timing: 16,384 cells, 3 fixture lines, 4 chunks: 2,628 shared vs
3,942 separate fixed-lattice population solves; no warm solves; 0.2084 s
cold, 0.0160 s warm, 0.2912 s separate fixed-grid, 0.9304 s legacy chunk-local
(grid approximations differ slightly). Timings exclude real snapshot and
projection I/O, and are not full BHW performance estimates. See local JSON
and logs for details. LaTeX source updated; PDF compilation not verified.

## Workstation qualification

Use the original qualified BHW snapshot and actual CHIANTI 11.0.2 database.
Default five transitions include M10/M11.7 oxygen lines plus a second
[O III] line and [N II] for same-ion and cross-element reuse; level-count
convergence remains separate. Asplund 2021 abundance file already selected
by user, with explicit BHW export X_H mismatch. Declared metallicity is not
an abundance scaling. Full run may require several GB of storage; omit
`--store` to use a temporary shared store (removed after qualification).
`--samples-only` is preliminary, not full acceptance. If grid sample gate
fails, inspect the report, refine `--logt-step`/`--logne-step` and increase
`--max-grid-points` as necessary; retain original failing evidence.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
CHI=./chianti
IONEQ="$CHI/ioneq/chianti.ioneq"
ABUND="$CHI/abundance/sun_photospheric_2021_asplund.abund"
set -o pipefail
python qualification/synth/qualify_multiline.py \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_3/workstation/leaf_qualification.json \
  --root "$CHI" --ioneq "$IONEQ" --abund-file "$ABUND" \
  --composition-metallicity-solar 1 --allow-composition-mismatch \
  --sink-radius-pc 3.052 --bins 512 \
  --store bhw_multiline_emission.h5 --map-out bhw_multiline_xz.npz \
  --out multiline_qualification.json 2>&1 | tee multiline_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.7.log
tar czf artifacts-v0.5.7.tar.gz multiline_qualification.json \
  multiline_qualification.log pytest-v0.5.7.log bhw_multiline_xz.npz
```

Acceptance: all sample and full gates PASS; direct shared parity L1 <= 1e-10,
cached/direct volume-weighted sample L1 <= 1e-2, same fixed-grid results across
chunk sizes/order and independently constructed single-line evaluators,
reused nodes (no new solves on warm pass), independent raw HDF5 count/phase
partitions and accepted leaf mass/volume, full store and warm direct projection
parity and spatial budgets within 1e-10. Nonzero reference samples and positive
full selected powers required for each target. Optional NPZ roundtrip gate.
Expected regression 580 passed/8 skipped with previous workstation setup.
No full-source physical luminosity claim for excluded/unsupported gas. This
qualifies caching and selected CIE numerical products, not independent atomic
physics or M11.11 scientific application.

Optional plots without rerunning atomic calculations:

```bash
MPLBACKEND=Agg python examples/plot_synth_multiline.py bhw_multiline_xz.npz \
  --out bhw_multiline_xz --cmap inferno --decades 5
MPLBACKEND=Agg python examples/synth_amr_ppv.py bhw_multiline_emission.h5 \
  --multiline-emission-store --line-index 0 --axis y --fov-kpc 20 \
  --bins 256 --vmax 1000 --channels 100 --slit-width-kpc 1 \
  --plot-vmax 500 --out bhw_OIII_kinematics
```

`--npz-cube` additionally includes the whole PPV cube in compressed NPZ. The
normal numeric NPZ includes moments, PV, velocity channel maps and full/slit
profiles; the full PPV stays in the disk-backed NPY directory. Preserve all
provenance. Do not upload the large shared HDF5 store unless specifically
needed. M11.9 native acceleration is not started.

## Workstation acceptance (2026-12-11)

All 104 acceptance gates passed on the real BlackHoleWeather shared store and CHIANTI 11.0.2. Five selected CIE transitions, 20,447,232 cells, Asplund (2021) abundance with explicit export X_H mismatch, 3.052 pc sink exclusion. Store generation 58.08 s, replay 28.27 s, warm-cache projection 49.60 s, total qualification 157.48 s; peak RSS 209.36 MiB. Full scientific NPZ and original JSON/logs are archived. The optional [O III] PPV products are retained as supplementary evidence; numerical arrays have not been changed. This qualifies M11.8 selected emission within the stated support; it is not validation of unsupported power or relativistic spectral synthesis.
