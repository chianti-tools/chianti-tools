# M11.7 — v0.5.6 multiphase filtering and extreme temperatures

**Status: ACCEPTED (2026-12-11).** M11.6 accepted: all eight real full/crop
PPV cases and 549 passed/8 skipped. Original workstation JSON/log/checksums
preserved in `evidence_m11_6/workstation/`. M10 algorithms and defaults unchanged.

## Implementation and acceptance scope

- Opt-in `MultiphaseCIE` derives numerical support from actual equilibrium and
  collision solver interpolation grids, optionally narrowed by user. Default
  strict raise; mask unsupported cells as unknown, or explicitly clip both
  equilibrium and excitation. Original temperature preserved; invalid physical
  fields raise. Clipping does not establish physically valid high/low-T physics.
- `phase_indices`, `phase_filter`, `audit_phases`: half-open user temperature
  phases; whole-domain/selected count, mass, volume, extrema; overlapping hot
  and rapid flags and support intersections. Combine existing hydro predicates,
  center-based spatial regions and optional sink exclusion. No arbitrary
  fractional AMR region footprints. Exact rectangular FOV/depth clipping retained.
- BHW explicit mixture versus export hydrogen fraction (absolute tolerance
  0.01) and optional declared metallicity scale; mismatch requires explicit
  override, documented. No silent substitution of nH or metallicity. Numerical
  support does not guarantee validity of raw collision fits or density regime.
- Selected v2 HDF5 store retains original cells, status 0/1/2/3/4/5,
  model temperature, calculated contribution and provenance including atomic
  table/collision SHA-256 and summary. Older readers reject v2. Explicit
  `allow_selected=True` for contribution replay. Unknown physical power is not
  zero; selected sums are not full-source luminosity. Selected FITS provenance
  and clipped-cell thermal PPV are not qualified; example rejects both.
- Keep nonrelativistic optical velocity, CIE and axis-aligned AMR assumptions.
  No new atomic solver, shared multi-line grid, native acceleration or full
  real BHW CIE science claim. Grid interpolation errors can vary with chunking.

## Local results

Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, h5py 3.15.1. Untouched v0.5.5:
522 passed, 35 skipped. v0.5.6: 537 passed, same 35 skips, zero failures;
15 additional focused tests passed, including actual small CHIANTI parser
fixtures, mixed-level BHW schema-v2 HDF5 fixture, support endpoints, mask/clip,
strict rejection, all-excluded batches, phase partition, sink/region predicates,
composition override, direct parity and chunk invariance, selected-store v2
validation/replay, conservative map and PPV, independent raw HDF5 audit and
sampled direct comparison. The 35 skips include missing Astropy/yt/native
libraries; they are not passed. Full BHW snapshot and CHIANTI 11.0.2 database
not available locally. No full real-data CIE or LaTeX PDF compile claimed. The qualification and both new example CLI paths passed end-to-end on the 15-leaf HDF5 fixture and small atomic parser fixture (see local evidence README).

## Workstation qualification

Use the actual BHW snapshot and CHIANTI 11.0.2 data. Choose a complete,
scientifically appropriate abundance file and verify its hydrogen mass fraction
and metallicity assumption before deciding on `--allow-composition-mismatch`.
The export X_H=0.62 is an assumption; it is not an independent measurement.
No automatic composition override is applied. Optional `--sink-radius-pc 3.052`
uses the configured four-finest-cell sink radius as a **center selection**.
The current sink implementation/radius should be verified with simulation authors.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
CHI=/path/to/chianti11
IONEQ="$CHI/ioneq/chianti.ioneq"
ABUND=/path/to/chosen.abund
set -o pipefail
python qualification/synth/qualify_multiphase.py \
  --blackholeweather "$SNAP" \
  --reference-json qualification/synth/evidence_m11_3/workstation/leaf_qualification.json \
  --root "$CHI" --ioneq "$IONEQ" --abund-file "$ABUND" \
  --composition-metallicity-solar 1 --sink-radius-pc 3.052 \
  --out multiphase_qualification.json 2>&1 | tee multiphase_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.6.log
tar czf artifacts-v0.5.6.tar.gz multiphase_qualification.json \
  multiphase_qualification.log pytest-v0.5.6.log
```

If the composition differs intentionally, add `--allow-composition-mismatch`.
The qualification compares independent raw compound-row count/mass/volume
sums (different chunk size) with the new audit and accepted M11.3 totals,
checks all disjoint partitions and extrema, samples actual supported cells
across temperature/density regimes plus extremes, verifies status and original
temperature, and compares selected direct CEL calculations to the legacy direct
model at identical cells. Nonzero reference samples required for each line;
zero-only samples are not accepted as line validation. Default targets are
O III 5008.24 A (5 levels), O VI 1031.93 A (5), O VII 21.602 A (10), all vacuum.
Use `--line 'O III,5008.24,5,1'` etc. to run a subset. Count gates exact,
normalized mass/volume and sampled direct L1 <= 1e-10. Does not qualify full
snapshot emissivity or interpolation-grid performance. Expected full workstation
suite: 564 passed, eight historical skips, if dependencies match v0.5.5.

Optional audit only (no full CIE calculation):
```bash
python examples/synth_multiphase.py "$SNAP" --root "$CHI" --ioneq "$IONEQ" \
  --abund-file "$ABUND" --ion 'O III' --wavelength 5008.24 --nlevels 5 \
  --bounds mask --sink-radius-pc 3.052 --out bhw_OIII_audit.json
```
Optional `--store OIII_selected.h5 --map-out OIII_selected.npz` calculates
selected emission; use narrow phase and/or spatial cuts first. Full-data
CIE computation before M11.8 may be expensive and chunk-local grids may
require explicit grid limits or refinements. Never normalize unknown power.
```bash
MPLBACKEND=Agg python examples/synth_amr_ppv.py OIII_selected.h5 \
  --selected-emission-store --axis y --fov-kpc 20 --bins 256 \
  --channels 100 --vmax 1000 --slit-width-kpc 1 --plot-vmax 500 \
  --out OIII_selected
```
Keep selection JSON with outputs. Do not advance to M11.8 until real-data
qualification is reviewed and accepted.

## Workstation acceptance

All 48 gates (three real BHW lines) passed; sampled direct CIE L1 = 0.
564 passed, 8 skipped in 15.60 s. Original logs, JSON and SHA-256 are in
`evidence_m11_7/workstation/`. Asplund 2021 composition and explicitly
allowed export hydrogen-fraction mismatch retained. This is sampled CIE
qualification, not full-snapshot CIE luminosity qualification.
