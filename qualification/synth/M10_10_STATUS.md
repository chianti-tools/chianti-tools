# M10.10 — v0.4.9 physical plasma filtering (accepted)

Base: accepted v0.4.8 (M10.9). All 436 regression tests and 30
real geometry/line cases were qualified on the workstation. M10.10
does not change previously accepted atomic calculations or projection
algorithms.

## Implementation

- Immutable inclusive physical range predicates with unbounded endpoints;
  Boolean intersection, union, difference and complement.
- Temperature, mass density, pressure; hydrogen, electron and nuclei
  densities; electron/H and post-processing mean molecular weight;
  signed Cartesian, LOS and radial velocities and speed; CIE ion fractions
  and ion densities. Units are explicit in API/docs.
- Optional native scalar alias mapping for all three readers. Preserve
  alignment and native values, with no assumption of a mass fraction.
  Missing/unavailable fields raise, not silently fill.
- Filter original cell-averaged state. For geometric weight w and physical
  mask m, use the combined weight w*m once in luminosity integration.
  Both the underlying intrinsic emissivity and the full lattice remain
  unchanged. FilterSelection retains mask and optional geometry.
- Hydro-only filter_cells before plasma construction; filter_plasma
  after state construction. A derived selection can only reuse its
  original plasma, not a different composition. Combine predicates before
  selection. No performance claim for CIE solve cost.
- Selected emissivity FITS adds FILTMASK, optional GEOWEIGHT, PHYFILT,
  FILTCNT and predicate HISTORY; REGWEIGHT is the combined weight.
  Derived PPV maps/spectra use the accepted weighted luminosity pipeline.

## Local qualification

Linux, Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3,
yt 4.4.4. Full regression 448 passed, 8 skipped, 0 failed in 9.35 s; 456 tests
collected, 12 new physical filtering tests. Local logs include unrelated
pytest plugin deprecation warning. Unit tests cover mask algebra,
boundaries, invalid input and units, oriented/radial velocities,
plasma fields and CIE fractions on small atomic fixture, missing scalars,
VTK scalar fixture and mock ATHDF/PHDF scalar adapters, geometry/physical
weight partition, original state reuse, projection/PPV, and FITS mask
and weight extensions.

All three supplied 128^3 superwind snapshots passed 14 hydro checks each
(42 total) against directly computed NumPy reference masks: nine field
criteria, four Boolean expressions and one combined region test.
Cold/warm cut 1e4--1e5 K (inclusive) inside a 10--15 pc shell:
Athena++ 108208 cells, 5818.486214 pc3; AthenaK and AthenaPK
108160 cells, 5815.625191 pc3. Full field mask counts 1957592 and
1957544 respectively. These are not emission fractions. The phase
figure is a real hydro slice, not a CHIANTI observation.

No full CHIANTI database is present locally; workstation atomic and
real line selection qualification is recorded below. The supplied
snapshots are not assumed to contain passive scalars. Their loading
is qualified by fixtures; no real-tracer claim.

## Workstation qualification

From v0.4.9 with no installation needed:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_filters.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --out filter_qualification.json 2>&1 | tee filter_qualification.log

PYTHONPATH="$PWD/src" python -m pytest -v \
  -o faulthandler_timeout=60 2>&1 | tee pytest-v0.4.9.log
```

Acceptance: all three statuses PASS with hydro_only=false;
all 14 hydro checks and 11 plasma-field checks per format pass
independent cell masks; selected CIE line is positive, combined mask
plus its complement reproduces geometry weights, volume and luminosity,
and PPV map matches projection. Relative luminosity and map gates 1e-12.
The line is [O III] 5008.24 A, filtered at T=1e4--1e5 K and O III
fraction >=0.01 within the 10--15 pc shell. Return the JSON and both logs.

Optional figure and observation artifacts:

```bash
MPLBACKEND=Agg PYTHONPATH="$PWD/src" python examples/synth_filters.py \
  ../athena/athenapp/superwind.out1.00020.athdf \
  --temperature 10000 100000 --ion-fraction-min .01 --shell 10 15 \
  --thermal --fits --out OIII_filtered
```

This writes PNG, NPZ, selected emissivity and PPV FITS. Geometry-only phase
plot: examples/synth_filter_phases.py SNAPSHOT --out plasma_phases.png.

## Limitations / postponed checks

Physical tests act on whole parent cell averages. With fractional geometry,
the same physical mask is applied to all subcells; no subcell interpolation
or multiphase reconstruction. The source plasma and arrays should not be
mutated after filter creation. No AMR remapper or automatic scalar unit
conversion. Geometry diagnostic partial counts can include roundoff as
recorded at M10.9; improve in M10.11. Full region-aware conservation,
instrument response and FITS/WCS validation across all three real formats
is reserved for M10.11.


## Workstation acceptance — 2026-12-11

**ACCEPTED.** CHIANTI 11.0.2; Linux x86-64, Python 3.14.6,
pytest 9.2.0. All three formats returned PASS, hydro_only=false.
All 42 hydro/Boolean/region cases and 33 plasma-field cases
passed, as did all three selected real [O III] line tests.
Full regression: 448 passed, 8 skipped, 0 failed in 10.95 s.

The 10--15 pc shell filtered by inclusive 1e4--1e5 K and
O III CIE fraction >=0.01 gave 25040 selected cells for Athena++
and 25088 for AthenaK/PK. Selected luminosities, erg/s:
Athena++ 4.2312992813385843e37; AthenaK 4.253091223333875e37;
AthenaPK 4.2530912501945696e37. Fractions of the corresponding
unfiltered shell luminosity: 0.5331253473150014,
0.5349279670186722 and 0.5349279689879022. Maximum luminosity
partition and PPV relative error from JSON: 2.220446049250313e-16;
direct weighted-emissivity reference error was zero in all cases.

Independent audit of the supplied Athena++ FITS and NPZ:
all 14 HDU checksums and data sums passed; binary mask and geometry
weights reproduce REGWEIGHT exactly; EFFEMIS equals SCI*REGWEIGHT
exactly. Cartesian-aligned masks/weights agree exactly between
NPZ and FITS. Map, profile, moment-zero and PPV arrays agree
within 1e-12; exported PPV luminosity relative error 3.330669e-16;
sampled WCS round-trip pixel error zero. Selected volume
1492.500305 pc3, geometric volume 9947.799146 pc3, or 15.003322%
of the shell volume. It retains 53.312535% of shell luminosity.
The selected velocity window has no reported loss in the
workstation demonstration.

Some median-based density predicates are intentionally inclusive
and select every cell when the median equals the minimum (or
many values tie); these verify predicate semantics but do not
alone test a nontrivial threshold. Unit fixtures provide distinct
field values. No real passive tracer qualification is claimed.
Broader multi-line region-aware and instrument/FITS scientific
validation remains M10.11.

All supplied artifacts, logs, independent audit, and local and
workstation figures are preserved in evidence_m10_10.
No production source changes were made at acceptance. The new
accepted baseline is v0.4.9.
