# BlackHoleWeather Uniform 64³ optically thin hybrid PIE+CIE, eight MPI ranks

This example **does not require any historical qualification archive**.
It rebuilds native geometry and illumination catalogs, the 801-node CHIANTI
electron-rate table, and 4096-group factorized radiation inputs from scientific
data. It then creates new, disjoint warm PIE and native hot CIE populations,
selected-line maps, spectra and PPV cubes. The immutable M12.8l qualification
and its private output files are never used as run inputs or overwritten.

This reference-snapshot example deliberately uses the original BHW RHDF
snapshot, PG 1211+143 SED, original adopted mixture, CHIANTI 11.0.2 full rate
inventory and restored supplementary atomic data. It is not a general
arbitrary-snapshot workflow or new RT qualification.

All **33 selected line identifiers** are prepared by default from the
original CHIANTI and Cloudy C25.00 atomic data. No separate private input
kit is needed. The bundled support recipe contains only accepted sampling
coordinates, masks and transition/network identities, not coefficients.
The original kernels regenerate the six hydrogenic lines (including H I
impact where supported) and 18 advanced X-ray components locally.
Unsupported components (including S XVI in the accepted scope) are still
unavailable, never silently replaced by zero or an unqualified model.

## 1. Environment

Linux, Python 3.10+, compatible system MPI and mpi4py, NumPy, SciPy, h5py,
Matplotlib, shared local filesystem. From the source checkout:

```bash
python -m pip install "numpy>=1.22" "scipy>=1.14.1" h5py matplotlib mpi4py
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

make -C src/chianti_tools/cpp -f Makefile.bhw_h4 rt-bhw-h4 OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt_h4.so"
```

Do not use libctrt.so in place of libctrt_h4.so. Eight MPI processes each
use one OpenMP/BLAS thread. Allow ample RAM and disk (e.g. >=16 GiB RAM
as a planning allowance, not a measured requirement). Rank 0 creates
the conservative Uniform128-to-Uniform64 grid; all populations,
emission and line products use eight ranks.

## 2. Build the scientific inputs directly

Install supplementary C25.00 atomic data once, if not already installed:

```bash
python -c 'from chianti_tools.cloudy_data import download_cloudy_data; download_cloudy_data()'
```

An existing original C25 data directory can be supplied using
`--cloudy-root /path/to/data`. The six consumed atomic members must have
their original registered SHA-256 hashes. No private coefficient files
need to be downloaded. The normal builder locates the configured
supplementary database automatically.

```bash
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
SED="$PWD/examples/sed/pg1211_spectrum.dat"
LION=1.567e45
INPUTS="$PWD/bhw-uniform64-direct-inputs"

python -u examples/bhw_uniform64/build_inputs.py \
    --snapshot "$SNAP" --sed "$SED" \
    --ionizing-luminosity "$LION" \
    --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" \
    --library "$LIB" --out-dir "$INPUTS"
```

The luminosity is in erg/s integrated over 1–1000 ryd. The SED is the original
shared scientific shape file ([examples/sed](../sed/README.md); nu, nu Fnu), SHA-256
ff15f3dcb89b8109436a136ef770d76dc09b4c3f6aca41e7dab0c466c144e75f.
Use the original SED bytes and LION=1.567e45 to reproduce the reference
case; another positive luminosity is permitted, but constitutes a new
physical run, not a qualified equivalence claim. The fixed original
reference RHDF is still required.

The preparation evaluates finite n=100 spontaneous Case A RR, n=5
H I impact, scoped high-temperature RR, and finite-level X-ray
coefficients at the original sampling temperatures, checks the accepted
support masks and sampled interpolation gates, then builds the geometry,
illumination, 801-node rate and 4096-group radiation tables. This one-time
step can be expensive; retain the resulting local input directory for
reuse with the same source luminosity. Generated coefficients are local
cache files, not for public redistribution. No archived coefficients,
old grids, populations, or emissivities are consumed. The historical
archive helper remains optional solely for maintainers doing an old
reference comparison.

## 3. Run all population, emission, spectrum and PPV stages

Before starting MPI, check the nine legacy lines against the actual CHIANTI
transition models and the frozen provenance (no snapshot or population solve):

```bash
python - <<'PYCODE'
import json
from pathlib import Path
from chianti_tools.rt.bhw_pie_emission import DEFAULT_LINES, CollisionalGroup

root = Path("chianti").resolve()
expected = json.loads(Path(
    "examples/bhw_uniform64/reference_inputs.json"
).read_text())["legacy_line_provenance"]
groups = {}
for i, spec in enumerate(DEFAULT_LINES):
    groups.setdefault((spec[1], spec[3]), []).append((i, spec))
for group in groups.values():
    inds, specs = zip(*group)
    op = CollisionalGroup(root, specs)
    for i, actual in zip(inds, op.provenance):
        if actual != expected[i]:
            raise ValueError(f"legacy line atomic identity: {actual['label']}")
        print("PASS", actual["label"], actual["matched_wavelength_A"], "A")
print("PASS: all nine legacy lines match the frozen scientific reference")
PYCODE
```

The [S II] 6716 match uses a 2.5 Å tolerance to include the original
6718.295 Å reference transition, while retaining the exact atomic provenance
check. This does not alter the scientific inputs or native library. If
retrying a run created with the previous 2.0 Å tolerance, keep its directory
as evidence and choose a fresh `OUT`: the source hash prevents resume
across the correction.

```bash
OUT="$PWD/bhw-uniform64-mpi8"
set -o pipefail
mpiexec -n 8 python -u examples/bhw_uniform64/run.py \
    --snapshot "$SNAP" --inputs "$INPUTS" \
    --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" \
    --library "$LIB" --out-dir "$OUT" \
    --confirm-scoped-pilot --allow-portable --formats png pdf \
    2>&1 | tee bhw-uniform64-mpi8.log
```

Use a fresh output. Add --resume for a restart with exact same
scientific inputs and options; never overwrite an old qualification
run. Completed population checkpoints are checked and reused. The
optional portable illumination tolerance path preserves masks and
geometry; no scientific extrapolation is authorized.

## 3a. Default extended temperature coverage (approximate maps)

New runs now produce the original strict results in `OUT` and then write
independent approximate maps, selected-line spectrum and PPV products to `OUT-extended`. Use `--coverage-mode strict`
to reproduce the strict-only behavior. To reuse an already completed strict
run (including the wavelength-fixed predecessor) without repeating the PIE
or hot CIE calculations, run the extended postprocessor instead:

```bash
STRICT="$PWD/bhw-uniform64-full33-mpi8-fixed"
EXT="$PWD/bhw-uniform64-full33-mpi8-extended"
mpiexec -n 8 python -u examples/bhw_uniform64/extended_coverage.py \
    --snapshot "$SNAP" --inputs "$INPUTS" \
    --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" \
    --strict-run "$STRICT" --out-dir "$EXT" --formats png pdf
```

The new output directory must not exist. If a previous extension aborted,
preserve its incomplete directory by renaming it, or use a new output path.
Do not rename or remove the completed strict run. Hot checkpoint row proofs
are taken from the prepared native catalog, not the illumination catalog;
both catalogs must have aligned intervals.
The postprocessor authenticates the
strict run and original inputs, reads its population and emitter checkpoints,
and streams the native snapshot for cells outside the original warm/hot
population model. It does not require recompilation, input regeneration, or
historical evidence. No existing strict file is overwritten.

The actual hydro temperature is unchanged. The private, SHA-pinned
D5e.6e/f analytical CIE backend is now used for native residual gas above
1e9 K. Up to 1e10 K, nine complete approximate elemental chains use
Voronov/Dere ionization, Badnell RR and legacy HDR; Fe retains the frozen
whole-element CIE endpoint because nine RR links (lower charges 0--6, 8--9)
remain absent. Above 1e10 K all incomplete or out-of-scope chains use the
frozen endpoint. Missing, changed or corrupt private manifest inputs are a
hard error; no external Cloudy installation is needed and no public data
redistribution permission is inferred. Lower-temperature residual cells use
conditional tabulated CIE or its cold endpoint, not a qualified cold PIE
solution. The `coverage.csv` ledger separates cold, residual-hot, warm-recovery
and native-hot-recovery powers so low-ionization optical lines can be reviewed
without confusing those sensitivities with strict emissivity.

Missing selected-line contributions on existing populations first use
source-domain finite-cascade samples when the original documented CHIANTI
range extends beyond the conservative classical ceiling. The D5e diagnostic
intervals and original density/stationarity checks are reused. Log interpolation
only spans adjacent positive samples; no new independent physical accuracy
or relativistic target claim is made. Otherwise use a **nearest-positive-node
coefficient sensitivity** (including high and low temperatures and unsampled
intervals); the legacy collisional model is evaluated at its numerical endpoint
and the hydrogenic fallback includes RR only. S XVI retains the unqualified
129-node original-data finite-bound cascade proxy. Failed samples stay
unavailable if no positive fallback exists. Previously supported whole-line
powers remain unchanged. The accepted D5e.3c/D5e.6 relativistic kernels are
partial diagnostic calculations; no complete qualified fine-structure rates
or total relativistic charge links are available to activate here.

The original nuclear source exclusion, density limits, missing data and
numerical failures remain explicit. Combined geometric coverage is not
physical qualification. `coverage.csv` and `REPORT.json` contain per-line
power/coverage and residual per-element population policy counts; the
source-domain classical increment is a subset of approximate power, not
another additive term.

Default extended products include:

- `maps/` and `figures/`: strict + approximate and approximate-only products.
- `extended_selected_line_spectrum.csv/.npz`: separate strict, approximate
  and combined integrated selected-line powers; not an all-line continuum spectrum.
- `extended_ppv/{line}_{axis}.npz`: approximate and combined CSR cubes,
  analytic moments, tail and unprofiled power, known and kinematic coverage.
  Read these using `extended_ppv.load_cube(path,role="combined",kind="thermal")`.
  Strict cubes remain in the original directory.
- `extended_velocity_profiles.npz`: axes [line, Cartesian axis, kind,
  velocity] (kind = bulk/thermal), separate approximate and combined
  powers, tails and unprofiled power. Per-line copies are in `extended_profiles/`.

The existing Newtonian velocity and thermal-width 0.05c criteria and original
channel windows are retained; out-of-scope power is ledgered rather than lost
or artificially profiled. These are not relativistic velocity profiles.
Pass `--maps-only` to the standalone postprocessor (or `--extended-maps-only`
to the main driver) to skip the PPV generation
but still produce maps and selected-line spectra. Default PPV may require
additional disk space and compute time. No repeat of the accepted populations
or atomic coefficient builder is needed.

Only manufactured integration tests and MPI tests have been run locally,
not the full physical integration. Run against a fresh output directory,
and preserve all prior strict and approximate results.

```bash
python -m unittest discover -s tests -p test_bhw_extended_coverage.py -v
mpiexec -n 8 python examples/bhw_uniform64/smoke_extended_mpi.py
mpiexec -n 8 python examples/bhw_uniform64/smoke_extended_integration_mpi.py
```

## 3b. Plot existing extended PPV products without recalculating emission

The default extended example now renders kinematic figures after the numerical
`REPORT.json` is committed. For a completed previous run, render directly:

```bash
EXT="$PWD/bhw-uniform64-full33-mpi8-integrated"
mpiexec -n 8 python -u examples/bhw_uniform64/plot_extended_ppv.py \
    --run-dir "$EXT" --mpi --formats png pdf
```

No snapshot, atomic data, strict run, or population recalculation is needed.
The plotter verifies the input product hashes and each profile/cube marginal,
and distributes disjoint line ownership over MPI ranks (serial execution is
also supported without `--mpi`). The completed numerical report and PPV NPZ
files are unchanged.

For each line the default `figures/kinematics/` directory contains:

- `moments/{line}`: three LOS rows of analytic M0 (surface brightness),
  M1 (luminosity-weighted mean LOS velocity), M2 (bulk + thermal dispersion),
  and kinematic volume coverage. These use full analytic moments including
  the eligible velocity-window tails, not moments estimated from a zoom.
- `pv/{line}_bulk` and `pv/{line}_thermal`: six panels (three LOS directions,
  each retained transverse coordinate) for bulk and bulk-plus-thermal
  emission respectively. The default slit integrates the full orthogonal
  sky dimension. Strip luminosity density is divided by the actual
  position and velocity bin widths (erg/s/kpc per km/s); no normalization
  to coverage or arbitrary per-image unit total is performed.
- `profiles/{line}`: differential integrated velocity profiles, combined
  and approximate contributions, in each LOS.

Select particular lines with `--lines SXV_z FeXXVI_Lyalpha1`.
Use `--slit-cells 4` for a centered four-cell slit (6.25 kpc on the reference
Uniform64 grid), instead of full-width integration. The actual slit bounds
are printed on the panels. The default velocity display is a common per-line
symmetric view containing at least 99.9% of each nonempty in-window
integrated profile (rounded up to 500 km/s, minimum 1000 km/s where supported).
Use `--velocity-limit 3000` for a fixed view or `--velocity-limit 30000` for
the full reference stored window. Display zoom does not change data or
analytic moments. Use `--decades 8` to show fainter emission. Gray denotes
unavailable/undefined quantities; no positive emission is fabricated.
Use `--figure-dir PATH` for a different output location, or `--overwrite`
to intentionally replace existing figures. `--profiles-only` needs only the
committed report and compact integrated velocity-profile NPZ. PPV cubes
are required for actual spatial PV and moment figures.

## 4. Outputs

- uniform-64.npz, grid.json, native_audit.json: grid and ownership audits.
- warm_population/ and hot_population/: disjoint population checkpoints
  (2,048 warm checkpoint pairs, expected 259,244 solved warm bins and
  304,575 supported native hot cells for original data).
- warm_emitters/ and hot_emitters/: line power and per-component support.
- emitter_index.npz: supported emitter powers/volumes, velocity, T and
  native phase partition.
- component_ledger.json: newly synthesized component powers and coverage.
- selected_line_spectrum.npz and .csv: integrated known line luminosities
  by phase, original wavelengths, conventional labels.
- velocity_profiles.npz: warm/hot and combined bulk and thermal LOS
  profiles; finite-window tails and kinematically excluded power.
- maps/: intrinsic emissivity slices, projected known intensities and
  geometric coverage in each Cartesian direction.
- cubes/: 99 sparse PPV products, four
  CSR matrices per line/axis (bulk and thermal for each phase).
- moments/: analytic M0/M1/dispersion and channel moments, coverage,
  excluded power and per-pixel closures.
- figures/: PNG/PDF, correct astronomical labels.
- REPORT.json: scoped numerical closure and actual line set. A direct
  run does not claim comparison to K2/K4 historical data. Independent
  charge/feedback/stationarity, mass/volume, PPV pixel and LOS marginal
  closure still apply. Full workstation review is required.

For example use the raw identifiers to load a previously produced cube:

```python
from chianti_tools.rt.bhw_ppv import load_cube
cube = load_cube("bhw-uniform64-mpi8/cubes/OIII_5007_z.npz",
                 phase="combined", kind="thermal")
# shape (64,64,528); bin-integrated power [erg/s]
```

Scientific scope: fixed hydro T, warm PIE 10^4–10^8 K subject to the
original rate and geometry masks; hot native tabulated low-density CIE
10^8 < T <= 10^9 K for the original table; no mixing warm and hot
populations within a cell. Illustrative PG 1211+143 unattenuated source,
reference L_ion=1.567e45 erg/s over 1–1000 ryd, inner sphere 3.052 pc. The adopted
mixture differs from the snapshot's assumed hydrogen fraction, as in the
accepted qualification. No thermal solve, absorption, scattering, NEI,
full SED, or emergent RT. The accepted Case A and finite
model, density, temperature and sampled-interpolation masks remain
unchanged. No capped/residual approximate additions. Unavailable,
unsupported, excluded and calculated zeros remain distinct. No window
renormalization; Newtonian +axis receding and |v|, sigma < 0.05c; no
subgrid broadening. Not global spatial convergence or native PIE
physical equivalence.

## 5. Lightweight MPI smoke test (not a physical BHW run)

```bash
mpiexec -n 8 python examples/bhw_uniform64/smoke_mpi.py \
    --out-dir "$PWD/bhw-mpi-smoke"
```

Eight synthetic lines and 24 cubes, immutable receipts, closure and
spectral figure. No native snapshot, external coefficient data or library.

### Accepted Uniform64 reference (24 December 2026)

The full33 workflow is accepted within the scoped approximate/strict policy.
See `frozen-references/v0.6.8-BHW-Uniform64-full33/ACCEPTANCE.md`.
The standalone `verify_frozen_uniform64.py` authenticates the exact
workstation-held reference before AMR comparison; no emission rerun is needed.
