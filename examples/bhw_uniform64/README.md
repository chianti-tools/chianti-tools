# BlackHoleWeather Uniform 64³ hybrid PIE+CIE, eight MPI ranks

This **reference-bound research example** starts with the original BHW MHD
snapshot and creates new hydro, equilibrium, line-emission and PPV products.
It uses the accepted optically thin v0.6.8 models; it is not an independent
radiative-transfer or convergence qualification. It requires the original
local snapshot and the accepted source/atomic inputs. It does **not** require
the existing Uniform64 grid, I3 population checkpoints, J emissivities,
native-hot population checkpoints, or K5 cubes. It never overwrites them.

The existing derived atomic coefficient tables are not redistributed with
the public source. The input helper extracts only the named authenticated
members from the user's locally held archives. It also extracts compact
reference catalogs/ledgers and K4 profiles for numerical comparison, **not**
as substitutes for new emitted powers or PPV bins. No private qualification
scripts or campaign reruns are required. This exact-profile example is not
for an arbitrary new snapshot or different atomic database. A public user
without these input archives must obtain authorized access to the matching
reference inputs before running it.

## 1. Environment (Linux, single workstation, shared filesystem)

Use Python 3.10 or newer, a compatible MPI implementation and mpi4py, NumPy,
SciPy, h5py and Matplotlib. Install compatible MPI development/runtime
packages using your system package manager first (for example the same MPI
implementation with which mpi4py is built). From the source checkout:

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

Use **libctrt_h4.so**, not libctrt.so. The H4 ABI and OpenMP capability
are checked before the workflow starts. Eight MPI processes each use one
OpenMP/BLAS thread; setting OMP_NUM_THREADS=8 would oversubscribe the CPU.
The job requires substantial RAM and disk: the serial Uniform128 coarsening
accumulator is retained only until its conservative merge; MPI stages
hold compact emitter buffers and up to one line's dense PPV intermediates
per rank, rather than 99 full dense cubes. Allocate ample free RAM (e.g.
16 GiB or more as a planning allowance, not a measured requirement) and
several GiB of output space; actual resource use is workstation-dependent.

The accepted CHIANTI database version is 11.0.2. Use the package's restored
atomic/ directory (including the original FS10 14-table set and CX fits).
No separate Cloudy download or rc_data setup is needed for this particular
33-line workflow: the accepted Case A RR/impact coefficient tables are
supplied as authenticated local inputs. Other package workflows may require
those external data.

## 2. Authenticate the local reference inputs

```bash
ARCHIVES="$PWD"   # directory containing the original accepted .tar.gz files
INPUTS="$PWD/bhw-uniform64-inputs"

python examples/bhw_uniform64/prepare_inputs.py \
    --archive-dir "$ARCHIVES" \
    --out-dir "$INPUTS"
```

Required archive filenames are listed in reference_inputs.json:

- artifacts-v0.6.8-m12.8g.tar.gz (F/G reference geometry/source catalogs)
- artifacts-v0.6.8-m12.8h-sample.tar.gz (801-node electron rates and
  factorized 4096-group radiation)
- artifacts-v0.6.8-m12.8k1c7-workstation.tar.gz (Case A coefficient table)
- artifacts-v0.6.8-m12.8k1c8-workstation.tar.gz (finite-model RR extension)
- artifacts-v0.6.8-m12.8k1d2-workstation.tar.gz (X-ray inventory)
- artifacts-v0.6.8-m12.8k1d5b-workstation.tar.gz (high-T RR coefficients)
- artifacts-v0.6.8-m12.8k1d5c-workstation.tar.gz (sampled X-ray coefficients)
- artifacts-v0.6.8-m12.8k2-workstation.tar.gz (component reference ledger)
- artifacts-v0.6.8-m12.8k4-workstation.tar.gz (reference velocity profiles)

All archive and extracted member hashes are pinned. The helper refuses
an existing output directory, symlinks in archive member selections, or
changed input bytes. Keep the extracted kit local according to the original
atomic data terms; do not upload it as part of the package.

## 3. Run from the MHD snapshot

```bash
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
OUT="$PWD/bhw-uniform64-mpi8"

set -o pipefail
mpiexec -n 8 python -u examples/bhw_uniform64/run.py \
    --snapshot "$SNAP" \
    --inputs "$INPUTS" \
    --chianti-root "$PWD/chianti" \
    --atomic-root "$PWD/atomic" \
    --library "$LIB" \
    --out-dir "$OUT" \
    --confirm-scoped-pilot \
    --allow-portable \
    --formats png pdf \
    2>&1 | tee bhw-uniform64-mpi8.log
```

The snapshot is hash-bound to the original accepted reference
(20,447,232 native cells), not an arbitrary RHDF file. --allow-portable
permits the accepted G analytic illumination tolerance path only where
derived field hashes differ across hosts; native identities, masks and
mass/volume partition remain checked. Omit the flag for strict original
illumination records. Keep it unchanged on restart. Use --no-plots to
compute only numeric products; on a later --resume the figures can be
rendered. Keep all scientific options the same.

The root process first streams and conservatively merges native extensive
moments via Uniform128 to Uniform64, matching the accepted H2 summation
order. It does not average all gas into a single temperature per mixed cell:
only eligible warm subvolume supplies the PIE state. Native hot CIE is
computed separately below. The eight-rank work starts after the serial
coarse-grid and provenance preparation.

| Stage | MPI work and output |
|---|---|
| Coarse hydro and illumination | Rank 0 reads native cells and creates uniform-64.npz; full native mass, volume and candidate coverage retained. |
| Warm PIE | Eight ranks own disjoint 128-bin chunks (2,048 chunks, 259,244 solved bins expected). 801-node rates, H4 equilibrium solver; charge, feedback and independent stationarity checks. |
| Native hot CIE | Eight ranks own original 65,536-row HDF5 chunks. All native phases partitioned; expected 304,575 supported hot CIE rows. |
| Emission attribution | Eight ranks read committed populations only; compute the selected 33 lines with component-specific statuses and volumes. |
| Maps, LOS spectra, PPV | Eight ranks own disjoint lines (line index modulo ranks). All x/y/z axes; PPV pixel and spectral marginals, analytic and channel moments, tails, excluded power, and geometric coverage. |

Restart using exactly the command above plus --resume. Existing checkpoint
payloads and sidecar receipts are read and verified; already committed warm
or hot populations are not solved again. A restart rereads native hydro
for ownership and phase verification and audits numerical products again.
Orphaned or corrupt checkpoints cause a failure rather than deletion or
silent recalculation; inspect them and use a separate fresh output if
needed. Never use a prior frozen qualification directory as OUT.

## 4. Outputs and scientific gates

- run.json, grid.json: input identities, scope, hydro/grid audit.
- warm_population/ and hot_population/: newly committed populations, stable
  grid and native row IDs, one receipt per chunk.
- warm_emitters/ and hot_emitters/: line-power and per-component support
  (legacy excitation, C7/C8 RR/impact, high-T RR and X-ray policies).
- emitter_index.npz: all emitter IDs, velocities, temperatures, known powers,
  true component-support union volumes and native phase partition.
- component_ledger.json: newly synthesized component powers and supported
  volumes, checked against K2, excluding approximate additions.
- maps/: full geometric-bin intrinsic emissivity slices and projected known
  LOS intensity, power and coverage along all three axes.
- selected_line_spectrum.npz and .csv: integrated line luminosities, nominal/original
  wavelengths and phase-resolved coverage; discrete line plot, not a continuum.
- velocity_profiles.npz: warm/hot and combined bin-integrated velocity
  profiles; tails, excluded kinematic power and reference-only approximate
  power recorded separately. The 33 lines are retained in original order.
- cubes/: 99 sparse PPV cubes, four CSR matrices per line/axis (bulk and
  bulk+thermal for each phase).
- moments/: analytic M0/M1/dispersion, finite-window channel moments,
  kinematic/geometric coverage, power and spectral closures.
- figures/: astronomical display labels with original line IDs retained as
  filenames. Includes profiles and PPV moment maps.
- REPORT.json: successful completion of the example's gates, **pending
  workstation review**, not an automatic extension of scientific scope.

Example post-processing:

```python
from chianti_tools.rt.bhw_ppv import load_cube
from chianti_tools.rt.bhw_plotting import plot_velocity_profiles
cube = load_cube(
    "bhw-uniform64-mpi8/cubes/Halpha_z.npz",
    phase="combined", kind="thermal",
)
# Shape (64,64,528), each voxel is velocity-bin-integrated power [erg/s].
plot_velocity_profiles(
    "bhw-uniform64-mpi8/velocity_profiles.npz",
    "new-profile-plots",
    lines=["OIII_5007", "HeII4686", "Halpha"],
    formats=("png","pdf"),
)
```

Scientific qualifications: warm PIE at fixed hydro T in 10^4–10^8 K
subject to rate and geometric masks, native hot low-density CIE on the
original 11.0.2 support (10^8 < T <= 10^9 K for this table), not mixed
equilibrium in one cell. The illustrative PG 1211+143 unattenuated point
source has L_ion=1.567e45 erg/s in 1–1000 ryd and 3.052 pc inner sphere;
the adopted fixed abundance mixture differs from the export's assumed
hydrogen fraction, as in the accepted preparation. No thermal solve,
absorption, scattering, self-consistent attenuated PIE, or emergent
radiative transfer. Hydrogenic low-density and finite-model/interpolation
supports and X-ray bounds retained; held transitions remain unavailable.
No reassignment of cold, nuclear or residual extreme-temperature volume,
no use of capped/residual approximate line contributions, and no
renormalization of finite velocity windows. Newtonian +axis receding,
thermal width from ion mass and hydro temperature; no unresolved
subgrid broadening. The 64³ solution is **not** established as spatially
converged or physically equivalent to native PIE. This example generates
selected lines, not a broadband continuum or full spectral energy
distribution; K6/K7 instrumental and spatial-selection products remain
separate accepted pathways.

## 5. Lightweight MPI smoke test (not a scientific BHW run)

```bash
mpiexec -n 8 python examples/bhw_uniform64/smoke_mpi.py \
    --out-dir "$PWD/bhw-mpi-smoke"
```

This creates tiny synthetic phase-resolved emitters, eight disjoint line
tasks, 24 PPV cubes and their profiles/maps, checks closures and reopens
the immutable output receipts. No snapshot, external coefficient input
or native library is used for the synthetic smoke test.
