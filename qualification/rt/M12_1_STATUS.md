# M12.1 — Atomic and native source audit (v0.6.0)

**Status: candidate foundation; local audit and interface qualification passed.**
This is not a PIE or RT scientific freeze. The full CHIANTI 11.0.2 rate-data
comparison and scientific data-source selection remain open. The corrected
v0.5.10 CIE release is the frozen baseline; no existing physics algorithms
or atomic tables are modified. Python >=3.10 and the existing 3.10–3.13
release targets are retained. The new native RT library is opt-in from source;
no new cross-platform RT binary qualification is claimed.

## Atomic inventory

`rt.audit_atomic_coverage()` reads the unchanged legacy fit readers from an
explicit atomic root, with file digests. It inventories the charge transitions
q -> q+1 (ionization) and q+1 -> q (recombination), using N=Z-q for the legacy
bound-electron convention. The optional CHIANTI root inventories matching
`diparams`, `easplups`, `rrparams`, and `drparams` files and compares the
existing fit-based CIE to tabulated `chianti.ioneq` at overlapping exact table
nodes where collisional and RR chains have exact fits. This is a diagnostic
comparison, not a claim that the two rate sets are identical. Complete
CHIANTI rate evaluation, including excitation-autoionization and all RR/DR
fit types, is not yet implemented in the new RT provider.

| Bundled records | Count |
| --- | ---: |
| Voronov electron-impact fits | 406 |
| Badnell RR fits parsed | 330 |
| High-T DR fits | 167 |
| Low-T DR ion entries | 23 |
| Verner 1996 total fits | 185 |
| Verner 1995 subshell rows | 1696 |
| Distinct ion keys in subshell data | 465 |
| H through Zn adjacent charge transitions | 465 |
| Missing exact collisional fits | 59 (Cu and Zn) |
| Missing exact RR fits | 171 |
| DR non-bare transitions without a legacy DR fit | 268 |
| Subshell-only photoionization transitions | 280 |
| Transitions without either PI fit | 0 |

Presence is not validation. In particular, a missing DR fit is not evidence
that DR vanishes, and the existence of a subshell fit does not establish
complete energy coverage, branching probabilities, or physical accuracy.
Samples at 10^4, 10^5, 10^6, 10^7 K exercise existing legacy formulas; they
are not a declaration of physical fit validity. Exact missing RR entries are
reported as null, not as zero or borrowed coefficients.

For the priority H, He, C, N, O, Ne, Mg, Si, S, Fe network: 102 adjacent
transitions, 112 ionic stages, all collisional and at least one PI fit present.
RR is missing for recombining charges Si q=1–2, S q=1–4, Fe q=1–14 (20 exact
fits). The data-selection policy must address these gaps before qualifying
combined equilibrium; retain historical CIE and PIE APIs unchanged. At the
Verner 1996 upper fit boundary the difference from the sum of available
Verner 1995 subshell fits is reported as |a-b|/max(a,b), not an error against
truth. Maximum 0.988593 (Al q=2); among priority species 0.988125 (Si q=3,
5.94314e-20 versus 5.00473e-18 cm^2). M12.3 must examine the fit validity and
subshell interpretation before defining a common cross-section provider.
No artificial smoothing or rescaling is introduced in M12.1.

## Source and architecture decisions

- Existing nebular PIE native backend: local prescribed T and ne, blackbody
  rates, legacy fallback behavior. Do not silently change established ICF or
  diagnostic results. Existing CIE table remains the accepted M11 reference.
  The dark limit of a future combined solver must match equilibrium from the
  **same** collisional/recombination rates, not necessarily a different
  tabulated CIE rate set.
- Legacy native radial attenuation: prescribed opacity per H and trapezoidal
  column integration; not self-consistent or photon conserving at cell level.
  Use as controlled reference only; never port its silent clipping policy.
- Advanced hydro reference: ion-dependent bound-free cross sections, prefix
  sums and incoming/cell optical-depth caches, rate matrices and native
  thermal/NEI solvers are valuable references. The existing broad-band
  photo/heating/Auger/Compton scaling is not a separate spectral integral per
  ion. Some opacity paths depend on passive scalar arrays; decouple them from
  simulation structures. Preserve original radiation-pressure and NEI code
  outside this package for later qualification.
- Python hosts data parsing, SED normalization, snapshots, HDF5, provenance
  and diagnostics. C++17/OpenMP hosts production cross sections, rates,
  equilibrium, thermal and transport kernels. Python/NumPy reference models
  remain small, independent tests. No dependency on Athena, Python, NumPy or
  Kokkos in the native library. Shared C ABI and optional static linkage are
  intended for future native Athena integration. No Athena module is changed.
- Incident RT and emergent observation attenuation are distinct. The M12
  direct-source solver will use photon-conserving frequency-dependent
  absorption, first in radial geometry then on native AMR leaves. This is not
  full diffuse-field or scattering transport. Real BHW application is to
  existing snapshots, not a hydrodynamic rerun. Prescribed hydro temperature
  is the default future mode; radiative equilibrium at fixed density is
  optional, not a dynamical RHD solution. Unsupported states must be explicit.
- Do not use only U/xi to cache spectrally hardened fields; keep energy-group
  or ion-specific rates with provenance. Radiation-state work must be bounded
  in memory, without dense finest-resolution reconstruction. A 128-group
  float64 field on 20,447,232 leaves requires about 19.50 GiB per array.

Private source inventories, detailed audit JSON, checksums and the latest
roadmap are retained locally; no legacy external archives or new external
atomic data are redistributed. Review permissions and citations for any new
atomic datasets before incorporating them.

## Current public interface and native ABI

- `IonLayout((1,2,...))` packs each complete element chain in increasing
  charge q=0,...,Z order; nuclear charges sorted and H first. Offsets are
  prefix sums of Z+1. q=Z-N; spectroscopic stage=q+1.
- `PlasmaState`: chunk-local finite T[K], nH[cm^-3], shared number abundances
  relative to H, and supplied per-element normalized fractions. T origin is
  hydro or external; no equilibrium result is inferred. Arrays are owned
  float64 C-contiguous read-only buffers. Missing cells must be handled
  explicitly outside this state, not converted to zero fractions.
- `RadiationField`: positive increasing energy edges[eV], finite nonnegative
  cell-major photon intensity integrated over solid angle and each energy
  group [photons cm^-2 s^-1 per group]. Not net flux, spectral density,
  photon luminosity, opacity or optical depth. It does not store angular
  information or assert an SED model. Group quadrature is a later milestone.
- `electron_density(state)` evaluates nH sum_Z A_Z sum_q q f_Zq natively,
  the electron contribution of the supplied species only. It does not solve
  the ion fractions, temperature or charge-neutrality iteration. No implicit
  omitted species, no silent normalization or fallback to Python. Invalid
  states are rejected. The C ABI flags invalid cells and emits NaN for them.
- `ct_rt_backend.hpp`, ABI 1: fixed-width dimensions, binary64, contiguous
  caller-owned arrays, no retained pointers or framework-specific types.
  `ct_rt_validate_layout`, `ct_rt_electron_density`, ABI and OpenMP queries.
  Serial or OpenMP per-cell independent work; no fast-math. Static and shared
  targets are opt-in and do not change the existing CEL/PIE/synth build flags.

## Reproduce

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1
make -C src/chianti_tools/cpp rt OPENMP=1
python examples/rt_state_example.py
python qualification/rt/audit_m12_1.py --out m12_1_audit.json
# With original full external CHIANTI tree and extracted private legacy atomic tree:
python qualification/rt/audit_m12_1.py \
  --chianti-root ./chianti --legacy-atomic ../legacy_atomic \
  --out m12_1_audit_full.json
python -m pytest -q -o addopts='' tests/test_m12_1_rt.py
```

The legacy option checks all ten binned-vs-integrated ASCII photoionization
and heating tables, with N/charge and units verified, plus matching file
hashes. All ten passed locally; maxima 4.42495e-10 and 3.66372e-10,
respectively (relative to nonzero ASCII rates). This is serialization/integration
consistency of one reference generator, not independent physics validation.

```bash
make -C src/chianti_tools/cpp rt-static OPENMP=0
c++ -std=c++17 -I src/chianti_tools/cpp examples/rt_native_example.cpp \
  src/chianti_tools/cpp/libctrt.a -o /tmp/ct_rt_example
/tmp/ct_rt_example
# Preserve the usual optional native synthesis backend for full regression:
make -C src/chianti_tools/cpp all synth rt OPENMP=1
make -C src/chianti_tools/f90
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

## Local result and next acceptance gate

- 78 original scientific source and atomic files match the corrected
  v0.5.10 manifest; only old top-level import/version and build metadata are
  deliberately excluded from that manifest. All original scientific C++ and
  Fortran sources are unchanged.
- 35 focused tests passed in both serial and OpenMP builds; 2,048-cell
  independent charge sum and exact native parity across requested 1/2/4/8
  threads. Standalone C++ static link returns electron densities 12 and 2
  cm^-3, with no Python or Athena dependency.
- Full local regression: 636 passed, 28 skipped, 6 historical tarfile warnings,
  zero failures, 24.34 s. Dependency-specific skips remain (Astropy not
  installed); this is not the original workstation environment.
- The full CHIANTI 11.0.2 database was not supplied in this execution. Run
  the external-tree audit and record the missing exact rates and supported
  modern fit types before selecting production M12.3/M12.4 rate sources.
  The local synthetic `.ioneq` fixture exercises the diagnostic path only.
- No actual radiation transport, equilibrium, heating/cooling, source SED
  normalization, snapshot PIE run, Athena integration, or new wheel/Conda
  binary qualification in this milestone. No BHW rerun is necessary for the
  unchanged CIE baseline. M12.2 develops SEDs and source normalization; the
  missing atomic-data coverage and license checks carry forward explicitly.

## Workstation closeout (carried forward into v0.6.1)

Native interface accepted: 35/35 focused tests, 664 full tests passed on
Python 3.15.2, ABI 1/OpenMP 202111, 78/78 frozen science files unchanged.
The returned CHIANTI 11.0.2 inventory reported no expected modern rate
files; restore or locate them before selecting the production rate provider.
Legacy missing RR fits and redistribution review remain open. No claim of
modern-rate equivalence or PIE/RT scientific qualification is made.
