# Private v0.6.6 development tree (M12.6a/b candidate)

Do not publish or redistribute this private package; it includes original privately retained atomic inputs and regression fixtures. No public release is authorized. The immutable v0.6.4 M12.5j tree is a separate archive, `chianti-tools-v0.6.4-frozen-private.tar.gz`. The freeze manifest and original acceptance marker are preserved in `qualification/private/m12_5j_frozen/`, along with the cleanup inventory of externalized paths. All 1614 files in the frozen manifest have exact original bytes; the active tree intentionally changes version metadata, documentation and the new opt-in API. Do not update the frozen manifest to certify a new version. Do not overlay v0.6.5 on v0.6.4.

Keep original `artifacts-v0.6.4-m12.5j-final.tar.gz`, `artifacts-v0.6.4-m12.5j.tar.gz`, `artifacts-v0.6.4-m12.5i5.tar.gz`, the original benchmark and `runs.tar.gz` separately. Historical qualifiers that read `qualification/private/` should use the frozen tree; references to separately retained large original archives can be satisfied with the existing evidence-directory option. The frozen archive includes the original manifest and prior private files, but the final and large i.5 evidence archives remain external. Machine-specific `datapath`, native binaries, raw full CHIANTI database and original HDF5 files are not bundled in the active tree. Use the accepted reference `runs.tar.gz`, not newly rerun simulations, for future matched-state checks.

See `qualification/rt/M12_5K4_STATUS.md` for current targeted qualification. M12.5k.1 is accepted according to the December 15 acceptance conversation; the original `artifacts-v0.6.5-m12.5k1.tar.gz` must be preserved separately. k.2 is accepted; k.3 is accepted; k.4 is a vectorized NumPy candidate; k.5–k.9 remain planned. Preserve the original k.2 and k.3 archives separately. The original k.1 source manifest is retained in `qualification/private/m12_5k1/accepted/`; it is not a substitute for the original scientific receipt. The frozen v0.6.4 reference and previous accepted direct kernels remain unchanged.

M12.5k.4 is accepted; M12.5k.5 native evaluator candidate uses the unchanged cache and earlier direct physics. See qualification/rt/M12_5K5_STATUS.md.

M12.5k.5 accepted, including its separate corrective regression archive. M12.5k.6 exact prepared total-only candidate: see `qualification/rt/M12_5K6_STATUS.md`. Preserve all original evidence archives; k.7–k.9 remain planned.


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
