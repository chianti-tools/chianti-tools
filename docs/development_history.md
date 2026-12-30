# Development history

This page is a release-oriented history, not a user workflow. Historical candidate text, exact workstation receipts, archived raw inputs and stage-specific qualification scripts are retained in the maintainer's private scientific record. The README and guide describe the current interfaces instead. Publication does not certify additional physics or redistribution rights.

| Development series | Main outcome |
|---|---|
| 0.1–0.3 (M0–M9) | Atomic readers, diagnostics, recombination and abundance tools, native backends and portable packaging |
| 0.4 (M10) | Simulation readers, CIE synthesis, velocity-resolved and instrumental products |
| 0.5 (M11) | Conservative multiresolution AMR geometry, native acceleration and BlackHoleWeather CIE closure |
| 0.6.0–0.6.2 (M12.1–3) | Atomic opacity, source SEDs, grouped energy and rate infrastructure |
| 0.6.3 (M12.4) | Scoped fixed-temperature coupled equilibrium and energy-ledger checks |
| 0.6.4 (M12.5a–j) | Heating/cooling and thermally coupled models |
| 0.6.5 (M12.5k) | Process-resolved tabulation, verified cache, native evaluation |
| 0.6.6 (M12.6) | Conservative spherical direct transfer |
| 0.6.7 (M12.7) | Coupled radial ionization and thermal models |
| 0.6.8 (M12.8) | Optically thin hybrid PIE+CIE BlackHoleWeather post-processing and scoped freeze |

## Historical topics moved from the README and guide appendices

The following development labels are retained for provenance only; they are linked to the functional chapters in the user guide.

| Original label | Scientific outcome / user-guide location |
|---|---|
| M12.4i.7–i.8 | Integrated fixed-temperature equilibrium and scoped numerical freeze; Radiation Fields and Fixed-temperature Ionization Equilibrium |
| M12.5a | GF2012 ion-by-ion cooling; Thermal Balance and Cooling |
| M12.5b | FS10 heating and GF2012 cooling for supplied temperatures |
| M12.5c | Thomson and XSTAR Compton exchange |
| M12.5d–e | Coupled thermal-equilibrium root, scans and isochoric stability |
| M12.5f–f.2a | Modern CHIANTI process cooling, opt-in bound-network and stationary-reference checks |
| M12.5g–g.1 | Thermal-loss ledger and recombination thermal-moment review |
| M12.5h | Opt-in low-temperature atomic cooling diagnostics |
| M12.5i.1–i.1a | Same-population warm CIE comparisons and cross-platform stationary robustness |
| M12.5i.2 | Matched-population PIE cooling |
| M12.5i.3–i.5 | Historical Athena++ normalization/EOS audit, spherical HDF5 reconstruction and integrated radial cooling |
| M12.5i.6–j | Integrated comparison and private scientific freeze |
| M12.5k.1–k.2 | Prepared cooling nodes and convergence of interpolation tables |
| M12.5k.3 | Verified persistent cooling cache |
| M12.5k.4–k.5 | Bounded-chunk NumPy and opt-in native evaluation |
| M12.5k.6 | Prepared native total-only evaluation |
| M12.5k.7–k.8 | Same-state benchmark and archived radial replay |
| M12.5k.9 | Native thermal interface on supplied fixed-density and fixed-population states |
| M12.6a–b | Radial geometry and prescribed-opacity photon transport; Spherical Radial Radiative Transfer |
| M12.6c | Cell-local ionic opacity |
| M12.6d | Species-resolved absorption and primary photoionization |
| M12.6e | Frequency-group energy ledger and deposition |
| M12.6f–h | Energy/radial convergence, native radial transport and archived superwind replay |
| M12.7 | Coupled radial equilibrium, branch-resolved deposition, thermal balance and independent numerical convergence |
| M12.8a–j | Reference-model comparisons, optically thin illumination and frozen coarse-grid populations/emissivities |
| M12.8k–l | Hybrid warm PIE/native hot CIE line and continuum products, kinematics, spatial selections, idealized observations and integrated scientific freeze |

## Private v0.6.8 closure

The M12.8l workstation scientific freeze (22 December 2026) passed nine integrated gates and 59 focused tests; it verified 2,048 population and 2,048 emissivity checkpoint pairs, 63 hot CIE checkpoints and 99 original line/axis PPV cubes. The private baseline is not a public release or an assertion of complete spectral coverage, complete physical equivalence or full 3D transfer. Current public code and data boundaries are described in [scientific scope](scientific_scope.md).

The next planned work is geometry and conservative ray traversal for 3D transfer. It is not part of this release.

## v0.6.9 candidate — M12.9.1

Cartesian leaf geometry, conservative indexed rays and analytic fixed-state transfer are implemented and locally qualified (41 tests, 32 Uniform64 analytic rays). Workstation acceptance and physical spectral transfer remain pending. The inherited v0.6.8 scientific references are unchanged.

## M12.9.1 acceptance and M12.9.2 candidate

M12.9.1 workstation accepted on Python 3.15.3, 41 focused tests, 32 Uniform64 rays; five source hashes match. M12.9.2 adds fixed-state direct spectral transfer with existing Verner kernels, 30 new local tests and real PG1211 SED integration. Actual CHIANTI line file smoke and workstation acceptance pending. Prior scientific references unchanged.

## M12.9.2 acceptance and M12.9.3 direct PIE candidate

M12.9.2 workstation: 30 passed, six source hashes match, actual pinned CHIANTI line smoke passed. M12.9.3 adds iterative direct center rays and charge balance, optional accepted Auger/FS10/CX feedback, MPI target ownership and rank-independent restart. Scope is fixed temperature and replicated state; no claim of globally conservative volume deposition or production adaptive BHW scaling.

## M12.9.3 workstation acceptance and M12.9.4 observer-spectra candidate

M12.9.3 workstation accepted: source hashes verified, 21 focused tests,
1/2/4 ranks at 54 iterations, max reaction residual 6.740e-11,
serial/MPI/restart NPZ arrays exactly equal and 30/36 cross-owner shielding
rays. The four workstation reports, logs, results and checkpoints are frozen
under `frozen-references/v0.6.9-M12.9.3`. M12.9.4 adds grouped direct
emission + absorption, exact axial finite-pixel AMR projection, separate
intrinsic/emergent/foreground budgets, Doppler profiles, PV and moments,
finite-window tails, support propagation and an idealized energy response.
Local 23 focused tests pass. Actual CHIANTI CEL/free-free smoke and new
workstation acceptance are pending. No prior atomic qualification repeated;
arbitrary-view area integration, distributed observer rendering and global
diffuse photon conservation remain open.

## M12.9.4 workstation acceptance and M12.9.5 scattering/force candidate

M12.9.4 workstation accepted: 23 focused tests, real CHIANTI O III CEL and
free-free emissivity smoke PASS, all six source hashes and nine output hashes
verified. Independent archived energy ledger closure 2.75e-16; numerical NPZ
parity with local candidate within 3e-12 relative tolerance. Evidence frozen
in frozen-references/v0.6.9-M12.9.4. M12.9.5 adds direct Voigt extinction and
process-resolved beam momentum, and a static plane-parallel multiple
scattering reference with normalized Thomson dipole and isotropic/dipole
resonance kernels, independent energy/momentum conservation, and explicit
support/physical-scope gates. Twenty-two new focused local tests pass.
Coherent same-group scattering only, not Compton or thermal resonance
frequency redistribution. Actual pinned CHIANTI Voigt transition integration
smoke and workstation acceptance remain pending. Prior atomic-physics
campaigns and reference products are unchanged.

## M12.9.5 workstation acceptance and M12.9.6 application candidate

M12.9.5 is accepted on Python 3.15.3: 22 focused tests, actual CHIANTI
Voigt smoke PASS, all seven source and eight output hashes verified,
local/workstation parity within 2.7e-15 scaled and independent continuum
energy closure 8.508e-13. Evidence frozen under
`frozen-references/v0.6.9-M12.9.5`. Prior scientific campaigns not repeated.

M12.9.6 adds bounded H/He/O fixed-temperature BHW and superwind workflows
using existing qualified pathways and explicitly limited approximations.
Five focused new local tests and two application fixtures pass. Real raw
snapshots, full-33-line parity and production scaling were not evaluated;
actual workstation review remains pending. No full 3D diffuse or Compton
transfer is implied. See `docs/sphinx/amr_applications_m12_9_6.md`.

Manufactured BHW MPI two-rank output arrays are identical to serial,
including support masks, plasma, continuum and observer products.

M12.9.6 actual BHW rate-policy correction: original five workstation
fixture tests passed and source/output hashes verified. Actual BHW8
failed before PIE at legacy guard. Added explicit approximate
D5e6e/f electron-rate bridge and per-cell provenance, without modifying
hydro temperatures or accepted source files outside the application.
Seven focused local tests pass; actual BHW remains pending.

## M12.9.7 bounded full-33 integration candidate

M12.9.6 actual BHW8 and superwind32 scope accepted on submitted reports
and independent product review; exact superwind snapshot parity with the
separately uploaded benchmark remains unresolved. Scoped evidence retained.
M12.9.7 adds phase-conservative Uniform64 and budgeted adaptive 32/64
emission, shared reduced coupled H/He/O shielding, full-layout warm
branch-only PIE and restored approximate residual CIE and emissivity,
line-center direct continuum observer absorption, compact/full PPV, PV
and moment figures. No native-scale RT or full-layout self-consistent
shielding claimed, no earlier scientific qualification replay. Six new
focused local tests passed; actual full-33 workstation run and freeze pending.


## M12.9.7 workstation acceptance and v0.6.9 scoped integrated freeze (2026-12-25)

**ACCEPTED — bounded full-33 BHW integration.** Workstation audit PASS, six
focused tests PASS; two source hashes and common snapshot/SED/input receipts
verified; no historical campaigns replayed. Uniform64: 262144 leaves,
207.914 s; adaptive 32/64: 131069 leaves, 171.306 s (1.214× speedup, 17.61%
elapsed reduction). Both share 8³ shielding, 486 actual threshold-aligned
groups and 64³ observer grids. All 33 intrinsic luminosities agree within
0.782%; known geometric coverage 99.996948% on both (same nuclear source
exclusion). All 99 directional profile power budgets close within 2.88e-15;
max normalized profile TV 0.593%, binned centroid shift 0.641 km/s and
binned dispersion difference 1.227%. Original workstation PV/moment audit
PASS; independent pixel-level arrays not included in compact receipt.
Representative figures confirm recovered jet regions for S XV z and Fe XXVI
Lyα1. Exact original hashes and compact numerical receipts frozen in
frozen-references/v0.6.9-M12.9.7 and separate private workstation bundle.
Uniform64 remains baseline; adaptive recommended for this bounded workload,
not proven native convergence. Si XIV/S XVI Lyα recovery dominated;
Fe XXVI Lyα ≈1.85% recovery. Previous v0.6.8 and M12.9.1–6 references
untouched; superwind identity limitation retained. No native-level
all-element RT, diffuse scattering coupling or absolute atomic validation
claimed. Public distribution qualification remains separate.

## v0.6.10 / M12.10.1 — candidate

Adaptive emission refinement and fixed-shield spatial convergence audit added. Local manufactured fixtures pass; actual workstation five-run scientific convergence remains pending. v0.6.9 remains the accepted scoped reference.

## v0.6.10 / M12.10.2 — candidate

M12.10.1 scoped adaptive-reference accepted: A128 matches U128 within all original tolerances at 6.85× speedup; original full spatial gate NOT_MET. Independent adaptive shielding and conservative source/observer traversal implemented; local qualification PASS, actual workstation pending.

## v0.6.10 / M12.10.2 — scoped workstation freeze (2026-12-25)

Maintainer-directed acceptance of conservation, ray traversal, fixed-probe transmission and full-33 endpoint reproduction. 18 focused workstation tests and MPI fixture pass. U8/U16/U32 have 512/4096/32768 leaves; A32 and A64 both retained 512 leaves, so original adaptive split gate NOT_MET remains unchanged. Weak absorption-relative change is material; heating/forces convergence is not claimed. Exact workstation evidence and receipts frozen under frozen-references/v0.6.10-M12.10.2.

## v0.6.10 / M12.10.3 — frequency-refinement candidate

Fixed A128 emission/U8 shielding; threshold-preserving fixed and adaptive frequency refinement with exact source moments, grouped opacity, photon/energy closure, local rate/heat diagnostics, independent spectral union comparisons and full-33 fine-pair audit. 14 local tests pass on two Python versions; 1/2-rank thick fixture passes. Workstation convergence pending. No previous science replay.

## v0.6.10 / M12.10.3 — workstation accepted (2026-12-25)

All predeclared numerical conservation, spectral, emergent and integrated gates PASS. 559 adaptive versus 1446 fine threshold-aligned groups. Fine-pair maximum full-33 luminosity difference 0.0119271%; zero geometric coverage difference. H/He/O direct shielding on A128/U8; no global deposition or thermal balance claim. Exact original workstation evidence frozen under frozen-references/v0.6.10-M12.10.3.

## v0.6.10 / M12.10.4 — candidate

Ten priority elements in direct bound-free opacity with existing Verner and Auger branching, one-way fixed-state then bounded self-consistent ten-element PIE on frozen U8/g512. Complete per-element opacity, chemical and charge conservation audit; one full-33 endpoint comparison. H/He/O rate policy retained; frozen metal rate data and explicit out-of-domain coefficient approximations. 11 new focused tests on Python 3.12/3.13; serial and MPI2 manufactured thick fixture PASS. Actual BHW workstation pending. Full native self-consistent PIE is v0.6.11 objective.

## v0.6.10 / M12.10.4 — workstation accepted (2026-12-25)

All four gates PASS on fixed A128/U8/g512 (934 actual groups), ten elements
and 112 ionic stages. Feedback 14 iterations, 3.200e-9 maximum residual,
chemical closure 4.263e-14, charge closure zero. Relative to H/He/O the
ten-element coupled energy absorption increases to 2.38628e-4 of the
incident power; photon fraction 4.53358e-5. Absorption remains globally weak.
511/512 cells use supported frozen metal rates, one hot cell uses explicit
bridge/endpoint approximations. All 33 emission-product comparisons
and closures PASS; maximum intrinsic difference 0.029035%, emergent
difference 0.622498%; spatial coverage unchanged. Compact receipts and
original archive hash frozen under frozen-references/v0.6.10-M12.10.4.
No independent raw-map replay or absolute atomic validation.

## v0.6.10 / M12.10.5 — moving bound-bound absorption candidate

Extend direct transfer using existing pinned Voigt and bound-free kernels
with bulk LOS shifts, thermal and microturbulent widths, natural damping
from accepted WGFA rates, explicit level densities and stimulated
emission. Threshold-preserving core/wing frequency refinement and
finite-window equivalent widths; direct continuum and combined spectra.
11 local tests on two Python versions, five continuous quadrature cases
PASS (worst relative EW 5.296e-5, closure 4.441e-16). Actual pinned CHIANTI
smoke pending workstation; optional read-only U8 BHW preview. No older
scientific campaign repeated; direct transfer only, no redistribution.

## v0.6.10 / M12.10.5 — workstation accepted (2026-12-26)

11/11 focused, 5/5 continuous-quadrature, actual CHIANTI H I and Fe XXVI smoke PASS; worst relative EW error 5.296e-5. BHW fixed-U8 preview 18/18 complete/converged; maximum reported fine-pair change 5.928e-6. Independent array audit 25/25 PASS, matching frozen M12.10.4 source/state receipts. Scoped direct-beam acceptance; no resonance redistribution, angular integration or native gas velocity convergence. See frozen-references/v0.6.10-M12.10.5.

## v0.6.10 / M12.10.6 — targeted atomic recovery candidate (2026-12-26)

Additive integration only: 17 restored Fe links with nine endpoint pairs, numerically checked Si XIV/S XVI finite-model interpolation, actual-T cold forbidden recovery, and exact transition identity audit. Nine local fixture tests PASS on Python 3.12/3.13. Workstation full-33 fixed-shielding comparison pending; no new atomic qualification. See [Technical Development Record](M12.10.6-Technical-Development-Record.md).

## v0.6.10 / M12.10.6 — workstation scoped acceptance (2026-12-26)

Nine focused tests, six actual transition identities, independent full-33 ledger checks PASS. Si XIV sensitivity increases ~565/562 times; freeze as explicitly approximate, not physically validated. Fe mixed link balance used on 11,040 rows; cold branch not used. See frozen-references/v0.6.10-M12.10.6.

## v0.6.10 / M12.10.7 — performance candidate (2026-12-26)

Optional native aligned rays and lossless sparse spectral integration; bounded rank-local CSR caches, existing MPI-owned PIE and restart. Nine local tests, mixed-level ten-element coupled parity and MPI restart PASS; 7 strong/4 weak local matched fixture configurations PASS. Workstation application parity and scaling pending. See [Technical Development Record](M12.10.7-Technical-Development-Record.md).

## v0.6.10 / M12.10.7a — native kernel fusion (2026-12-26)

M12.10.7 accepted and frozen within workstation scope. Seven additive C++ modules, opt-in fused transport and residuals, prepared interpolation, general BVH, formal transfer, observer and slab sweeps. Ten new and nine adjacent focused tests PASS locally; matched fixture kernel speedup 2.30x (1x1), 2.55x (2x2), cross-rank restart PASS. Workstation actual BHW parity and timing pending. [Technical development record](M12.10.7a-Technical-Development-Record.md).

## v0.6.10 / M12.10.7b — architecture cleanup (2026-12-26)

M12.10.7a actual workstation numerical and performance evidence accepted scoped. Consolidate five retired C++ source files into AMR/equilibrium/transfer units; preserve 49 radial CT ABI exports and existing physical algorithms; migrate old overlays safely, recreate static archives. 21 focused tests PASS locally; actual workstation smoke pending. See [record](M12.10.7b-Technical-Development-Record.md).

## v0.6.10 / M12.10.9

Scoped scientific qualification: 110 focused local tests and available frozen manifests passed. Integrated M12.10.8 workstation results retained; earlier NOT_MET convergence gates preserved. v0.6.11 will target production distributed fixed-temperature self-consistent PIE.

## v0.6.12–v0.6.15 (2026-12-27–30)

- v0.6.12: observer transport, spectra, products, diffuse-source diagnostics and streaming.
- v0.6.13: selected line/scattering/redistribution and static independent-column slab physics, convergence, restart and matched resource tests; not a general 3D diffuse PIE solver.
- v0.6.14: BHW and Superwind application suites, independent Cloudy/XSTAR comparisons with discrepancies and resource exceptions retained, scoped observables and targeted native pilot (4096 leaves).
- v0.6.15: M12.15.1 compact cross-version precision audit and M12.15.2 independent evidence/scope review accepted; M12.15.3 documentation and reproducible example candidate. No historical campaign repeated; final release and publication pending.
