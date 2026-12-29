# chianti-tools — RT/PIE development roadmap (v0.6.10–v0.6.15)

**Revision:** 28 December 2026. **Latest status:** M12.13.1–6 scoped acceptance, v0.6.13 private scientific freeze; M12.14.1 local compact/fixture PASS; workstation pending. **Baseline:** M12.11.6 scoped workstation acceptance; M12.11.7 reported workstation acceptance; M12.11.8 scoped freeze candidate, compact receipt and distribution closeout pending. Preserve the M12.10.9 scientific baseline. This replaces future sequencing in the M12.10.7b and M12.11 drafts, not their historical evidence. No previously accepted campaign is to be repeated.

| Version | Milestone | Development objective | Status |
|---|---|---|---|
| v0.6.10 | M12.10 | Frequency-dependent direct RT, bound-bound/bound-free opacity and first absorption spectra on fixed populations | Scoped scientific freeze; final release checks |
| v0.6.11 | M12.11 | Self-consistent attenuated PIE, coupled opacity and optional thermal balance; distributed direct RT | M12.11.8 scoped freeze candidate; final receipt and release checks pending |
| v0.6.12 | M12.12 | 3D RT-PIE emission and direct emergent spectra; combined emission and absorption on qualified pathways | Scoped predecessor freeze |
| v0.6.13 | M12.13 | Advanced absorption, resonant/electron scattering development, emergent radiation and radiation-force diagnostics within qualified approximations | Scoped scientific freeze; public release checks separate |
| v0.6.14 | M12.14 | BlackHoleWeather and superwind scientific applications and independent comparisons | M12.14.1 local PASS; physical workstation pending |
| v0.6.15 | M12.15 | Integrated scientific freeze, documentation and release qualification | Planned |

The version objectives describe the **increment over the frozen baseline**, not the first existence of all listed capabilities. v0.6.9 already implemented scoped coupled direct PIE and static scattering fixtures; v0.6.10 already uses bounded ten-element BF feedback at fixed T and 33-line emergent products. The next versions extend scale, consistency, generality and qualified support. None imply automatic equivalence with Cloudy/XSTAR or complete radiation hydrodynamics.

## M12.10.9 final baseline

- Completed development milestones M12.10.1–8 (including 7a/7b); 110 focused local tests passed on the previously rebuilt native backend. 269 manifest entries and eight available original archives matched. M12.10.9 does not turn earlier NOT_MET gates into PASS.
- BHW Uniform64 and Adaptive32/64/128 share 4096 shielding leaves and 934 actual groups (512 requested). Adaptive32/64 is the practical emission reference, not a proof of native or global spatial convergence. O III and Fe XXVI sensitivity, approximate coefficients, zero exercised cold-recovery volume and superwind pair provenance are carried forward.
- Direct formal thick transfer, BF/BB spectra and selected absorption are available; moving BB opacity is not fed back into the current branch-only BF ionization loop. Static elastic scattering remains a separately qualified fixture.
- Preserve strict v0.6.8 full33 and v0.6.9 M12.9.7 references, all recorded approximate and unavailable support, and all private compact receipts. Final documentation (Sphinx/MyST, LaTeX using EPS) and release CI are packaging checks. No mandatory hydro rerun, Uniform128 rerun or full native run.
- Keep a private maintainer archive and a lean separate public GitHub checkout. Keep scientific tests, analytic fixtures, portable build/release scripts, the pinned baseline and public scientific scope. Historical source deltas, evidence manifests, raw logs/checkpoints and large outputs are private. Never remove evidence simply because the numerical milestone has passed.

## v0.6.11 / M12.11 — distributed self-consistent direct PIE/CIE

**Main objective:** optically thick direct frequency-dependent PIE/CIE on production adaptive and eventually native AMR, at prescribed hydro temperature by default. Reuse exact atomic/rate providers, direct ray geometry and fused C++17 library. Approximate rates remain explicit. Do not add a separate RT library. Optional thermal balance is a scoped post-processing extension, not a mandatory native-scale thermal solution or hydro feedback.

| Milestone | Objective | Focused qualification |
|---|---|---|
| M12.11.1 | Rank-local native/adaptive AMR ownership, streaming reader, compact spatial index, partition, resource model and restart | Disjoint cover, exact volume/mass/momentum, globally stable leaf identities, small native subset parity, per-rank RSS and communication |
| M12.11.2 | Distributed adaptive shielding; deterministic ordered cross-owner rays, cache reuse and bounded spectral tiles | Analytic thick rays; cross-rank columns/tau; identical serial and MPI fields; photon and energy balance within stated domain; exercised real refinement |
| M12.11.3 | Batched native all-ten-element equilibrium and prepared-rate interpolation | Element normalization, charge-neutral ne, rate support and stationarity, serial/OpenMP/MPI parity; no endpoint promotion |
| M12.11.4 | Iterative opacity/PIE feedback, convergence control, global deposition where explicitly implemented; optional scoped thermal balance pilot | Fixed-T thin/thick slabs and fronts, damping/restart, independently verified reaction and radiation budgets; optional thermal root with cooling/heating/validity audit |
| M12.11.5 | Targeted warm PIE spatial sensitivity and atomic-support ledger | Locate [O III] 5007/4363 excess and Fe XXVI sensitivity with identical radiation and source mask; no indiscriminate atomic requalification |
| M12.11.6 | Integrate adaptive production BHW and superwind | 33 lines, coverage, PV/moments and direct spectra as regression products; radial comparison on common domain, distinct Athena++ inputs. Scoped accepted, 27 Dec 2026 |
| M12.11.7 | Native-scale pilot, restart, performance/memory | Subdomain pilot before extrapolation; matched strong/weak scaling, rank-local RSS, I/O and restart; complete native snapshot optional. Reported workstation PASS: 512-leaf strong and 4096-leaf weak scaling, actual restart; compact receipt audit pending |
| M12.11.8 | Scientific qualification and scoped freeze | Preserve previous references; acceptance of new integration only, explicit remaining limitations, private/public package checks; scoped freeze candidate |

Prioritize A64 bounded runtime and manageable leaf/group budgets. Do not require Uniform128 or all 20,447,232 native cells as default tests. Increase scale only after measured estimates and convergence diagnostics. Full native MPI ownership is an implementation goal, not a performance guarantee. If an optional thermal pilot is not ready, retain an explicit deferred gate and fixed-temperature default rather than delaying or mislabeling direct PIE.

## v0.6.12 / M12.12 — 3D RT-PIE emission and direct emergent spectra

| Milestone | Objective | Focused gate |
|---|---|---|
| M12.12.1 | Consistent emissivity from converged local populations (CEL, ORL, qualified X-ray and continuum) | Local mass/charge/energy, support/provenance, 33-line regressions and no double counting |
| M12.12.2 | Native/adaptive observer transfer; ordered emission, BF/BB extinction, source functions and foreground handling | Analytic thick emitting slabs, thin-limit recovery, conservative footprints, formal energy ledger |
| M12.12.3 | Velocity-dependent line synthesis, absorption, continuum and blending on common observer paths | Static/moving fixtures, line identity, finite-window EW, thermal/turbulent broadening and opacity support |
| M12.12.4 | PPV/PV, analytic moments, spectra, angular/aperture sampling and conservative response | Marginals, tails, moment parity, spatial and frequency convergence separately; explicit angular diagnostics |
| M12.12.5 | Bounded diffuse/source-term feasibility or operator interface | Manufactured source-term checks only; no assertion of full diffuse PIE or resonant redistribution |
| M12.12.6 | Scalable observer integration and scoped release | Matched A64/A128 if practicable, superwind radial parity, bounded memory, focused qualification |

This version combines emission and absorption consistently on qualified *direct* pathways; do not silently apply scattering-out as thermal absorption or claim that selected BB profiles have already modified local ion fractions. A broader diffuse-feedback solution is a future gate.

## v0.6.13 / M12.13 — advanced absorption, scattering and radiation forces

| Milestone | Objective | Focused gate |
|---|---|---|
| M12.13.1 | Expand supported absorber level populations and line identity; velocity and profile support | Thin/saturated curve of growth and finite-window convergence; reject invalid levels/inversions unless a new model is qualified; ACCEPTED scoped |
| M12.13.2 | Angular transfer and electron scattering | Slab/two-stream benchmarks, angular quadrature, energy and momentum conservation, elastic domain; ACCEPTED scoped |
| M12.13.3 | Resonant scattering with clearly scoped static/moving redistribution | Profile redistribution kernel normalization, photon conservation, reference slabs and limiting cases; ACCEPTED scoped |
| M12.13.4 | Frequency redistribution and reprocessed radiation; assess coupling to PIE | Separate emission/absorption/scatter accounting; explicit noncoherent processes, validity and convergence; ACCEPTED scoped |
| M12.13.5 | Radiation-force diagnostics and process partition | Flux/pressure tensor and local/global force balance, true absorption versus scattering, no hydro backreaction claim; ACCEPTED scoped |
| M12.13.6 | Parallel performance, production feasibility, qualification | Angular/frequency/spatial convergence, matched scaling, bounded memory and failure-safe restart; ACCEPTED scoped, small speedup NOT_MET (1.038×), larger proxy MET (1.167×) |

Actual release scope depends on evidence; general moving resonance redistribution, polarization, Compton redistribution and diffuse multi-dimensional feedback are not promised by a static elastic fixture. Thermal equilibrium and radiation-hydrodynamic coupling are distinct from force diagnostics.

## v0.6.14 / M12.14 — scientific applications and independent comparisons

| Milestone | Objective | Focused gate |
|---|---|---|
| M12.14.1 | BHW production suite, use existing hydro snapshot and PG1211+143 | ACCEPTED scoped: frozen 33 lines, matched physical U64/A64/A128 masks and bounded native512 one-way physical AGN pilot; independent compact audit PASS |
| M12.14.2 | Superwind NEI/PIE/RT benchmark, matched Athena++ snapshots and stellar SED | ACCEPTED scoped: archive-identity physical run, 1–16.5625 pc; five states, independent RT1D; missing historical workstation-identity comparison deferred |
| M12.14.3 | Independent Cloudy/XSTAR one-zone/slab comparisons and appropriate emissivity references | Same input ionizing band, SED, abundance, density and T; document physical/numerical differences, no forced agreement |
| M12.14.4 | Scientific observables: maps, line ratios, X-ray/optical spectra, absorption, PV and moments | Convergence, support fraction, uncertainties and predicted observable budgets |
| M12.14.5 | Resource-qualified targeted larger runs and application freeze | Explicit time/RSS/scaling estimates and user approval for many-hour runs; no mandatory hydro rerun |

## v0.6.15 / M12.15 — integrated scientific freeze

| Milestone | Objective | Focused gate |
|---|---|---|
| M12.15.1 | Cross-version regression and precision audit | New integration and key immutable references; no full repeat of accepted atomic campaigns |
| M12.15.2 | Independent scientific scope review | Conservation, sensitivity, validity and approximation inventories; retain nonpassing gates |
| M12.15.3 | Documentation and reproducible examples | LaTeX EPS, clean Sphinx, equations, units, APIs and external simulation acquisition instructions |
| M12.15.4 | Release engineering | Public/private boundary, clean sdist/wheel, native platform CI and reproducible provenance |
| M12.15.5 | Final freeze and publication decision | Manifest, accepted evidence, versioned development record and explicit maintainer approval |

## Development principles for all versions

- Use existing Athena++/AthenaPK/BlackHoleWeather and superwind outputs; FLASH and GPU are deferred unless a later measured need justifies them.
- Fixed hydro T is the default; opt-in thermal balance is not a temperature clamp. Unsupported states stay identifiable. Physical zero, unavailable, invalid and approximate are different statuses.
- Distinguish formal transport accuracy, local reaction residual, ray closure, global deposition, spatial, spectral and angular convergence; a PASS in one does not imply the others.
- Preserve exact source/input hashes, original failed and passed receipts, and approximation masks privately; no expensive repeat of prior accepted campaigns.
- Native C++17 + OpenMP inside the single libctrt.so, Python orchestration and MPI rank ownership. Profile before moving loops; measure matched workloads, I/O, communication and peak RSS.
- Publish source/compact examples/lightweight tests and the required CI tooling. No external CHIANTI/RC/Cloudy databases, large Athena++/RHDF snapshots, raw cubes, private source manifests or generated binaries in GitHub/sdist. Simulation data may be requested from the author.
- An original NOT_MET gate is retained as such even when a narrower scope is accepted. Roadmap statuses are plans until qualification is recorded.

### M12.14.3 candidate update

M12.14.2 remains accepted for the supplied archive-identity pair; second distinct
pair deferred. M12.14.3 implements matched fixed-T H/He/O thin and slab diagnostics.
Local tests and preparation do not constitute independent-code acceptance.
Workstation Cloudy/XSTAR actual input and numerical comparison pending.
M12.14.4 and later gates unchanged.

### M12.14.3 workstation correction 1

One-zone triad completed; native chianti slab and 35-zone Cloudy slab completed.
Cloudy repeated bin export caused reader failure; all 35 identical blocks
replayed with a bounded reader and unchanged scientific gates. XSTAR slab
and integrated qualification pending. Original individual 1 GiB RSS goal
exceeded by failed workstation run; parent gate unchanged and optional
4 GiB external-only diagnostic ceiling requires explicit operator opt-in,
with original target retained as nonpassing if exceeded. M12.14.4 not started.

### M12.14.3 correction 2

Second workstation run confirmed the Cloudy parser correction and parent RSS
target. XSTAR full-column slab had one finite cell, correctly rejected.
Numerical XSTAR step refinement and authenticated targeted continuation
implemented; actual refined slab results pending. Original external memory
target remains NOT MET despite operator-approved 4 GiB diagnostic ceiling.
M12.14.4 and later unchanged, no hydrodynamic or diffuse-equivalence claims.

### M12.14.3 accepted

Scoped matched H/He/O fixed-temperature comparisons complete; 32/64 native patched XSTAR sensitivity passed; external RSS exception explicitly retained. Oxygen discrepancies remain documented. Next: M12.14.4 observables, using existing BHW and superwind evidence; no hydro reruns or repeated accepted atomic campaigns.

### M12.14.4 candidate

Bounded intrinsic BHW maps, seven ratios, 33-line spectra, support and coefficient-path budgets; physical PPV requires authenticated velocity shards. Superwind direct BF spectra and spherical columns, no invented emissivities. Native application model/rebin sensitivity retained, not statistical uncertainty. M12.14.5 larger runs require explicit resource forecast and approval.
