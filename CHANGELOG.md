# Changelog

Release-oriented summary; dates below are documented development/acceptance dates, not necessarily package upload dates. Pre-0.4 detailed release notes (with their original dates) are in [historical changelog](docs/CHANGELOG-legacy.md). See [development history](docs/development_history.md) for milestone context and the maintainer's immutable private evidence for exact qualification results.

## 0.6.15 — development candidate (2026-12-29–30)

- Cross-version precision and scoped regression audit (M12.15.1, accepted 2026-12-30); preserve the previous numerical baseline.
- Independent internal scientific scope review (M12.15.2, accepted 2026-12-30), retaining all deferred/nonpassing gates and discrepancies.
- Documentation and reproducible examples (M12.15.3, 2026-12-30): concise README and changelog, synchronized LaTeX/Sphinx guides, manufactured-data examples and explicit external-data acquisition instructions. Release engineering and publication approval pending.
- Release engineering (M12.15.4, provisional): split private evidence from the lean source candidate, validate packaging boundaries and preserve the five-platform qualification workflow; no publication or new scientific freeze.

## 0.6.14 (2026-12-28–29)

- Bounded BlackHoleWeather production studies with the existing hydro snapshot, PG 1211+143 SED and 33-line reference; native 4096-cell pilot, resource forecasts and rebuilt-binary numerical bridge.
- Superwind matched radial-domain comparison of CIE, PIE, prescribed NEI and direct RT; one snapshot-pair identity accepted, second distinct pair deferred.
- Matched-input Cloudy/XSTAR one-zone and slab comparisons, retaining physical discrepancies and the explicit external 4 GiB RSS exception.
- Intrinsic maps, line ratios, optical/X-ray spectra, selected absorption, PV/PPV and moment products with known support and sensitivity accounting.
- Public-source preparation and Conda-forge installation/platform documentation (2026-12-29); private evidence and redistribution qualification separate.

## 0.6.13 (2026-12-28)

- Selected C II bound-network populations and moving Voigt absorption; scoped static 1D elastic Thomson and isolated complete redistribution.
- Prescribed noncoherent group redistribution, photon/energy ledgers and static momentum/force diagnostics.
- Bounded independent-slab batching, matched parallel scaling, angular/frequency/spatial refinement and durable restart. Small-workload speedup target not met; no coupled multidimensional diffuse PIE or hydro feedback.

## 0.6.12 (2026-12-27–28)

- Native selected intrinsic emission and observer transfer, moving spectra, finite-window/aperture and idealized observer products.
- Bounded manufactured six-axis diffuse-source prototype with pending-generation budget, not physically qualified diffuse PIE.
- Streaming observer integration and supplementary-data acquisition; scoped compact freeze.

## 0.6.11 (2026-12-26–27)

- Rank-local ownership and conservative direct shielding, batched equilibrium; ordered ray-tube and bounded spatial opacity feedback.
- Matched warm PIE spatial sensitivity, adaptive production integration, native pilot profiling, MPI/OpenMP and checkpoint/restart.
- Scientific freeze M12.11.8 (2026-12-27); controlled native pilots, not full native-scale spatial convergence.

## 0.6.10 (2026-12-25–26)

- Adaptive emission/shielding and frequency refinement, threshold-aligned ten-element direct bound-free shielding.
- Moving direct bound-bound absorption; explicitly approximate selected-ion recovery, native fusion and resource optimizations.
- Matched BlackHoleWeather and Superwind direct-transfer application benchmarks; earlier spatial/split targets remain not met; integrated scoped freeze M12.10.9 (2026-12-26).

## 0.6.9 (2026-12-25 scoped freeze)

- Conservative Cartesian/native/uniform/dyadic AMR geometry and indexed ray integrals, direct spectral absorption and fixed-temperature Cartesian PIE.
- Direct emergent spectra, selected scattering and force diagnostics, reduced application pilots and bounded full-33 BHW integration (M12.9.7).
- No general diffuse or full native-scale coupled transfer.

## 0.6.8 (2026-12-22–24)

- Optically thin hybrid BHW warm PIE/native hot CIE; strict known emission versus separate approximate high-temperature/cascade recovery, residual budgets and coverage.
- Selected 33-line spectra, maps, all-axis sparse PPV, velocity profiles and analytic moments; full-width/centered-slit plotting, idealized responses and scientific display labels.
- Uniform64 direct-input reference, shared PG 1211+143 SED with explicit normalization; checkpoint/catalog alignment, [S II] wavelength matching and argparse help fixes (2026-12-24).
- Public-source preparation (2026-12-23), optional pinned Cloudy C25 selected-file acquisition, supplier-specific rights and private checkpoint separation.

## 0.6.7 (2026-12-16 documented M12.7h candidate)

- Coupled spherical fixed-temperature H/He/O and multi-element direct PIE; branch-resolved absorption/primary deposition; optional isochoric thermal coupling.
- Independent radial reference and convergence, explicit opacity rounding audit and native preparation; scoped validity and historical archive provenance.

## 0.6.6 (2026-12-15 documented M12.6a/b candidate)

- Conservative radial shells, prescribed-opacity photon/energy march, species-resolved ionic opacity, primary photoionization and grouped deposition.
- Threshold-aligned frequency/radial convergence, native C++ implementation and matched archived Superwind replay.

## 0.6.5 (2026-12-15 documented M12.5k candidates)

- Prepared process-resolved cooling tables, temperature-grid convergence, verified persistent coefficient cache and chunked NumPy/native interpolation.
- Prepared total-only native evaluation, same-state performance and archived radial replay; independent C++ thermal interface with adaptive backward Euler, explicit floor and energy ledger.
- Fixed density and ionic state; no hydrodynamic evolution.

## 0.6.4 (M12.5a–j; exact release date not recorded in supplied notes)

- GF2012 ion-by-ion cooling and FS10 fixed-temperature heating, Thomson/XSTAR Compton exchange, bracketed thermal equilibrium scans and isochoric stability.
- Modern CHIANTI process-resolved cooling, stationary/metastable references and recombination thermal moments; opt-in cold diagnostics.
- Matched CIE/PIE cooling curves, archived Athena++ normalization/EOS and spherical state/integrated cooling audits; distinct physical approximations retained.

## 0.6.3 (M12.4; exact release date not recorded in supplied notes)

- Fixed-temperature charge-neutral stationary CIE/PIE for supplied rates; scoped collisional ionization, RR/DR, Auger branches and optional CX/secondary models.
- Explicit energy/primary electron ledgers, fixed-temperature convergence and independent reference-model comparisons; no time-dependent NEI evolution.

## 0.6.2 (M12.3; exact release date not recorded in supplied notes)

- Native Verner bound-free cross sections and grouped spectral integration, threshold-aligned rates, energy accounting and C++ parity.

## 0.6.1 (M12.2; exact release date not recorded in supplied notes)

- Explicit SED formats, sampled analytic spectra, source normalization and point-source dilution; grouped photon/energy moments without implicit luminosity rescaling.

## 0.6.0 (M12.1; exact release date not recorded in supplied notes)

- Explicit atomic-data provenance, packed charge chains, plasma state and radiation field foundation; native source and opacity infrastructure.

## 0.5.x — M11 (exact per-version release dates not recorded in supplied notes)

- **0.5.0–0.5.2:** BlackHoleWeather HDF5 reader, unified SMR/AMR leaf-cell model, exact geometry and mass/volume closure.
- **0.5.3–0.5.5:** conservative multiresolution projection, chunked/out-of-core processing, PV/PPV and IFU products.
- **0.5.6–0.5.8:** multiphase selection and explicit extreme-temperature support, multi-line emissivity caches, C++/OpenMP synthesis.
- **0.5.9–0.5.10:** emissivity-weighted phase diagrams and kinematics; scoped BHW scientific validation.

## 0.4.x — M10 (exact per-version release dates not recorded in supplied notes)

- **0.4.0–0.4.2:** hydro reader integration, physical plasma state/composition, 3D CIE line emissivity.
- **0.4.3–0.4.5:** emission maps/luminosities, velocity-resolved synthetic observations, long-slit and IFU.
- **0.4.6–0.4.10:** idealized instrument response, FITS/WCS, spatial selections, physical filtering and region-aware validation.

## 0.1–0.3 (2025-06-10–2026-11-27)

Atomic readers, diagnostics, recombination and abundance tools, native backends and portable packaging. All dated individual entries are retained verbatim in the [historical changelog](docs/CHANGELOG-legacy.md).
