# chianti-tools — Future development roadmap

**Revision:** 24 December 2026  
**Current scientific baseline:** v0.6.8, M12.8l accepted and privately frozen.  
**Current public source baseline:** user-supplied `chianti-tools-v0.6.8.tar.gz` (README badges, restored atomic data, SciPy packaging fix).  
**Immediate action:** M12.9.1–4 scoped workstation accepted. Qualify M12.9.5 advanced extinction, static elastic scattering and radiation-force reference; actual pinned CHIANTI Voigt integration smoke pending.  
**Latest scoped freeze:** `chianti-tools-v0.6.8-bhw-full33-frozen-source.tar.gz` (post-release private workflow freeze, not a new published release).  
**Next after scoped M12.9.5 workstation acceptance:** M12.9.6 BlackHoleWeather and superwind applications using qualified pathways only. Global volume-conservative coupling, general-view image quadrature, frequency-redistributing diffuse scattering and distributed spatial decomposition remain open before production scientific freeze.  
**Release status:** maintainer reported PyPI success on 24 December after the transient hosted runner acquisition/capacity failure ([GitHub Actions](https://github.com/chianti-tools/chianti-tools/actions/runs/51493708187), [PyPI](https://pypi.org/project/chianti-tools/)). Not independently rerun here. Later label/example source changes are distinct and have not been shown to be released.

This roadmap supersedes all earlier *future sequencing* (including the 17–21 December drafts and BHW PIE execution plan). Historical technical records and exact acceptance receipts are not superseded or modified. Numerical qualification, independent physical validation, spatial convergence and public distribution are separate.

## 1. Strategy and immutable baseline

- Preserve M10/M11 CIE and M12.5–M12.8l accepted source/outputs. Do not rerun accepted scientific campaigns, overwrite the private source manifest, or recalculate frozen populations. New scientific transitions are separately versioned and qualified.
- Use existing BlackHoleWeather and superwind snapshots; no hydrodynamic rerun is necessary. Prioritize Athena++ and the actual AthenaPK BlackHoleWeather reader; retain AthenaK compatibility, defer FLASH.
- Native C++17 kernels plus Python, GNU Make, independent serial/OpenMP references; MPI only after single-node correctness. Keep the original temperature by default; coupled thermal roots are opt-in, not a hydro update.
- Preserve source-specific external data and precise units, closed budgets and validity masks. Unavailable support is not zero. Do not activate approximate high-T models silently or turn diagnostics into production-complete emission.

### 1.1 Frozen identities

| Record | SHA-256 |
|---|---|
| M12.8l ACTIVE-SHA256SUMS.json | `f63ec269c00ef5c458e627e17199fbba3c7ae252df02480cc2ba8bc397384b3b` |
| Private tracked source archive | `7be31fbbe212895887b9ab45a08a0a57168db9d3fab18f8e0c8336c47b0d1138` |
| M12.8l workstation archive | `dda75738a207da98efe697236afda7b78616dd007ea742ae430175a735376b15` |
| M12.8l report | `461f7c8d14541dc549acbe89ec7d290025cb4bc44b881495f929dcae6e7043a6` |
| Latest supplied public source tar.gz | `a346a8f6de9537a5fe7a65f6ea238eb2744b3a4c546554eaa23c8eab7241f1a8` |
| Full33 source candidate | `5ce9429c9bc4710ee93d7c19edd63939431cf6239ad601881879329d568f884c` |
| Full33 overlay (direct-input predecessor only) | `3d657ea194df13dac915435e7f00d930231869fd25b86115d25ac135acb794cc` |
| Private frozen reference archive | `583152bc815b32f160b44538f407756d1282789acb56e11df301db4e40c3c8af` |
| Restored-data manifest | `6cdcaf762477b8ef707e82d004d4223e7ac991be12643c1d120f77ffa575dd0c` |

Scientific freeze: 1642 source entries, 1627 K7 entries unchanged; 6 focused tests, 59 integrated K2–K7/L tests, 9/9 gates. 80 distinct receipts; 53 exact evidence archives independently verified, 27 receipt-only. Workstation checked all 4096 I3/J checkpoint pairs and 99 original PPV cubes. Raw large arrays were not returned with the compact report. Use `frozen-references/v0.6.8-M12.8l/`; retain the separate exact original source archive and all original evidence.

Public package: 1640 passed, 17 skipped, zero failures/errors, 44.99 s after building native radial library; focused restoration/downloader/radial tests 29 passed in 0.85 s. Do not confuse this with the 59-test freeze or a new physical qualification. The public archive is a derived distribution tree, not the 1642-entry private science manifest.

## 2. v0.6.8 closeout and actual scientific scope

| Milestone | Accepted scope/status |
|---|---|
| M12.8a–e.3 | Independent reference protocol, scoped Cloudy/XSTAR diagnostic comparisons, live thermal diagnostics and actual superwind pilot; not full physical equivalence |
| M12.8f–h.3 | BHW preparation, central source illumination, conservative coarsening, sampled populations; not global convergence |
| M12.8h.4–h.6 | CPU/native and MPI/hybrid checkpoint/scaling development qualified within recorded workloads |
| M12.8i.1–i.3 | Uniform 64³ pilot, frozen warm PIE and input/checkpoint identities |
| M12.8j, k.1 | Scoped emissivities and spatial maps |
| M12.8k.1a–b | Conditional hot continuum and disjoint native ten-element CIE fallback |
| M12.8k.1c.1–c.8 | Hydrogenic atomic/radiative/cascade/recombination extensions; finite RR contribution, partial support |
| M12.8k.1d.1–d.5e.6f | Selected high-ionization lines, continua, explicit support, relative/relativistic diagnostics, high-T charge closure and private standalone approximate data runtime |
| M12.8k.1d.5e.5d | Separate ceiling sensitivity, not additional strict coverage |
| M12.8k.1e | Remaining phase/ionization-age/equilibrium-validity work deferred, not a completed scientific qualification |
| M12.8k.2 | Selected optically thin hybrid spectra, 33 lines and band continuum |
| M12.8k.3 | Differential e–i free-free spectra, not full continuum |
| M12.8k.4 | Three-axis Newtonian velocity profiles and budgets |
| M12.8k.5 | 99 PPV line/axis cubes, moments, coverage and window closure |
| M12.8k.6 | Exact grid-aligned volume partitions, full-depth apertures and PPV pixel/window ledgers |
| M12.8k.7 | Idealized Gaussian PSF/LSF and joint field/aperture/channel closure |
| M12.8l | Accepted scoped integrated freeze (22 December) |
| Public cleanup, restored data, SciPy dependency | Accepted workstation baseline and packaging-only fix (23 December); corrected release success reported 24 December |
| Package-wide labels | User workstation: 20 passed with atomic restoration/downloader tests; machine IDs and physical data unchanged |
| Uniform64 full33 workflow | Scoped accepted; direct preparation, strict and extended MPI runs, 39 focused tests, 264 kinematic figure files. Full raw reference remains workstation-held. |
| M12.8i.4–i.5 | Adaptive full production and native/HPC production remain deferred; do not confuse geometry support with population production |

### 2.1 Exact BlackHoleWeather reference

- `snapshot_high_turb_02080.rhdf`; 20,447,232 native leaf cells from the preparation catalog. CHIANTI 11.0.2. Coarse grid `m12_8h2-grids/uniform-64.npz`; 262,144 cells, 259,244 solved warm PIE rows and 2,900 excluded bins (2,892 outside central source; eight source-intersecting). Keep actual abundance and illumination provenance.
- Illumination: stationary isotropic illustrative PG 1211+143 template, ionizing luminosity 1.567 × 10^45 erg/s over 1–1000 Ryd; central source radius 3.052 pc. No attenuation; actual optical thinness not established. Fixed hydro temperatures, original PIE eligibility 10^4–10^8 K.
- Disjoint native hot CIE: 304,575 cells, 63 payloads, ten-element support at 10^8 < T ≤ 10^9 K. Residual 105,334 cells have conditional H/He diagnostics only; 2,282 above the K1a model limit unsupported. Coarse warm PIE and native hot CIE remain frozen.
- C8 RR: 240,767/259,244 warm rows supported (92.8727% rows, 93.2829% eligible volume); 18,477 warm rows and all native hot CIE rows lack supported hydrogenic RR line coefficients; impact excitation remains unsupported in this scope. No retroactive rewriting of J original coefficients.
- I3/J: 2048 population and 2048 emissivity checkpoint payload/receipt pairs, 128 rows per checkpoint. Preserve `m12_8i2-uniform64-full`, `m12_8j-uniform64-full`, D5d hybrid maps, original `m12_8k5-cubes` (99) and all support/residual masks. Do not regenerate them for M12.9.1.
- 33 selected lines × x,y,z, 99 ledgers; strict selected luminosity 1.2029441291189821e42 erg/s, separate approximate ceiling increment 1.3436115870398458e36 erg/s; maximal relative integrated ledger discrepancy 1.1825913263223952e-14. These are selected, known components, not bolometric output or bounds on unresolved physics.
- K5 moments retain coverage, kinematic and finite-window loss. K6 is grid-aligned selection, full-depth aperture; no general oblique or partial cell selection claim. K7 is idealized Gaussian response, not calibrated detector, photon counts, continuum observation or full RT.

### 2.2 Spatial and computing constraints

Historical H2 candidate counts: uniform 64³ 259,244 states; 128³ 2,067,459 states; adaptive 656,879 states. Native eligible 17,287,764. H3 sample: 1,945 unique native and 379 coarse states; individual passing sample bins 6/8, 5/8 and 9/14; matched regions 3/4, 3/4 and 4/4 respectively. Adaptive sample matched-region maximum ionic TV and ionic EM proxy errors were 0.9917% and 1.949%; not a global convergence guarantee. Uniform 64³ was chosen as the bounded local pilot, not an assertion of adequate spatial resolution for all observables. Older BHW plan runtime estimates (including ~4.3 h and 5–8 h scenarios) are planning estimates, not measurements for future RT.

Preserve independent native, uniform and adaptive IDs. Never interpolate ion fractions or densities across voids, mix warm/hot components without a conservation contract, or infer AMR ray physics from coarsening alone. Escalate to adaptive/128³/native production only after representative measured pilots, memory/I/O/scaling audit and explicit approval for expensive workloads.

### 2.3 Historical post-freeze direct-input candidate

The candidate-stage results below are retained for provenance; the pending workstation gate is superseded by section 2.4.

This is a reproducibility and usability follow-up to v0.6.8, not a new science freeze. The original archive-bound example passed 22 workstation tests and an eight-rank synthetic smoke but failed on the missing M12.8g archive. Its first direct-input successor passed 24 tests but depended on `bhw-coefficients-private`. Both dependencies are rejected in the current full33 candidate. Do not use the obsolete kit or historical qualification archives as run inputs; the optional old archive helper is for maintainers only.

**Required scientific inputs:** original reference RHDF, raw `pg1211_spectrum.dat` (SHA-256 `ff15f3dcb89b8109436a136ef770d76dc09b4c3f6aca41e7dab0c466c144e75f`), explicit ionizing luminosity (reference 1.567e45 erg/s over 1–1000 ryd), CHIANTI 11.0.2, restored atomic files and verified original C25.00 data. Use the existing downloader or a local `--cloudy-root`. The six consumed original members are hydro_pcs.dat, hydro_tpnl_n100.dat, h_coll_str.dat, h_iso_recomb.dat, HS_e1a.dat and HS_e2a.dat. The original SED and snapshot hashes are enforced; another positive ionizing luminosity is a distinct physical run.

- `examples/bhw_uniform64/build_inputs.py` regenerates the selected coefficients before geometry, illumination, 801-node rate table and 4096-group radiation preparation. `line_coefficients.py` evaluates the original kernels. `line_support_recipe.json` includes only fixed sampling coordinates, masks, atomic identities and network metadata, not actual coefficient values. The new receipt schema is `bhw-direct-inputs-v2` (rebuild old V1 directories).
- 9 legacy lines + 6 H/He lines + 18 X-ray identifiers = 33; 99 line-axis PPV products. Finite Case A RR n≤100 (5050 levels per ion), supported H I finite n≤5 impact, SH95 overlap, high-T D5b RR and sampled X-ray stationary/cascade checks; original support including low-density restrictions and S XVI held/unsupported. No new high-n topoff, hot impact, full continuum, physical validation or unsupported zero.
- Eight MPI processes, one OpenMP/BLAS thread each, H4 shared library. Rank 0 conservatively remaps native→Uniform128→Uniform64. Fresh checkpoints for disjoint warm PIE/native-hot CIE. Preserve existing frozen populations and masks; new inputs and outputs independent, identical-input-only restart.
- Output geometry and ownership audits, warm/hot populations/emitter checkpoints, selected-line spectrum CSV/NPZ, velocity profiles, maps and geometric coverage, 99 sparse PPV cubes and moments, publication-style PNG/PDF labels, component ledger, REPORT.json. Known/nonzero/unavailable are distinct. No arbitrary viewing direction or detector model. Positive-axis receding convention, finite velocity/tail accounting and Newtonian <0.05c scope unchanged.

| Current candidate evidence | Status |
|---|---|
| Local focused/related tests | 111 passed (27 focused + 84 related) |
| Actual C25 regeneration compared to frozen references | C7 10 series/106 nodes, C8 6/36, D5b 6/36; max relative discrepancy 2.220446049250313e-15 each; exact statuses and masks |
| CHIANTI X-ray frozen sampling policy | 6239 coordinates (Si XIII 1497, Si XIV 1299, S XV 1481, S XVI 0, Fe XXV 1445, Fe XXVI 517); archived value/mask and synthetic checks pass; actual live database pending |
| Real local eight-rank synthetic smoke | 8 synthetic lines, 24 cubes, restart, power/coverage closure and spectrum pass |
| sdist/data preservation | 875 files; recipe and generator included; existing backend and all 85 atomic paths unchanged |
| Full physical reference-snapshot run | **Pending workstation**; no new 33-line physical result or timing claim |

**Historical workstation gate (superseded by section 2.4):** use latest full33 source (or overlay on exact direct-input predecessor); build `make -C src/chianti_tools/cpp -f Makefile.bhw_h4 rt-bhw-h4 OPENMP=1`; run the 27 focused tests and eight-rank smoke; prepare using snapshot, SED, explicit luminosity and original atomic roots; run `mpiexec -n 8 python -u examples/bhw_uniform64/run.py` with the new receipt and fresh output. Exact arguments are in the candidate's example README and 24 December handoff. Collect input generation and run logs, receipts, REPORT.json, component/power/coverage/PPV ledgers. Check live coefficient masks/sampling gates, expected 259,244 warm bins and 304,575 native-hot cells for the reference input, 99 cube marginals, output support and numerical closure. Only after review proceed to geometry. Do not require repeat campaigns or old qualification arrays. Stop on mismatches; do not relax prior accepted gates.

### 2.4 Accepted Uniform64 full33 integration and visualization — 24 December 2026

Maintainer acceptance recorded separately from immutable M12.8l. The direct input build, eight-rank strict run, focused D5e.6e/f extension, and corrected standalone PPV renderer completed on the reference snapshot. 39 focused integration tests; 33 lines, 99 strict and 99 extended PPV cube receipts; 264 PNG/PDF figure files independently audited. All 33 lines have 99.9969482421875% geometric coverage (eight source bins excluded); combined integrated-profile closure maximum 5.175041321502005e-15 over all lines/axes/broadening kinds. Corrected CLI and 12 local extended tests pass; no claim of a new full workstation regression.

Strict and approximate increments remain separate. Nine Fe RR links remain missing; whole-element 1e9 K endpoint fallback retained. Cold conditional CIE and nearest-node coefficients are approximate, particularly [N II]/[S II]; S XVI proxy unqualified, no promotion of relativistic diagnostics. Density and kinematic eligibility remain, and no physical equivalence or spatial convergence is claimed.

Freeze directory: `frozen-references/v0.6.8-BHW-Uniform64-full33/`. Preserve actual strict, integrated and input folders using the checksum verifier in the source package; compact evidence has report hashes but not all raw cube/checkpoint arrays. Do not resume a strict run under altered source fingerprints. Use Uniform64 as a scoped regression reference in native/uniform/adaptive geometry, volume/phase/power conservation and PPV/moment comparisons; allow physically meaningful differences from changing spatial resolution. Keep prior M12.8l exact manifest separate. M12.9.1 may now begin without repeating prior science.

## 3. v0.6.9–v0.6.15: agreed conservative 3D RT sequence

| Planned version | Milestone | Scientific target |
|---|---|---|
| **v0.6.9** | **M12.9.1** | Native and uniform/adaptive AMR geometry; conservative ray traversal, spatial selection, opacity infrastructure and analytic transfer fixtures |
| v0.6.10 | M12.9.2 / M12.10 | Frequency-dependent direct RT, bound-bound/bound-free opacity and first absorption spectra on fixed populations |
| v0.6.11 | M12.9.3 / M12.11 | Self-consistent attenuated PIE, coupled opacity and optional thermal balance; distributed direct RT |
| v0.6.12 | M12.9.4 / M12.12 | 3D RT-PIE emission and direct emergent spectra; combined emission and absorption on qualified pathways |
| v0.6.13 | M12.9.5 / M12.13 | Advanced absorption, resonant/electron scattering development, emergent radiation and radiation-force diagnostics within qualified approximations |
| v0.6.14 | M12.9.6 / M12.14 | BlackHoleWeather and superwind scientific applications and independent comparisons |
| v0.6.15 | M12.9.7 / M12.15 | Integrated scientific freeze, documentation and release qualification |

None of these versions or gates is yet implemented. Suggested subdivisions below are a proposed implementation plan, not new accepted milestones.

### 3.1 Immediate M12.9.1 implementation and qualification

1. **Geometry contracts:** immutable 3D Cartesian leaf IDs, centers, signed domain bounds and positive widths, volume, level/block/cell provenance, units in cm; adapters from existing Athena++/AthenaPK/AthenaK readers as applicable. Nonoverlapping leaves, refinement consistency, complete domain (or explicit holes) validated. Uniform and adaptive representations require explicit source/volume receipts, not a guessed lattice. Reject invalid geometry, duplicated ownership, inconsistent coordinate orientation, and unsupported curvilinear geometry.
2. **Ray traversal:** finite normalized directed rays with positive segment lengths; ray-box/slab intersection and ordered entry/exit distances. Robust treatment of axis-parallel, negative directions, boundary/tangent/corner hits, origins inside/outside, clipping, vacuum holes, and AMR refinement boundaries. Deterministic boundary ownership (half-open rule) and stable IDs. No duplicate length, gaps other than explicit vacuum, or traversal beyond the requested interval. Avoid O(Ncell × Nray) for production; a slow brute-force oracle is valuable on small fixtures.
3. **Spatial selection:** exact per-leaf axis-aligned boxes, partial-cell intersection volume on piecewise constant fields, projected windows and finite-depth rays separated from volume selection. Document off-grid support and selection ordering; preserve K6 semantics for existing full-depth windows.
4. **Column and opacity infrastructure:** contract for segment contributions ΔN_i = n_i Δs and Δτ(E) = κ(E) Δs, with explicit units, immutable supplied state/coverage and missing masks. Use existing accepted ionic opacity/atomic data only when valid; no silent recomputation, no silent zero for missing populated ions. Gray analytic fixtures and fixed-population opacity integration are acceptable; physical spectral BB/BF and full production 3D transport are M12.9.2.
5. **Analytic gates:** empty/vacuum, homogeneous slab, stratified two-zone slab, oblique chord, multi-level AMR uniform-field invariance, exact selection/complement closure, finite ray clipping, holes, reference oracle with fixed random seed, no mutation of source state, fail closed on invalid input. For pure absorption I_out = I_in exp(-τ); for fixed constant emission coefficient and κ > 0, I_out = I_in exp(-τ) + (j/κ)(1-exp(-τ)); verify thin/zero-opacity limit continuously. At this stage these are manufactured transfer fixtures, not a complete frequency solver.
6. **Scope qualification:** independent analytic/oracle tests, serial/OpenMP parity only if native implementation added, deterministic cell order, absolute + relative tolerances declared before review, finite values, positive lengths, explicit unsupported behavior, refinement invariance for equivalent fields, separate path/column/opacity ledgers. Preserve accepted public regression and private freeze receipts. Return local candidate, exact source hashes, focused regressions, workstation instructions and compact qualification artifacts. Do not require actual BHW populations for analytic fixture qualification. Real snapshot geometry smoke optional only when user supplies input; no full run.

**M12.9.1 local candidate status (24 December 2026):** implemented as an additive Python/NumPy Cartesian leaf mesh and BVH reference with native reader adapters, uniform and explicitly dyadic adaptive geometry, ray/column/opacity ledgers and sparse conservative overlap receipts. Local gate: 41 focused tests (320 independent random ray comparisons), manufactured Uniform64 with 262144 leaves and 32 analytic rays (maximum relative transfer intensity error 3.89e-15), and tiny AthenaK VTK geometry CLI smoke. All old scientific kernels and reference files retained. Actual native BHW/Athena++/AthenaPK smoke, Python 3.15 workstation qualification and any production native throughput claim remain pending; do not label this stage accepted before review. No physical spectral opacities or coupled populations were added. Refer to `qualification/amr/M12_9_1_STATUS.md` and the compact local evidence.

### 3.2 M12.9.2 — direct spectral transfer on fixed state

Frequency groups with exact threshold alignment and conservative group moments; bound-free ionic opacity and qualified bound-bound line opacity (oscillator strengths, lower/upper populations, stimulated emission prescription, line-profile conventions, velocity frames). Direct source rays, optical depth, absorbed photon/energy ledgers, emergent absorption and equivalent widths, finite bins and convergence. Pure absorption first; compare analytic slabs, shielding, spherical 1D accepted radial reference and uniform/AMR matched models. No self-consistent new PIE until M12.9.3; no scattering implied.

### 3.3 M12.9.3 — self-consistent 3D PIE and distributed direct RT

Iterate attenuated radiation, ionic populations and opacity with residual, positivity, particle/energy conservation and convergence criteria. Keep hydro temperature by default; optional thermal roots with explicit branch/stability and incomplete-network caveats. Treat secondary/Auger/CX using accepted scoped providers. Validate radial symmetry against M12.7 reference, thin limit against M12.8, front locations, frequency/spatial refinement, iteration history. MPI rank ownership, boundary exchange, memory/I/O, checkpoint/restart and serial/thread/rank agreement. New populations receive distinct manifests; never overwrite the frozen reference.

### 3.4 M12.9.4 — direct emergent emission + absorption

Use qualified CEL, RR/ORL, free-free, free-bound and fluorescence only where supported. Integrate emissivity attenuated to observer; distinguish intrinsic and emergent spectra, source/foreground attenuation, finite field/windows and missing contribution. Reuse K2–K7 products as optically thin limiting reference, including PPV moments, projections and idealized response. Include absorption line and continuum diagnostics with exact support masks; no arbitrary normalization or incomplete physical coverage claims.

### 3.5 M12.9.5 — advanced absorption, scattering and radiation force

Develop resonant and electron scattering separately with identifiable angular/frequency redistribution approximations, conservation and convergence. Pure absorption directional force density f = (1/c)∫κ_E F_E dE; use directional flux and avoid treating scalar intensity as flux. Electron scattering, multiple scattering, redistribution, line driving and diffuse sources each require independent qualifiers; not guaranteed all in one release.

### 3.6 M12.9.6–9.7 — applications and freeze

Apply validated pathways to BlackHoleWeather and superwind using existing snapshots and explicit spatial selection. Compare three models: frozen CIE v0.5.10, frozen optically thin hybrid PIE+CIE v0.6.8, qualified attenuated 3D PIE new state. Compare maps, spectral energy distributions, line diagnostics, absorption equivalent width, line ratios, velocity profiles, coverage masks, phase and spatial diagnostics, integrated powers; matched state/input abundances and grids where feasible. Check independent Cloudy/XSTAR/reference comparisons only within their model differences. Formal freeze after source hashes, regression, independent physical comparison, convergence and reproducible package/doc tests; release gates separate.

## 4. Atomic data and public distribution

- CHIANTI 11.0.2 and separate rc_data remain externally obtained, frozen identities intact. Cloudy C25.00 archive DOI 10.5281/zenodo.16946071, URL https://zenodo.org/records/16946071/files/c25.00.tar.gz; archive selected-file downloader `download_cloudy_data` optional for RT/photoionization, `cloudy_data` directory; explicit local archive supported. Existing manifest and selected file SHA-256s fail closed. Do not substitute new Cloudy release or unpack entire archive indiscriminately.
- 56 restored original files (2,572,568 bytes), 52 matched frozen tracked source and four pinned high-T bundle; 84 original atomic inventory files plus RESTORED-DATA-SHA256.json. KM93 fluorescence, GF2012, FS10, CHXDAT, Compton and high-T/RR/DR source data incl. references; all retained. Git .gitattributes prevents newline rewriting. The private high-T manifest `public_distribution: false` is unchanged; redistribution clearance not assessed, and neither software GPL nor numerical acceptance automatically grants data publication rights.
- Parallel atomic gaps: preserve partial modern cooling network, low-density/cold validity, missing high-n/He I/hot RR and impact excitation, high-temperature relativistic rate links, pair physics, nonequilibrium ionization, electron-ion temperature decoupling, finite line lists, complete continuum and external physical validation. New physical tables require provenance, units, support, validation, independent data-version IDs and explicit opt-in. The proposed distinct Zenodo supplementary-data release remains on hold pending individual rights and approval.
- Public package cleanup moved historical development detail from main README and chronological user guide to technical/development history; historical private proof retained outside distribution. Keep future package boundaries, docs requirements scipy>=1.14.1 and runtime NumPy>=1.22 plus SciPy>=1.14.1, source/installed smoke and cross-platform ABI qualification. Existing conda recipe remains historical (v0.3.136.2), future update after target release and hash selection.

## 5. Architecture, scaling and future releases

Preserve CPU-first C++ kernels and Python public API, GNU Make and serial reference; profile ray geometry, group loops, memory, layout, allocations and I/O before optimizing. Use spatial index or AMR-specific traversal, structure-of-arrays, chunk/rank local data, threaded reproducibility and checkpoint hashes. GPU is a separate optional workstream after CPU correctness: bounded representative kernels, device/host parity, double-precision error budgets, memory transfers and throughput, portable fallback; no premature GPU-specific redesign. Multi-rank/GPU performance claims require measured matched workload.

Beyond v0.6.x: M13 time-dependent NEI (ionization age, advection, stiff source terms and NEI validation); M14 advanced/diffuse multidimensional RT and scattering, including nonlocal frequency/angular effects; M15 separate native simulation/RMHD integration through hydro adapters and source-term conservation. Prioritize Athena++/AthenaPK/AthenaK; no FLASH or hydro integration claim without qualification.

## 6. Immediate action checklist

1. Preserve the released public v0.6.8 source, the latest full33 example candidate and the exact private M12.8l freeze separately; record hashes. The maintainer reports PyPI passed; the follow-up example is not itself a new release.
2. Preserve and authenticate the accepted strict, extended and prepared-input directories on the workstation; retain original snapshot, SED, H4 library and source identities. The compact freeze and visualization qualification are complete; full byte-level local copy verification is pending.
3. M12.9.1 local implementation complete on the reviewed full33 public-derived tree. Maintain separate private development receipts, ancestor hash and source delta. Do not overwrite v0.6.8 or its scientific reference.
4. M12.9.1 local focused analytic/oracle gates passed; perform the scoped workstation qualification and review. No expensive adaptive/native full production without separate request and accepted gates.
5. Advance directly through the planned sequence only upon scoped acceptance. Any new public upload requires the correct new source/version, release qualification and data-rights review.

## 7. Historical references and change control

This consolidated revision reconciles the supplied earlier roadmaps (17 December general roadmap, through K1b 18 December, K1c8 20 December, D5e3d and D5e5 21 December, and BHW_roadmap_PIE.md). Retain their exact original files as historical decision records, alongside the comprehensive private TECHNICAL DEVELOPMENT RECORD. Their stale pending statements, earlier K-numbering (K5 instrument/K6 freeze), and estimated production timings are superseded by actual K2 spectra, K3 differential continuum, K4 profiles, K5 PPV, K6 volume/windows, K7 idealized observations and L freeze. The new roadmap makes no change to historical acceptance receipts.


## M12.9.1 workstation acceptance / M12.9.2 local candidate addendum

M12.9.1 accepted (41 tests, 32 Uniform64 rays, five source hashes verified, Python 3.15.3). M12.9.2 local PASS (30 focused tests; real PG1211/Verner fixed-state synthetic integration, 1321 actual groups; photon/energy closure 4.44e-16). Actual CHIANTI bound-bound file check and new workstation acceptance remain pending. Historical local-pending text above is superseded by this addendum. Preserve previous references.


## M12.9.2 workstation acceptance / M12.9.3 scoped local candidate

M12.9.2 accepted, including actual pinned CHIANTI transition and archived moment closure. M12.9.3 locally passes 21 focused tests, 1/2/4 rank parity and cross-rank restart, 36-cell cross-owner shielding (30 rays cross ownership), radial and frequency refinement and discrete angular escape closure. No accepted science campaigns repeated. Workstation qualification pending. Center-ray direct PIE is self-consistent at cell centers, not a globally photon-conservative volume deposition algorithm. Distributed rays/solves exchange packed fractions; replicated geometry/state and final arrays remain, so production adaptive BHW scaling, full global volume conservation, thermal coupling and angular convergence remain open; do not imply completed full M12.9.3 production scope. Preserve prior accepted records unchanged. This addendum supersedes earlier pending-status text.


## M12.9.3 workstation acceptance / M12.9.4 scoped local candidate

M12.9.3 accepted on Python 3.15.3: all four reports PASS; 21 focused tests, real CHIANTI smoke, all source hashes match, serial/MPI2/MPI4 restart NPZ fields exactly equal (54 iterations, reaction residual 6.740e-11), cross-owner shielding 30/36. The exact archive and file-level acceptance receipt are preserved.

M12.9.4 local PASS: 23 new tests and adaptive observer reference with directional energy closure 2.19e-16, optically thin profile relative error 1.21e-11, volume closure 2.22e-16 and idealized response closure 1.11e-16. CEL/RR/ORL and qualified continuum/fluorescence inputs use existing powers; free-free wraps the existing spectral Gaunt provider. Actual external CHIANTI CEL and free-free smoke and workstation acceptance pending. Pure absorption, fixed state, bounded serial axial apertures; no global photon deposition or arbitrary inclination image quadrature claim. Exact emitted photon-count response not implemented. General-view distributed production renderer and remaining advanced physics deferred; preserve previously accepted science unchanged. This latest status supersedes historical pending statements.

| Milestone | Status |
|---|---|
| M12.9.1 geometry | Workstation accepted |
| M12.9.2 fixed-state spectral transfer | Workstation accepted |
| M12.9.3 direct PIE / MPI | Scoped workstation accepted |
| M12.9.4 emergent spectra | Scoped local PASS; workstation pending |
| M12.9.5 advanced absorption/scattering/forces | Next after gate |
| M12.9.6 BHW and superwind | Planned |
| M12.9.7 integrated scientific qualification | Planned |

 
## M12.9.4 workstation acceptance / M12.9.5 scoped local candidate

M12.9.4 workstation accepted: 23 tests, actual CHIANTI O III 5007 CEL and
free-free smoke PASS, all source/output hashes verified, archived independent
energy closure 2.75e-16, local and workstation NPZ products agree within
3e-12 relative tolerance. Preserve exact workstation archive and receipts.

M12.9.5 local PASS (22 new tests): Voigt absorption and supplied albedo,
separate true absorption/electron/resonance, first-interaction beam force
and static plane-parallel elastic multiple scattering with energy and
momentum budgets. PG1211 continuum fixture energy closure 8.507e-13,
local momentum closure 3.636e-16; resonance 1.234e-15 and 2.132e-16.
Finite two-stream spatial and angular convergence documented. External
pinned CHIANTI Voigt smoke and workstation review pending. No previous
science campaigns repeated. Same-group coherent approximation only;
full 3D diffuse transfer, motion-dependent/redistributing/polarized
scattering, Compton energy exchange, line driving and hydro feedback remain
open. M12.9.6 applications may advance with qualified pathways only.

| Milestone | Latest status |
|---|---|
| M12.9.1 geometry | Workstation accepted |
| M12.9.2 direct spectral RT | Workstation accepted |
| M12.9.3 direct PIE/MPI | Scoped workstation accepted |
| M12.9.4 emergent spectra | Scoped workstation accepted |
| M12.9.5 advanced extinction/scattering/force | Scoped local PASS; workstation pending |
| M12.9.6 BHW and superwind | Next after scoped gate |
| M12.9.7 integrated science qualification | Planned |

This addendum supersedes earlier pending-status text, not accepted science.

## M12.9.5 workstation acceptance and M12.9.6 reduced application candidate

M12.9.5 accepted: 22 focused tests, actual CHIANTI Voigt smoke PASS, all
reported source and output hashes verified; numerical parity with local
NPZ results and independent energy closure verified. Original evidence
and acceptance receipt frozen. Previously accepted scientific campaigns
were not repeated.

M12.9.6 local PASS: five new focused integration tests, Cartesian BHW and
spherical superwind manufactured applications. BHW residual 3.6574e-8,
angular energy closure 3.3307e-16; serial/two-rank arrays identical.
Superwind residual 9.5500e-10, radial energy closure 1.4757e-16, annular
quadrature maximum shell volume error 2.2409e-5. Application integration
now includes CIE/thin/direct PIE, continuum absorption and force, supported
Thomson diagnostics and isolated O III emission/PV. Actual raw snapshot
workstation runs remain pending. These H/He/O branch-only pilots do not
constitute a new full-33-line scientific qualification; frozen v0.6.8
results remain the reference. Full global diffuse RT, temperature and
element coverage, and native-scale production remain open.

| Milestone | Latest status |
|---|---|
| M12.9.1 geometry | Workstation accepted |
| M12.9.2 direct spectral RT | Workstation accepted |
| M12.9.3 direct PIE/MPI | Scoped workstation accepted |
| M12.9.4 emergent spectra | Scoped workstation accepted |
| M12.9.5 advanced extinction/scattering/force | Scoped workstation accepted |
| M12.9.6 BHW and superwind | Reduced local candidate PASS; actual workstation pending |
| M12.9.7 integrated scientific qualification | Planned; after application review |

## M12.9.7 — bounded integrated application / freeze candidate (2026-12-24)

M12.9.1–5 remain accepted. M12.9.6 actual BHW8 and superwind32 PASS within reported scope; unresolved exact superwind pair identity vs separately uploaded benchmark retained. No old scientific campaigns repeated. M12.9.7 adds Uniform64 (262144 leaves) and budgeted adaptive 32/64 (default at most 131072 leaves), 64³ observer pixels/voxels, shared H/He/O 8³ shielding with branch-only full-layout one-way warm PIE, approximate residual populations, 33 lines, direct line-center continuum attenuation and complete scoped PPV/PV/moments products. Six focused local tests, restored spectral/branch data smoke with manufactured coefficients, and synthetic adaptive PPV smoke pass. Workstation timing and actual 33-line products are pending. Native-scale all-element coupled RT remains deferred; adaptive refinement above Uniform64, shielding refinement and all-element feedback, scattering and frequency redistribution remain future scope. Do not freeze M12.9.7 as production scientific parity before reviewing actual workstation evidence.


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

### Current milestone status (supersedes historical pending notes)

| Milestone | Status |
|---|---|
| M12.9.1 geometry and analytic transfer | Accepted |
| M12.9.2 frequency-dependent direct transfer | Accepted |
| M12.9.3 fixed-temperature coupled PIE and MPI | Scoped accepted |
| M12.9.4 emergent spectra | Scoped accepted |
| M12.9.5 advanced absorption/scattering/force | Scoped accepted |
| M12.9.6 BHW and superwind | Scoped accepted; superwind pair identity unresolved |
| M12.9.7 full-33 integrated application | Scoped workstation accepted and frozen |

### Next development (proposed, not implemented)
1. Retain accepted Uniform64 and adaptive 32/64 datasets as reference fixtures; compare independent emission and shielding refinement on a bounded subset before larger production runs.
2. Improve supported coefficients for recovery-dominated Si XIV and S XVI, remaining Fe links and cold optical gas as a future targeted effort, not a replay of frozen atomic campaigns.
3. Extend adaptive shielding/all-element opacity feedback and memory-scalable traversal, qualify directional transport and moving-line absorption; integrate scattering/forces when physically supported.
4. Scale to native AMR only after resolution and runtime/memory gates; progress toward full post-processing RT and hydro coupling. Maintain earlier references unchanged.

## v0.6.10 / M12.10.1 — 2026-12-25 current action

The latest scoped scientific baseline is the accepted v0.6.9 M12.9.7 workstation freeze. M12.10.1 implementation/local fixtures PASS; actual Uniform32/64/128 and Adaptive32/64 and 32/64/128 fixed-shield convergence pending. This current action supersedes stale planning statuses above, not their historical records. No earlier scientific campaign is reopened. Proceed to subsequent production frequency-dependent RT/adaptive shielding only after review of the new evidence.

## v0.6.10 / M12.10.2 — 2026-12-25 current action

M12.10.1 scoped adaptive-reference accepted/frozen; full spatial convergence NOT_MET retained. M12.10.2 candidate adds independent U8/U16/U32 and adaptive 8/16/32(/64) shielding with fixed A128 emission. No new Uniform128 emission run. Use compact shielding-only comparisons followed by selected endpoint rendering; actual qualification pending. Subsequent optically thick all-element global coupling and diffuse redistribution remain open.

## v0.6.10 / M12.10.3 — current action, 2026-12-25

| Milestone | Objective | Status |
|---|---|---|
| M12.10.1 | Adaptive emission refinement | Frozen, scoped |
| M12.10.2 | Independent adaptive shielding | Frozen, scoped; original split gate NOT_MET |
| M12.10.3 | Frequency-group refinement and spectral convergence | Local candidate; workstation pending |
| M12.10.4 | All-element bound-free opacity and shielding feedback | High priority, next after review |
| M12.10.5 | Velocity-dependent bound-bound absorption | Planned |
| M12.10.6 | Targeted atomic-rate and emission recovery | Planned |
| M12.10.7 | C++/OpenMP/MPI performance and memory | Planned |
| M12.10.8 | Integrated BlackHoleWeather and superwind | Candidate — local integration PASS; actual workstation pending |
| M12.10.9 | Scientific qualification and v0.6.10 freeze | Final |

No Uniform128 emission run needed for M12.10.3. Radiation and emission geometry remain fixed at the scoped references to isolate spectral effects. Retain prior atomic and scientific evidence.

## v0.6.10 / M12.10.4 — current action, 2026-12-25

| Milestone | Objective | Status |
|---|---|---|
| M12.10.1 | Adaptive emission refinement | Frozen, scoped |
| M12.10.2 | Adaptive shielding | Frozen, scoped; original split gate NOT_MET |
| M12.10.3 | Frequency-group refinement and spectral convergence | Workstation accepted and frozen |
| M12.10.4 | Ten-element bound-free opacity and shielding feedback | Local candidate, workstation pending |
| M12.10.5 | Velocity-dependent bound-bound absorption | Next after review |
| M12.10.6 | Targeted atomic-rate and emission recovery | Planned |
| M12.10.7 | C++/OpenMP/MPI performance and memory | Planned |
| M12.10.8 | Integrated BlackHoleWeather and superwind | Candidate — local integration PASS; actual workstation pending |
| M12.10.9 | Scientific qualification and v0.6.10 freeze | Final |
| v0.6.11 | Full native-scale self-consistent PIE | Future main objective |

No previous campaigns repeated.

## v0.6.10 / M12.10.5 — current action, 2026-12-25

| Milestone | Objective | Status |
|---|---|---|
| M12.10.1 | Adaptive emission refinement | Frozen, scoped |
| M12.10.2 | Adaptive shielding | Frozen, scoped; original split gate NOT_MET |
| M12.10.3 | Frequency-group refinement and spectral convergence | Accepted and frozen |
| M12.10.4 | Ten-element bound-free opacity and shielding feedback | Accepted and frozen |
| M12.10.5 | Velocity-dependent bound-bound absorption | Accepted and frozen — scoped |
| M12.10.6 | Targeted atomic-rate and emission recovery | Accepted — scoped approximate integration |
| M12.10.7 | C++/OpenMP/MPI performance and memory | Accepted (scoped workstation PASS) |
| M12.10.7a | Native RT kernel fusion and memory optimization | Accepted scoped workstation numerical PASS |
| M12.10.7b | C++ source consolidation and architecture cleanup | Accepted scoped workstation PASS |
| M12.10.8 | Integrated BlackHoleWeather and superwind | Candidate — local integration PASS; actual workstation pending |
| M12.10.9 | Scientific qualification and v0.6.10 freeze | Final |
| v0.6.11 | Full native-scale self-consistent PIE | Future main objective |
| M12.13 | Resonance scattering and frequency redistribution | Future |

No previous campaigns repeated. Bound-bound direct absorption does not
qualify a resonant scattering source or frequency redistribution.

M12.10.5 accepted on 2026-12-26. Next M12.10.6; no previously accepted campaign replay.

M12.10.6 candidate: focused integration, nine local tests PASS; full-33 fixed-shielding actual workstation review pending. M12.10.7 performance remains next after scoped acceptance. No previous qualification reopened.

M12.10.6 workstation evidence accepted within approximate integration scope, with Si XIV sensitivity and cold fixture-only limits retained. Proceed to M12.10.7.

M12.10.7 candidate: local focused, coupled restart and matched transport scaling PASS. Actual BHW parity and workstation performance pending. M12.10.8 integrated applications next after scoped review.

M12.10.7 scoped workstation acceptance: 7 strong / 4 weak receipts, full-33 intrinsic parity and coupled restart frozen. M12.10.7a adds the seven native modules to libctrt.so and is locally qualified; workstation review precedes M12.10.8. See [M12.10.7a technical development record](M12.10.7a-Technical-Development-Record.md).

M12.10.7a workstation accepted within demonstrated fixed-shielding/intrinsic scope; M12.10.7b refactor preserves native ABI and science. Further production optimization: profiling during M12.10.8; rank-local state, bounded spectral tiles, static ray reuse, native observer/PIE and MPI ownership in M12.11–M12.13. See [M12.10.7b record](M12.10.7b-Technical-Development-Record.md).

M12.10.7b frozen: 21 focused tests, full-33 ledger byte-identical to M12.10.7a. M12.10.8 candidate integrates shared adaptive ten-element direct shielding, three emission geometries, 33-line PV/moment products, selected absorption and superwind prefix/RT1D parity with explicit pair identity. Seven new focused tests PASS locally. See [M12.10.8 record](M12.10.8-Technical-Development-Record.md) and [workstation procedure](M12.10.8-workstation.md). M12.10.9 remains pending actual review.
