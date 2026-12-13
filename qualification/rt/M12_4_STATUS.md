# M12.4 — v0.6.3 combined equilibrium candidate

Baseline: v0.6.2 with qualified-default Zenodo update, final workstation evidence 754 passed and 20/20 spectral gates. Default CHIANTI 11.0.2, full database preserved. Existing M11 frozen algorithms and M12.3 spectral kernels unchanged. ABI 1 extended additively; equilibrium extension version 1.

## Local results

- 22 focused tests pass (analytical H, upward jumps, synthetic CX, invalid inputs, interpolation, Auger branch conservation and diagnostic secondary energy conservation).
- 6/6 supplied-rate scientific gates pass with the actual 61-temperature workstation reference table (296 evaluated transitions, 18,056 coefficients).
- Dark CIE maximum per-element L1 discrepancy 2.419e-14 against independent log-ratio calculation. For 122 optically thin stellar and AGN states, maximum summed absolute fraction discrepancy versus dense stationary matrices 1.098e-13; maximum charge error 3.626e-12. Exact thread reproducibility at 1 and 8 threads. 78 frozen-source entries pass (76 identical, two previously approved exceptions).
- The supplied rate table is a numerical reference, NOT an independent atomic physics evaluation. Raw CHIANTI 11.0.2 files are unavailable locally; the independent DI/EA/RR/DR reader is provisional and may require corrections after actual-data tests. The raw comparison is a separate gate with 1% relative tolerance above 1e-80 cm3/s and a diagnostic CIE table comparison. Do not certify the raw provider yet. Reference temperatures 1e4–1e7 K; no extrapolation.
- Auger: 1090 tabulated probabilities, normalized tabulation rounding, 144 sparse upward jumps on priority layout. 225 unlisted active multi-electron shell cases explicitly assigned single ionization only for the diagnostic; strict default raises. Branches use Verner 1995 subshell cross sections, not hybrid total cross sections. No Auger kinetic energy yield model yet.
- CX: supplied two-body coefficients, stationary damped iteration, explicit nonconvergence. External CHXDAT v5.2.0 parser inspected on legacy archive (204 fit segments, 171 reaction keys); no redistribution of external file, no independent physical validation. Outside-range disabling is opt-in; stiff network performance unqualified.
- Secondary: opt-in high-energy H/He partition diagnostic and explicit supplied secondary rates. No self-consistent secondary feedback from full spectral energy deposition, no net heating or thermal solve. M12.4 remains candidate until these gaps are addressed.

## Workstation commands

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
make -C src/chianti_tools/cpp all synth rt OPENMP=1
make -C src/chianti_tools/f90
REF=qualification/private/m12_3/workstation/chianti_rate_comparison.json
SED=qualification/private/sed_reference
python -m pytest -v tests/test_m12_4_equilibrium.py
python examples/rt_equilibrium_example.py --rate-comparison "$REF" --sed "$SED/pg1211_spectrum.dat" --threads 8
python qualification/rt/qualify_m12_4.py --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_4.json
python qualification/rt/qualify_m12_4_rates.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_4_raw_rates.json
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

Raw-fit gate failures should be returned with their diagnostic JSON rather than worked around. No BlackHoleWeather rerun necessary. No production acceptance implied by the supplied-rate gates. Sphinx/LaTeX compilation and cross-platform wheel qualification not performed.

Full local native-enabled regression: 748 passed, 28 skipped, 10 existing tarfile warnings in 39.96 s. Expected workstation total 776 with the same dependencies as the accepted 754-test baseline; not yet measured. All native libraries compiled. The example also ran successfully. Local qualification used the actual evaluated reference coefficients, not the original raw database.

## Workstation follow-up and provider update

Workstation: 776 passed (21.37 s), 22 focused, 6/6 supplied-rate gates, maximum dense L1 1.109e-13, maximum charge error 3.6253e-12. Raw-fit gate failed with negative DI spline cross section. Candidate follow-up adds clip/signed_reference/error policies and reports per-ion correction magnitude without relaxing parity. Legacy adapter reproduces CIE for seven complete-RR elements; ten-element hybrid diagnostic uses reference RR for 20 missing stages, without overwriting legacy RR. Three new tests pass (25 combined focused). Run `qualification/rt/compare_m12_4_providers.py` with the same reference and SED directory; optionally add `--chianti-root` after raw parity. Actual raw files not present locally; independent RR supplementation and modern DR dataset ingestion remain pending.

## Actual 11.0.2 rate subset follow-up

373 supplied rate-file hashes and 332 consumed files match the complete reference manifest; the subset does not reproduce the full-tree inventory. Raw reference-compatible evaluation passes 5/5 gates using `--fit-policy chiantipy --di-negative signed_reference --allow-subset`; full-knot clipped candidate passes 4/5, with ionization parity explicitly failing. Reference-compatible maximum DI+EA error 1.6621664e-4, RR 6.7117025e-15, DR 4.6062637e-16. The S II near-threshold undershoot, Fe XI header discrepancy, Fe XIII extrapolation and nine-knot EA compatibility are recorded. Actual raw RR can supplement all 20 legacy RR gaps without using ChiantiPy. Both raw model variants compared in CIE and irradiated equilibrium; no physical production acceptance, no broader-temperature validation or trparams/advanced recombination implementation.

New combined focused tests: 28/28. The 1% parity gate has not been relaxed. For the full workstation database omit `--allow-subset` so complete inventory equality is checked.


### M12.4e — Total recombination and nonnegative DI interpolation

CHIANTI 11.0.2 `.trparams` files contain tabulated total recombination coefficients (cm³ s⁻¹) for the recombining ion. Select `recombination="prefer_total"` to replace RR+DR for ions with a TR file. The reader uses log-log linear interpolation with exact node recovery and rejects temperatures outside the table; this is a documented chianti-tools interpolation choice, not a claim of exact IDL parity. `recombination="rr_dr"` remains the backwards-compatible default. Separate RR/DR arrays are retained for diagnostics; do not add TR to them. `ElectronRateTable.evaluate_balance(T)` returns `(C, effective_recombination)` and must be used for charge-balance calculations. `evaluate(T)` still returns `(C, RR, DR)`. The radiation and Auger equilibrium wrappers use the effective rate automatically.

```python
provider = rt.ChiantiElectronRates("./chianti")
table = provider.prepare_table(
    layout, temperature_grid,
    fit_policy="full", di_interpolation="local_pchip",
    di_negative="error", recombination="prefer_total",
)
C, alpha = table.evaluate_balance(temperature_K)
```

`di_interpolation="local_pchip"` preserves the cubic interpolant except on intervals whose interior stationary minima are negative. Replace those intervals with shape-preserving PCHIP. Values match at the knots; derivatives may differ across repaired intervals. Hold the scaled cross section constant beyond the last supplied knot rather than extrapolate a cubic polynomial; the unscaled cross section then decreases asymptotically as ln(E)/E. This is a provisional high-energy tail model, not an independent physical validation. Global `pchip` and original `cubic` remain available. The signed reference convention requires cubic interpolation. The default remains unchanged until the physical model and extended temperature range are qualified.

On the supplied ten-element data, six TR tables (S III, Fe II–VI) span 10–1e9 K in the files; this tabulated range is not a physical validity certification. The local repair affects only S II scaled interval 0–0.05. At 1e4–1e7 K, the maximum Fe charge-state L1 discrepancy against chianti.ioneq drops from 0.81006 to 0.01150 with TR. Global PCHIP worsens agreement for O and Ne; retain the localized repair as the recommended candidate. The raw fit parity gate for the old signed reference remains unchanged. No original database files are modified. Thermal balance, coupled CX/secondary qualification and high-temperature quadrature/validity qualification remain pending.

See `qualification/rt/qualify_m12_4e.py` and `compare_m12_4_providers.py` for the independent CIE and supplied-radiation comparisons. TR selection changes the physical model, so a difference from the RR+DR-only ChiantiPy reference is not itself a numerical failure.

Local 17/17 actual-file gates and 38 focused tests passed. Full regression timed out without failure reported; workstation rerun required.

### M12.4f — Extended temperatures and electron-rate convergence

M12.4e workstation acceptance: 792 tests passed in 20.69 s; 17/17 gates. Retain the physical candidate (`full`, `local_pchip`, `error`, `prefer_total`) and all historical/default options. M12.4f adds an optional shell-threshold-resolved Maxwellian quadrature. The `laguerre` rule retains its previous behavior and is the compatibility default; `quadrature="split"` integrates each subshell separately in excess energy $x=(E-I_s)/(k_{\rm B}T)$, using Gauss–Legendre quadrature on intervals split at transformed spline knots, thermal breakpoints and a cutoff $x=80$. `ngl` denotes the order **per interval**, not the total number of samples. The split rule requires `local_pchip` or `pchip` and `di_negative="error"`. It is not a new atomic cross section or relativistic rate model. The special H-/He-like sequence expressions remain unchanged, including their own high-energy behavior.

For each subshell, the nonrelativistic rate is

$$
C_s(T)=\sqrt{\frac{8k_{\rm B}T}{\pi m_e}}\exp(-I_s/k_{\rm B}T)
\int_0^\infty (x+I_s/k_{\rm B}T)\,\sigma_s(I_s+xk_{\rm B}T)e^{-x}\,dx.
$$

The optional `temperature_scope="nonrelativistic"` rejects grids outside 100–1e8 K. This is an engineering investigation window, not a proof of the fit validity, and ignores relativistic corrections even inside the window. The backwards-compatible `diagnostic` scope imposes no extra window. Independently of scope, `prefer_total` fails if any selected TR table cannot cover the requested grid; do not silently switch to RR+DR or extrapolate TR. Numerical stress tests extend the TR model to 1e9 K and the explicitly separate RR+DR model to 1e10 K, but these high-T results are not production predictions. The dimensionless thermal energy $k_{\rm B}T/(m_ec^2)$ reaches 0.01686 at 1e8 K, 0.1686 at 1e9 K, and 1.686 at 1e10 K. Individual published atomic-fit ranges and the applicability of a ground-state, low-density network must still be respected.

```python
import numpy as np
from chianti_tools import rt

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
provider = rt.ChiantiElectronRates("./chianti")
# Numerical candidate for this ten-element layout, not a universal validity range.
table = provider.prepare_table(
    layout, np.geomspace(100., 1e8, 1201),
    fit_policy="full", di_interpolation="local_pchip",
    di_negative="error", recombination="prefer_total",
    quadrature="split", ngl=24,
    temperature_scope="nonrelativistic",
)
# Reuse across cells/iterations. The arrays are per cell and ionic stage.
for cell_slice, C, alpha in table.iter_balance(temperature_K, batch_size=8192):
    # Process this batch with the local radiation and density arrays.
    pass
```

The rate table contains 1201 nodes at 0.005 dex over 100–1e8 K. The rate arrays and temperature nodes occupy 4,313,992 bytes (about 4.11 MiB) for 112 packed stages, including the optional total-recombination override. `iter_balance()` yields each contiguous cell slice and its two effective coefficient arrays; consume rather than accumulate the batches. It does not allocate full cell-by-stage arrays. It still expects the temperature vector in memory. Original `evaluate` and `evaluate_balance` remain available; the interpolation is unchanged.

M12.4f numerical gates: 14/14 on the supplied actual CHIANTI 11.0.2 ten-element subset (373 matching supplied rate-file hashes and 338 consumed file hashes). The reference is direct fit evaluation with split 48 on 141 nodes over 100–1e9 K; split 24 agrees to 2.14e-14 on rates above 1e-80 cm3/s. Six adaptive DI integrations (including S II, Si IV, Fe XIII, Fe XXVI) and tail/order checks agree within 1e-8. Laguerre 20/40/80/128 maximum relative errors are 0.9482%, 0.4163%, 0.2189%, 0.1477%. The dense independent temperature holdout grid has 2401 nodes (0.0025 dex) over 100–1e8 K, with a separate off-grid split-48 check. The strict interpolation gates are maximum relative error below 1% for reference rates above 1e-80 cm3/s, subfloor absolute rate bound 1.01e-80 cm3/s, maximum per-element fraction L1 below 0.005, and charge residual below 2e-10 for representable states. The tested grid spacings 0.10/0.05/0.02/0.01 dex fail at least one criterion. The 0.005 dex grid passes with maximum rate error 0.28032%, maximum CIE L1 1.162e-4, and stellar/AGN L1 7.022e-5/4.969e-5 (240 off-grid cells per SED, illustrative optically thin states). The 0.01 dex grid fails the strict rate threshold, despite much smaller fraction error. No error tolerance was relaxed to certify that grid.

The extreme cold dark-CIE states exposed a native relative-charge representability limit. The qualifier uses independent log-domain recurrence for all 2401 CIE nodes and checks the native result where the reference and candidate electron fractions per H are at least 1e-280. 57 reference cells are excluded from the native relative check (35 computed zero electron fractions, maximum excluded electron fraction 3.56e-281); this cutoff is conservative and applies only to qualification, never to the rates, densities or solver. No artificial seed/floor is introduced. Native charge neutrality below that numerical limit remains unresolved. Native irradiated equilibrium is checked on all 240 selected points for each of the two SEDs. The maximum relative charge error on the selected 0.005 dex case is below 3.69e-12.

The published `chianti.ioneq` table is a separate physical diagnostic over 1e4–1e8 K. The maximum L1 discrepancy is 0.12917 (Ne); Fe is 0.02356. Numerical quadrature and interpolation accuracy do not imply agreement with advanced/density-dependent ionization models or certify all fit validity ranges. The native solver and accepted M11/M12.3 kernels are unchanged. The production default remains unchanged pending workstation review and remaining M12.4g CX, secondary feedback and physical-model decisions. No independent modern RR/DR supplement has been added.

Run `qualification/rt/qualify_m12_4f.py --chianti-root ./chianti --rate-comparison qualification/private/m12_3/workstation/chianti_rate_comparison.json --sed-dir qualification/private/sed_reference --threads 8 --out m12_4f.json`. Omit `--allow-subset` with the full workstation tree; use it only for the supplied matching ten-element subset. The qualifier records failed coarser-grid candidates, source checksums, timing, physical scope and numerical limits. Local 47 focused tests pass. A label error in the earlier M12.4e no-TR global-PCHIP case was corrected (previously selected local PCHIP); the corrected M12.4e gate suite passes 17/17 without changing the accepted original evidence.

M12.4f final local regression: 773 passed, 28 skipped, 10 existing tarfile deprecation warnings in 36.83 s; no failures. 47 combined M12.4 focused tests and five documentation math tests passed (52 total). The expected workstation count is 801, not yet measured. Rendering of Sphinx/LaTeX and full H–Zn/relativistic physical qualification remain outstanding.

### M12.4g: Coupled charge exchange and primary-electron feedback

Use the accepted M12.4f rate-table configuration. The modern CHIANTI and historical electron-rate providers share the same effective-recombination interface. The new fixed-temperature driver `rt.solve_coupled_equilibrium` adds a self-consistent outer feedback iteration around the existing native solver; no native kernel or M11 CIE algorithm has changed. Its result includes the equilibrium state, recomputed network stationarity and feedback-rate residuals, per-reaction CX event rates, validity masks, and an explicit primary-electron energy ledger. No temperature evolution or attenuation is solved here.

The external historical `CHXDAT.txt` reader implements the Athena++ superwind fit conventions for 204 fit segments and 171 distinct reactions. The four-section segment counts are 86/96/14/8. Fits are evaluated only in their declared log-temperature intervals; shared boundaries choose the later interval. `cx_outside='raise'` and `cx_invalid='raise'` are the strict defaults. The explicit diagnostic choices `'zero'` disable out-of-range or invalid fits separately and return masks, not assertions of physical zero. Two actual fits become negative inside their declared ranges: Mg II ionization by H II below 1569.522 K and Fe IV recombination by H I below 803.900 K. Missing reactions are not inferred. The dataset remains external pending redistribution review.

Every CX event consumes the donor and recipient charge states and creates their adjacent partners, conserving elemental nuclei and total charge. At each equilibrium iteration the effective upward/downward rates use the current partner densities. The native damped CX iteration can fail on stiff cases. Explicit `cx_method='reduced'` selects a SciPy log-ratio root solver for distinct-element networks in which every CX reaction has an H or He partner. It eliminates metal fractions using cut-flux balance with upward Auger jumps, solving at most four nonlinear variables per cell (H/He adjacent log ratios and log electron density). This is a slower diagnostic alternative, not an automatic fallback. Exact neutral/disconnected light-element states are not supported; no artificial ionization or density floor is added. Both paths check independent recomputed stationarity.

Primary electron bands use the same Verner (1995) subshell cross sections as the Auger branching kernels. For shell threshold $I_s$ and electron kinetic band boundaries $K_b$, insert photon boundaries $I_s+K_b$ before grouping the field. The primary kinetic energy is $E-I_s$; each group uses the existing midpoint cross-section approximation and independent photon/energy moments. `PrimaryElectronBands` stores source-independent band/stage/group kernels, and returns per-cell band/stage kinetic power without forming a cell/stage/group tensor. The optional kernel storage guard bounds the two stored arrays, not peak process memory. Use bounded cell batches.

The explicit `HighEnergySecondary` diagnostic uses the existing Shull & van Steenberg (1985, ApJ, 298, 268) high-energy H/He partition only above a selected primary-electron kinetic energy (default 300 eV). This cutoff is a model choice, not a qualified physical threshold. Below it the entire primary power is unresolved. The reference ionization variable is the hydrogen ion fraction; He I yield is suppressed when available neutral helium is below the reference abundance times neutral H density. This availability correction is an approximation, not a published independent cascade solution. No He II or metal secondary channels are inferred. `SecondaryDepositionTable` accepts caller-supplied band-constant H I, He I and heat fractions on an ionization-fraction grid, with provenance, threshold checks and energy conservation. It is not a published-table parser or a validated low-energy cascade model. Furlanetto & Stoever (2010, MNRAS, 404, 1869) provide energy-dependent deposition data; their original archive was not accessible during this implementation. Do not extend the asymptotic fit to all primary power.

Secondary ionization frequencies are derived from the available ionization energy budget divided by target density and ionization energy, and updated with the solved ionic fractions. The independent reaction residual includes both CX partners and all supplied Auger jumps. Convergence requires both stationarity with recomputed secondary frequencies and feedback-rate convergence, not only small changes in iterates. The ledger partitions primary kinetic power into H/He ionization, modeled high-energy heat and unresolved power. Photon absorption power minus primary kinetic power is a separate unresolved binding/relaxation reservoir. No Auger-electron kinetic energy, fluorescence energy, CX thermal energy, net cooling or thermal balance is inferred. `audit_auger_coverage` reports the fraction of absorption affected by the explicit missing-channel single-ionization assumption, single/multiple events and additional electrons; an affected shell is not necessarily a true Auger channel.

```python
from chianti_tools import rt
# table: accepted M12.4f prepared rate table
# sed: an existing rt.SED; temperatures/densities/abundances per cell batch
cx = rt.ChargeExchangeFits('external_atomic/CHXDAT.txt')
data = rt.PhotoCrossSections('atomic')
dep = rt.HighEnergySecondary(minimum_eV=300.)
grid = rt.EnergyGrid.logarithmic(
    1., 1e5, 512,
    thresholds_eV=rt.primary_electron_thresholds(data, table.layout, dep.electron_edges_eV),
)
ap = rt.AugerProbabilities('atomic/auger/table2')
branches = ap.kernels(data, table.layout, grid, missing='single')
bands = rt.PrimaryElectronBands.prepare(data, branches, dep.electron_edges_eV)
field = rt.PointSource(sed).thin_field(positions_pc, grid, include_energy=True)
result = rt.solve_coupled_equilibrium(
    table, temperature_K, hydrogen_density_cm3, abundance_per_H,
    branches, field, charge_exchange=cx, cx_outside='zero', cx_invalid='zero',
    primary_bands=bands, deposition=dep, threads=8,
)
# Explicit diagnostic approximations above; inspect validity and unresolved power.
print(result.stationarity_residual, result.secondary.unresolved_power)
```

See `examples/rt_coupled_equilibrium_example.py` and `qualification/rt/qualify_m12_4g.py`. The qualifier uses the actual historical CHXDAT file and CHIANTI 11.0.2 ten-element rate table, same illustrative abundance vector as previous milestones, dark CIE, Starburst99 and normalized PG 1211+143 irradiation, a hard-filtered field and stiff weak-field diagnostic cases. These are fixed-temperature local tests, not radiation transport or Cloudy/XSTAR physical validation. Large illustrative distances in the weak-field cases merely set dilution factors. The accepted M12.4f workstation evidence (801 regression tests, 14/14 gates, full 2605-file inventory) is preserved unchanged. M12.4g remains a limited physics candidate: the published low-energy cascade, complete Auger energy/branching, independent modern CX replacements, cold and relativistic limits and external physical comparisons remain outstanding.

M12.4g local result: 19/19 numerical gates, actual CHXDAT scalar parity 2.213e-14, 39 principal plasma states and three stiff weak-field cases. Native damped CX failed at the first dark cell and the three weak-field stress cases; the explicit reduced solver passed. Maximum independently recomputed stationarity 8.081e-10, feedback-rate residual 8.527e-10, relative charge 1.346e-15, dense-matrix fraction L1 4.366e-11, primary moment error 4.464e-15, energy closure 1.809e-16. Native/reduced overlap L1 4.293e-12; thread 1/8 fraction L1 zero. Full local regression 787 passed, 28 skipped, 10 warnings (59.20 s), 61 M12.4 focused tests plus five documentation math tests passed. The independent dense solve can yield tiny negative roundoff fractions (minimum -6.36e-14); no negative fractions are used by the production calculation. The stellar SED contributes no primary electron power above 300 eV, hence all its primary power remains unresolved in this model. Hard-filtered four-cell H II fractions increase from 0.003897/0.0006431/0.00003998/0.0007123 to 0.01683/0.002791/0.0003644/0.0007174. No complete secondary-electron physical qualification is claimed. Local provenance uses the supplied matching 373-file subset, 338 consumed files; full inventory to be checked on workstation. Expected workstation regression count 815.

## M12.4h local qualification

Local numerical qualification: 19/19 gates. Actual FS10 data (14 ionization states x 258 electron energies, 10–9937.21 eV), original C sources and CHXDAT are unchanged. The supplied atomic-rate subset is CHIANTI 11.0.2, 373 matching source files; full inventory remains for the workstation. The previously accepted M12.4g workstation evidence is preserved (815 tests and 19/19 gates).

## Numerical model and tests

- Use `atomic/sec/` directly, with Furlanetto & Stoever (2010) original tables and sources. No FS10 directory. Data redistribution permission not yet established; private update only; `.gitignore` and `MANIFEST.in` exclude numerical CX/FS10 data and original C sources from normal public distribution.
- `rt.FS10Deposition` separates diagnostic C compatibility from conservative printed-grid interpolation. The original C program was compiled temporarily with a larger token buffer; original files unchanged. 1003 C comparison points, maximum scaled absolute error 4.0562e-7 (five channels). Historical C vs printed-grid differences reach 0.04521 in this metric; not a physical validation. Actual table nodes recover exactly to numerical precision. 143682 dense energy/ionization-state evaluations satisfy thresholds, positivity and energy-budget tolerances. Tabulated rounded energy fractions and yields are not exactly consistent; conservative normalization and unresolved channels are explicit.
- `rt.FS10PrimaryKernels` uses both radiation moments, constant midpoint subshell cross sections, and piecewise-linear endpoint deposition energies. It reuses the 14 ionization-state channel powers during feedback. H I, He I, He II ionizations, heat, excitation, Ly-alpha subset and unresolved power are tracked. Target correction is suppression-only relative to the reference IGM H/He mixture. Local thermalization below 10.2 eV, unresolved above 9937.21 eV by default, optional terminal-fraction continuation, optional strict x boundary rejection. No Auger kinetic energy, secondary metal ionization, electron transport or net thermal balance.
- Group convergence: base 512/1024/2048/4096 groups become 2875/3387/4411/6459 groups; max primary-power relative errors compared with 4096 base groups are 2.4133e-4/6.8619e-5/6.6871e-6. Max 2048 channel error normalized to total primary power is 5.8461e-6. These apply only to fixed-plasma tests with these spectra and grouped cross sections.
- Eight fixed-T equilibrium states: dark (1), stellar (3), AGN (3), hard-filtered AGN (1). Max stationarity 3.322e-10, feedback 8.165e-10, dense-reference ionic L1 1.651e-11, charge neutrality 5.155e-16, primary moment error 8.420e-15, primary energy closure zero in reported relative metric and absorbed-photon ledger closure 1.722e-16. Five highly ionized states clip x to the upper FS10 boundary. Explicit missing Auger and invalid/outside CX policies remain diagnostic approximations. Hard-filtered case uses reduced solver. H II fraction 0.00389672 without secondaries, 0.01683071 with SVS, 0.01668600 with FS10. Stellar heating is now resolved under the stated model, unlike the 300 eV cutoff model. Full physical validation against Cloudy/XSTAR remains outstanding.
- Standalone `examples/rt_fs10_equilibrium_example.py` ran successfully with actual supplied data. It uses `atomic/cx/CHXDAT.txt` and `atomic/sec` defaults.

## Regression evidence and source freeze

826 unique tests collected; 798 passed, 28 expected dependency/data skips, 10 existing tarfile warnings. Eleven new synthetic tests (72 combined M12.4 tests expected). Single-process runs interrupted by execution limits. The first interrupted run had an `atomic/README.md` frozen checksum mismatch caused by appended directory documentation; the original file was restored byte-for-byte, preserving the original 78-source manifest and two already-approved maintenance changes. No gate was relaxed. Restored run reached approximately 93% without a failure before cutoff. Completed split runs: group1 266 pass/2 skip, group2 229 pass/26 skip, group3 recheck 245 pass (one duplicated setup test already counted in group1), tail 59 pass. Group3 alone initially failed one historical CEL diagnostic because its CHIANTI root depends on earlier `test_readers.py::test_flexible_ion_names_and_default_root`; rerun with that original setup test passed. Unique totals subtract this duplicated setup. No unrelated test source was changed. Expected full workstation count 826. Original serialization error preserved; corrected JSON report complete. Sphinx/LaTeX rendering not rerun.


## M12.4i.1 — KM93 energy metadata

M12.4h accepted workstation evidence: 826 tests, 19/19 numerical gates. Original archive preserved under `qualification/private/m12_4/m12_4h/workstation_final`. M12.4i.1 metadata reader adds no physical deposition or branching changes. All 1090 table2 rows compared to independent fixed-width extraction, seven gates passed, including frozen-source check (76 identical, two already approved maintenance). Eight new tests; 80 combined M12.4 tests pass. 37 negative epsilon records and 29 negative equation (7) corrected energies retained as diagnostic values, not used as physical coefficients. Original table2 unchanged; private CDS ReadMe and table3 staged for i.2.
Full native C++ and Fortran builds succeeded locally. Single-process full regression interrupted by execution limit at approximately 35% without a reported failure; no full-regression pass claimed. Expected workstation collection 834 tests (826+8). Markdown and Sphinx guide sources synchronized, Sphinx API reference regenerated; HTML/LaTeX rendering not run.

## M12.4i.2
M12.4i.1 accepted: 834 workstation passes, 7/7 gates. M12.4i.2: 9/9 actual-data gates, 95 focused tests including 15 new cases. Exact fixed-width parity, 1440 vacancies; 1055 shared, 385 table3-only, 35 table2-only. No changes to native solver or energy deposition. Native builds passed. Workstation full regression pending.
Full local regression interrupted after approximately 38% without reported failures (four skips observed); not a complete pass. Expected workstation count 849 (834+15). Documentation sources and API reference updated; rendering not tested.

## M12.4i.3 — ionic potential and known fluorescence energy kernels
M12.4i.2 workstation accepted (849 passes in 21.57 s, 9/9 gates; original returned archive retained). M12.4i.3 adds source-independent relaxation energy kernels on the same accepted V95/Auger branches, explicit partial fluorescence and missing-branch/event masks, and CHIANTI ground-state ionization potentials. No Auger energy prescription or modification to the coupled solver. The new actual-data qualifier passes 13/13 gates; all 465 ionization potentials, 397 active mappings in the ten priority elements and 2218 active mappings across H–Zn (495 packed stages) are independently checked. Full H–Zn kernel coverage is not full equilibrium qualification. The maximum relative kernel error is 2.354e-13, potential conversion 3.331e-16, absolute metadata error 2.274e-12 eV, volume contraction 1.999e-15 and photon-energy moment identity 1.333e-15. Thread 1/8 results are exactly equal. The active missing Auger/fluorescence/intersection/union counts are 225/161/153/233 for the priority layout and 1098/748/713/1133 for H–Zn. Negative signed remainder for 10 priority and 69 H–Zn complete mapping components; most negative -37.7421 and -61.7903 eV respectively. Fe I K: Verner threshold 7124 eV; ionic potential 284.030003 eV, known fluorescence 2252.43645 eV, signed pre-Auger remaining 4587.533547 eV. Original KM93 4661.6 eV exceeds the remainder by 74.066453 eV; do not assign this or the residual to heat.
Thirteen new regression cases; 108 combined M12.4 tests and five documentation-math cases pass. Standalone example executes with supplied neutral plasma and actual AGN SED. Full single-process regression interrupted after 661 reported results (633 passed/28 skipped, no reported failures). Remaining collection IDs 662–762 and 763–862 passed in separate runs (102 and 101 passes including one repeated reader setup in each). All 862 unique collected cases therefore have recorded outcomes: 834 passes, 28 skips, no reported failures. This is split-regression evidence, not one uninterrupted run. Expected workstation count 862 (849+13). No native source changes or rebuild required. Markdown/Sphinx/LaTeX guide sources synchronized; API reference regenerated, rendering not rerun. Private update retains original atomic data and accepted evidence; redistribution restrictions unchanged.

M12.4i.3 accepted: 862 tests, 21.68 s, 13/13 gates. M12.4i.4 local: 120 focused tests, 11/11 actual-data gates. Strict mixed-source budget rejection; partial accepted Auger kinetic power only; no FS10 coupling.


## M12.4i.5 — mean-energy Auger deposition

M12.4i.4 workstation accepted: 874 tests in 21.71 s, 120 focused tests in 1.49 s, 11/11 gates. Returned evidence retained verbatim. M12.4i.5 local: 16/16 actual-data gates; 128 focused tests in 7.08 s; five documentation-math tests passed; complete single-process regression 854 passed, 28 skipped, 10 existing tarfile warnings in 63.18 s. Expected workstation count 882 (874+8). Standalone AGN example completed. Documentation rendering not rerun. Initial actual-data run interrupted without a report; subsequent full run completed.

## Model and API

`FS10AugerKernels.prepare(data, kinetic, deposition)` requires the same relaxation branches and FS10 photon threshold grid. Per accepted original fine-structure vacancy with positive kinetic energy, evaluate the FS10 deposited energy at mean electron energy E_A/N_A, multiply by expected multiplicity N_A and the original statistical cross-section weight. The 14 FS10 ionization nodes are reused in nonlinear feedback. Rejected components remain unresolved; no clipping, fallback or atomic data changes. No individual cascade spectrum, relativistic correction or new net thermal balance. Combined source powers are used in the same H/He availability correction. `result.secondary` is combined; `result.auger_deposition` exposes separate primary and Auger final-state partitions, rejected event/binding budgets and the signed relaxation remainder. Legacy `unresolved_shell_binding_power` excludes accepted Auger kinetic energy but still contains ionic potential and known fluorescence energy; do not treat it as available heat. No native source or default changes. The memory guard accounts for three prepared arrays (not total RSS).

## Numerical results

Actual ten-element subset 373 rate files, no mismatches; full workstation inventory remains to be checked. 2048 base groups become 4120 groups with FS10/subshell/hard-filter edges. All three prescriptions compared for four supplied-state fields. Independent V95 cross-section contractions agree to 1.35234e-15 field-scaled error, energy partitions close to 9.00156e-16 and separate/combined deposition agrees to 8.50570e-16. The independent channel reference reuses the previously qualified FS10 node interpolation; it is not an independent physical cascade. Four self-consistent fixed-T cases use energy_balance/partial, missing=single and explicit invalid/outside-zero CX policies. Maximum stationarity 2.32637e-10, feedback error 8.69253e-10, independent dense matrix L1 6.92627e-12, charge error 5.15403e-16 and photon-ledger closure 7.72156e-16. Hard 300 K case: HII rises from 0.01668600153 (primary only) to 0.01946590638 (combined), max element L1 0.08092896. Accepted Auger power 4.70795e-22 erg cm^-3 s^-1, primary 1.04021e-21, Auger heat 2.16089e-22, primary heat 4.37122e-22. Stellar Auger power negligible for the specific tested highly ionized cell. Standalone three-cell AGN example retains negative signed residuals; these are not physical heat. Actual spectrum, ionized-state coverage, rejection masks and FS10 mixture/boundary assumptions limit interpretation.


## M12.4i.5 workstation acceptance

882 passed in 23.71 s (zero skipped/failed), 128 focused tests in 3.46 s, 16/16 gates. Complete 2605-file CHIANTI 11.0.2 inventory matches, no source mismatch. The earlier qualification failure was an empty `--rate-comparison` argument (`Path('')` resolved to `.`), fixed on workstation by setting `REF` and `SED`. No physics change. Raw returned evidence and archive are preserved in `qualification/private/m12_4/m12_4i5/workstation_final/`. Workstation maximum kernel discrepancy 1.1832916849e-15, partition error 5.7110713852e-16, split additivity 5.1034182408e-16. Hard 300 K HII primary-only 0.01668600152993, combined 0.01946590638048; maximum stationarity 2.3263711352e-10, feedback 8.6925209087e-10, dense L1 6.9262803568e-12. These are accepted numerical mean-energy FS10 results, not full physical cascade or thermal-equilibrium validation.

## M12.4i.6 — Intrinsic fluorescence-line emissivities (local candidate)

`FluorescenceLineKernels.prepare(data, fluorescence, layout, grid, missing='partial')` retains original KM93 line records and one group cross section per known original vacancy. The source-independent V95 grouping and statistical weights match the relaxation ledger. `check_relaxation` validates layout, grid, source hashes, missing-shell coverage and stage-resolved aggregate power. `volume_rates` accepts any compatible supplied or solved local state and returns cell-by-record photon/energy emissivities, absorption events and missing fluorescence events. `bin_spectrum` preserves both moments and reports below/above losses. The native library is unchanged; no actual line transfer or net heat is solved. The guard limits array storage, not total RSS. No new external atomic inputs or public package are needed.

Local restricted `--atomic-only`: 15/15 gates, independent original KM93/V95 raw extraction, 112 priority stages/226 known vacancies/1496 lines/161 missing components; 495 H–Zn stages/1440 vacancies/11732 lines/748 missing components. Maximum kernel relative error 2.354e-13, line relative error 5.218e-15; exact 1/8-thread, single-cell batch and photon-only/energy-moment parity. On supplied AGN and hard-filtered states the 2048-base-group known-power maximum discrepancy is 7.629e-6 and individual photon line discrepancy is 1.819e-5 relative to 4096 base groups. Final local full regression 865 passed/28 skipped in 27.07 s; 139 focused passed in 5.13 s. LaTeX guide compiled; Sphinx API reference regenerated, HTML not rendered. Eleven new tests; expected full workstation 893, focused 139. The restricted local mode does not check the full raw CHIANTI database, actual CHIANTI ionic-potential ledger or coupled equilibrium fields; the full qualifier requires those inputs and has 22 gates. Regression and detailed report retained in the private M12.4i.6 local directory.

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
SED="$PWD/qualification/private/sed_reference"
python examples/rt_fluorescence_lines_example.py --state equilibrium \
  --chianti-root ./chianti --sed "$SED/pg1211_spectrum.dat" \
  --prescription energy_balance --threads 8 --out-prefix fluorescence_equilibrium
python qualification/rt/qualify_m12_4i6.py --chianti-root ./chianti \
  --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_4i6.json
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

No native recompilation is required for this additive update. M12.4i.7–8 remain pending; no final v0.6.3 scientific freeze or public release.

## M12.4i.7 — integrated fixed-temperature equilibrium qualification

M12.4i.6 is workstation-accepted (893 tests, 22/22 gates). The additive private qualifier `qualification/rt/qualify_m12_4i7.py` uses the same ten-element modern CHIANTI table (100–1e8 K, 1201 nodes, full/local PCHIP/strict negative/prefer total/split-24), V95 branches, KM93 energy-balance/partial prescription, FS10 deposition and explicit CX zero policies as the accepted implementation. It checks 41 dark no-CX CIE states against the adjacent log recurrence and 13 coupled dark, stellar, AGN and hard-filtered states. It recomputes dense per-element balance, contracts raw V95 absorbed energy and raw Table3 lines, checks branch-event and complete energy budgets, replays the accepted four reference states, compares native/reduced CX, and tests single-cell/batch and thread parity. A factor-ten increase in density and both radiation moments must leave fractions unchanged and scale volumetric modeled heat by 100, within declared numerical tolerances. A 4096-base-group coupled reference checks the 2048-group candidate in representative stellar, AGN and hard fields. These are numerical model checks, not independent atomic physics.

The photon-energy ledger contains the separately partitioned primary/Auger kinetic energy, ionic potential, known fluorescence and **signed** relaxation remainder. Missing coverage and rejected components remain unresolved; the remainder is not net heat. Dark CIE without CX is distinct from dark coupled equilibrium with CX. No new solver API, atomic data, native code, default changes, thermal balance or transfer.

```bash
export PYTHONPATH="$PWD/src"
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
SED="$PWD/qualification/private/sed_reference"
python qualification/rt/qualify_m12_4i7.py --chianti-root ./chianti \
    --rate-comparison "$REF" --sed-dir "$SED" --threads 8 \
    --out m12_4i7.json
```

The full qualifier requires the original database and accepted private M12.4i.6 evidence. It reports 25 gates, including explicit not-run diagnostics on errors; no local subset is labeled full acceptance. M12.4i.7 is workstation-accepted: 897 passed (25.50 s), 143 focused (5.23 s), 25/25 gates (110.02 s). M12.4i.8 freezes the reconstructed private numerical source baseline with the same runtime, atomic data and defaults; public release qualification is separate. See `qualification/rt/M12_SCIENCE_FREEZE.md` and `qualification/rt/M12_QUALIFIED_PROFILE.json`. Cloudy/XSTAR physical validation and M12.5 thermal balance remain future work.


## M12.4i.8 — Scoped numerical freeze (v0.6.3)

M12.4i.7 is workstation-accepted: 897 passed (25.50 s), 143 focused (5.23 s), 25/25 gates (110.02 s). M12.4i.8 freezes the reconstructed private numerical source baseline with the same runtime, atomic data and defaults; public release qualification is separate. See `qualification/rt/M12_SCIENCE_FREEZE.md` and `qualification/rt/M12_QUALIFIED_PROFILE.json`.

The modern `rt.ChiantiElectronRates` provider is recommended **explicitly** for new RT equilibrium calculations. Existing public signatures and defaults are unchanged; the legacy provider and signed-reference fits remain available for historical comparison. The machine-readable profile is available in the source tree, not a new installed runtime API.

```python
import numpy as np
from chianti_tools import rt

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
provider = rt.ChiantiElectronRates("./chianti")
table = provider.prepare_table(
    layout, np.geomspace(100., 1.e8, 1201),
    fit_policy="full", di_interpolation="local_pchip",
    di_negative="error", recombination="prefer_total",
    quadrature="split", ngl=24, temperature_scope="nonrelativistic",
)
```

Use the original local radiation moments and 2048 base photon groups with the V95 and FS10 thresholds inserted; the qualification grid includes a 1 keV hard-filter boundary (4120 groups total). Use the documented `single`, `partial`, `energy_balance/partial`, `zero` CX and bounded FS10 policies only when explicitly accepting their limitations. Native/reduced CX is explicitly selected. The accepted outputs are stationary charge fractions, charge-neutral electron density, modeled electron heating and partial intrinsic fluorescence. Ionic potential, fluorescence, unresolved electron energy and the signed relaxation remainder are distinct from thermal heating. This is not a net cooling or thermal solution. The 100–1e8 K table is an engineering range, not universal atomic validity; full coupled tests cover the 13 stated cells and 41 pure CIE states.

To verify the private baseline, run `python qualification/rt/verify_m12_freeze.py` from the source tree. The full scientific qualification is archived; rerun `qualify_m12_4i7.py` with the external CHIANTI database and SEDs for a fresh workstation check. No new public release is implied. M12.5/v0.6.4 will add ion-by-ion cooling and thermal balance without overwriting this frozen baseline.
