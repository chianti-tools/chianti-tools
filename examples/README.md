# chianti-tools examples

Most examples use the saved/default `datapath` roots.  Any `ct.set_root(...)` or
`rc.set_rc_root(...)` lines are commented so examples do not overwrite saved data
paths.  Set `CHIANTI_TOOLS_NO_PROMPT=1` to suppress interactive data-download
prompts in scripts and tests.

## Basic CEL examples

```bash
python examples/download_data.py
python examples/roots_and_available_data.py
python examples/read_o3.py
python examples/atomneb_compatible_omij.py
python examples/cel_wavelengths.py
```

These examples show data download/root discovery, reading CHIANTI level/A-value/collision files, AtomNeb-compatible collision layout, and CEL wavelength/energy lookup with `ct.get_wavelengths()` and `ct.get_energies()`.

## Recombination-line examples

```bash
python examples/simple_recombination.py
python examples/equib_like_recombination.py
python examples/vectorized_recombination.py
python examples/generic_recombination_dispatch.py
python examples/h_i_recombination.py
python examples/h_i_series_recombination.py
python examples/he_i_wavelength_linenum.py
python examples/he_wavelength_sources.py
```

These examples demonstrate H I, He I, He II, and heavy-element RL emissivities and abundances, vectorized wavelength calls, generic `rc.calc_emiss_rl(...)` / `rc.calc_abund_rl(...)` dispatchers, and RL wavelength/energy helpers.

## Diagnostics and abundance workflows

```bash
python examples/diagnostics_o3.py
python examples/equib_like_diagnostics.py
python examples/temperature_density_abundance_examples.py
python examples/auroral_recombination_temperature_corrections.py
python examples/builtin_diagnostics.py
python examples/diagnostic_monte_carlo.py
python examples/benchmark_diagnostic_monte_carlo.py
python examples/benchmark_cross_temden_monte_carlo.py
python examples/benchmark_diagnostic_solvers.py
python examples/benchmark_population_solvers.py
python examples/benchmark_abundance_solvers.py
python examples/cel_abundance_monte_carlo.py
python examples/orl_abundance_monte_carlo.py
python examples/pb6_mcmc_orl_ionic_abundances.py /path/to/table4.dat /path/to/table12.dat /path/to/table6.dat /path/to/table8.dat
python examples/pb6_mcmc_abundance_analysis.py /path/to/table4.dat /path/to/table6.dat /path/to/table11.dat /path/to/table12.dat /path/to/table13.dat /path/to/table6.dat /path/to/table8.dat The combined script also infers CEL N2+ from N+ with N2+/N+ = O2+/O+ for the PB 6 adf(N^2+) comparison, and reports KB94-style adf(O) and adf(N) when table13.dat is supplied.

python examples/pb6_mcmc_abundance_analysis_dm14.py /path/to/table4.dat /path/to/table6.dat /path/to/table11.dat /path/to/table12.dat /path/to/table13.dat /path/to/table6.dat /path/to/table8.dat The DMS14 combined script keeps the same CEL+RL sample inputs but propagates totals and ratios with `scheme="DMS14"`.

python examples/pb6_mcmc_abundance_classic_dms14.py /path/to/table4.dat /path/to/table6.dat /path/to/table11.dat /path/to/table12.dat /path/to/table13.dat /path/to/table6.dat /path/to/table8.dat --header The table-style script prints pipe-separated rows similar to Danehkar (2021) `table13.dat`, including both classical (`KB94`, `WL07`, `L00`) and `DMS14` ICF rows.
python examples/table13_mcmc_abundance_classic_dms14_all_objects.py /path/to/table4.dat /path/to/table6.dat /path/to/table11.dat /path/to/table12.dat /path/to/table13.dat /path/to/table6.dat /path/to/table8.dat --out table13_classic_dms14_mcmc.txt The all-objects table13 wrapper repeats the same classic+DMS14 table-style MCMC workflow for every unique object listed in `table13.dat` and saves the combined rows to a text file.
python examples/pb6_mcmc_cel_ionic_abundances.py /path/to/table4.dat /path/to/table11.dat /path/to/table6.dat --pop-solver cpp_fast
python examples/pb6_mcmc_cel_ionic_abundances_dms14.py /path/to/table4.dat /path/to/table11.dat /path/to/table6.dat --pop-solver cpp_fast
```

`temperature_density_abundance_examples.py` is the main compact workflow.  It shows wavelength-ratio diagnostics, CEL emissivity and abundance calculations, transition matching, emissivity grids, ratio grids, and cross Te--ne diagnostics.

`benchmark_diagnostic_solvers.py` compares the historical grid diagnostic solver with the faster pyEQUIB-style `diag_solver="equib"` search.

`benchmark_population_solvers.py` compares the NumPy CEL backend with the optional C++/Fortran shared-library backends when `libctcel.so` and/or `libctcel_f90.so` have been built.

`benchmark_abundance_solvers.py` compares the scalar CEL abundance path for `pop_solver="numpy"`, `pop_solver="cpp"`, and `pop_solver="f90"`. It is intended to validate the first-stage compiled abundance backends before dedicated compiled abundance-Monte-Carlo loops are added.

```bash
python examples/benchmark_abundance_monte_carlo_solvers.py --nsample 1000
```

`benchmark_abundance_monte_carlo_solvers.py` extends the scalar abundance benchmark to `error_method="mc"` and compares `pop_solver="numpy"`, `"cpp"`, `"f90"`, `"cpp_fast"`, and `"f90_fast"`.  It times the scalar-backend-in-a-Python-loop modes and the dedicated compiled abundance-Monte-Carlo loop modes (`ct_solve_abundance_mc` and `ct_f90_solve_abundance_mc`).  With `keep_samples=False`, the C++ fast backend uses the summary-only `ct_solve_abundance_mc_summary` path to reduce Python overhead.

`diagnostic_monte_carlo.py` demonstrates line-flux-level Monte Carlo uncertainty propagation for Te and Ne diagnostics.

`benchmark_diagnostic_monte_carlo.py` compares single Te/Ne Monte Carlo diagnostics with `diag_solver="equib"`, `diag_solver="cpp_fast"`, and `diag_solver="f90_fast"` where the optional shared libraries are available. `benchmark_cross_temden_monte_carlo.py` does the same for coupled cross Te--ne diagnostics.
For deterministic single diagnostics, `diag_solver="equib"` is usually sufficient. For Monte Carlo uncertainty propagation, `diag_solver="cpp_fast"` is recommended and is the default MC solver when no diagnostic solver is specified. The general MC defaults are `sample_distribution="normal"` and `ci=68`; use `sample_distribution="uniform"` and `ci=90` when you need flat line-flux sampling and 90% intervals. The Fortran90 backend is retained as an independent compiled validation backend.

`pb6_mcmc_physical_conditions.py` is a real-data benchmark for PB 6 from Danehkar (2021, ApJS, 257, 58). It reads `table4.dat`, perturbs individual dereddened line intensities, solves [N II], [O III], [S II], [Ar IV], and [Cl III] diagnostics with Monte Carlo uncertainty propagation, and compares the median and asymmetric errors with the published `table6.dat` values. Use `--nsample 1000` for quick tests and `--nsample 10000` for final validation. The package-wide defaults are normal sampling and 68% intervals; use `--sample-distribution uniform --ci 90` to mimic the paper convention. The required `table4.dat` and `table6.dat` files are not included in the package; they can be downloaded from the CDS/VizieR data record at `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`.
`cel_abundance_monte_carlo.py` demonstrates the public CEL abundance MC API with synthetic Te/ne uncertainty distributions.

`orl_abundance_monte_carlo.py` is the analogous synthetic ORL abundance MC example. It samples Te, ne, Hβ, and recombination-line intensities, then propagates them through `rc.calc_abund_rl(...)` for He+, He++, C++, C3+, N2+, N3+, and O++. O II SSB17 and N II FSL13 are the default modern optical sources, with alternatives selectable from `rc.available_rl_sources(...)`.


`pb6_mcmc_orl_ionic_abundances.py` is the PB 6 real-data ORL ionic-abundance benchmark. It reads Danehkar (2021, ApJS, 257, 58) `table4.dat` intensities and compares line-by-line ORL abundances with `table12.dat`. The default `--condition-mode table10` uses the paper-style PB 6 ORL assumptions, Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3, for both He and heavy-element recombination lines. Use `--condition-mode table7-table8` to test the table7/table8 ORL diagnostic Te/ne values. It remains separate from the CEL benchmark. `pb6_mcmc_abundance_analysis.py` combines the retained CEL and RL samples to compute ADFs, classical ICF total abundances, and abundance ratios, and compare supported derived quantities with Danehkar (2021) table13.dat when supplied. `pb6_mcmc_abundance_analysis_dm14.py` is the DMS14 variant of this combined workflow; it uses the same representative CEL/RL ionic-abundance samples but calls `icf.calc_total_abundances_mc(..., scheme="DMS14")` for the elemental totals and ratios, and maps comparable outputs to DMS14 table13 rows where available. `pb6_mcmc_abundance_classic_dms14.py` prints a table13-style pipe-separated abundance table with both classical and DMS14 rows in one output. In the table13-style scripts, Te/ne are fixed at table6/table7/table8 central values by default, matching the flux-error-only ionic-abundance uncertainty convention; use `--propagate-te-ne-errors` to opt into Te/ne uncertainty propagation. `table13_mcmc_abundance_classic_dms14_all_objects.py` reads all unique objects from `table13.dat`, repeats the same table-style workflow for each object, and writes the combined pipe-separated rows to `--out` for whole-sample comparisons.

`pb6_mcmc_cel_ionic_abundances.py` extends the PB 6 real-data workflow to ionic abundances. It reads Danehkar (2021, ApJS, 257, 58) `table4.dat`, uses fixed table6 central Te/ne values by default so ionic-abundance MC uncertainties come from line-flux errors only, and compares the results with published `table11.dat` CEL ionic abundances. Use `--propagate-te-ne-errors` to reconstruct CEL physical-condition MC samples from table4 and propagate those Te/ne samples into the ionic abundances. Use `--sample-distribution uniform --ci 90` for the closest paper-style uncertainty convention. Use `--diag-solver` for optional Te/ne diagnostic MC and `--pop-solver` for the CEL abundance/emissivity MC backend; `--pop-solver cpp_fast` selects the compiled abundance MC loop when available. The required `table4.dat`, `table6.dat`, and `table11.dat` files are not included in the package and should be downloaded from the CDS/VizieR data record.

`pb6_mcmc_cel_ionic_abundances_dms14.py` is the DMS14 ICF version of the PB 6 CEL ionic-abundance workflow. It keeps the same CEL ionic-abundance MC calculation, then combines representative line-by-line ionic-abundance samples and propagates them with `icf.calc_total_abundances_mc(..., scheme="DMS14")`. The DMS14 ICF stage is algebraic sample propagation and does not run another CEL population solver.


`builtin_diagnostics.py` demonstrates named diagnostics and common CEL line-list helpers such as `ct.list_diagnostics()`, `ct.get_diagnostic(...)`, `ct.list_lines(...)`, and `ct.get_line(...)`.

## Extinction and ICF workflows

```bash
python examples/reddening_extinction.py
python examples/extinction_law_values.py
python examples/ic4997_mcmc_balmer_extinction.py tablea1.dat table3.dat --nsample 10000 --ci 90
python examples/ic4997_iterative_balmer_extinction.py tablea1.dat --nsample 10000 --ci 90
python examples/ic4997_iterative_balmer_extinction.py tablea1.dat \
    --nsample 10000 --ci 90 \
    --temp-recombination-correction liu2000 \
    --recombination-temperature 7400 \
    --recombination-abundance 9.938e-5
python examples/pn_icf_abundance_workflow.py
python examples/pn_icf_abundance_workflow_dms14.py
```

`reddening_extinction.py` shows Balmer-decrement extinction, radio--Hβ extinction, relative line-intensity dereddening, absolute-flux dereddening, the `law=` alias for `ext.redlaw(...)`, and SH95 H I emissivity-based Balmer ratios. `ic4997_mcmc_balmer_extinction.py` benchmarks the multi-Balmer `c(Hbeta)` workflow against the IC 4997 table3.dat extinctions of Danehkar & Parthasarathy (2022, MNRAS, 514, 1217), using tablea1.dat observed Balmer fluxes and SH95 H I Case-B predictions. Download the data from `https://doi.org/10.26093/cds/vizier.75141217` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/514/1217`. `extinction_law_values.py` prints numerical `f(lambda)` and `X(lambda)` values for common nebular wavelengths and selected extinction laws.

`pn_icf_abundance_workflow.py` starts from example ionic abundances and applies the classical ICF helpers in `chianti_tools.icf`, including total He, O, N, Ne, S, Ar, Cl, and C abundances plus ADF helpers. `pn_icf_abundance_workflow_dms14.py` uses the same style of ionic-abundance input but selects `scheme="DMS14"`, prints the DMS14 ionization variables `omega` and `upsilon`, reports DMS14 validity warnings, and demonstrates `calc_total_abundances(..., scheme="DMS14")`.

`adf_icf_monte_carlo.py` demonstrates the MC version of the same post-processing stage. It starts from synthetic CEL/RL `DiagnosticResult` sample arrays and propagates them with NumPy into ADFs, ICFs, abundance ratios, and total elemental abundances. No C++ or Fortran backend is used for this algebraic stage.


## Observational line-table examples

```bash
python examples/observational_line_table.py /path/to/table4.dat --name "PB 6"
```

`observational_line_table.py` demonstrates the first real observation-table workflow: reading a CDS/VizieR `table4.dat` emission-line list, selecting one object, printing normalized line metadata, and computing [O III] and [S II] ratios from dereddened intensities.

## Plotting examples

```bash
python examples/diagnostic_grid_plot.py
python examples/extinction_law_plot.py
python examples/o_cie_ion_fractions_plot.py
python examples/o_pie_ion_fractions_plot.py
```

`diagnostic_grid_plot.py` uses `ct.calc_ratio_grid()` to make diagnostic diagrams for `[O III] 4363/(5007+4959)` and `[S II] 6731/6716`.  It writes:

```text
diagnostic_grid_plot.png
diagnostic_grid_overlay.png
```


`o_cie_ion_fractions_plot.py` plots all oxygen CIE ion fractions versus electron temperature for both `method="chianti"` and `method="fit"`.

`o_pie_ion_fractions_plot.py` plots all oxygen one-zone PIE ion fractions in a two-panel figure: the top panel varies `log U` from -6 to 4 at fixed `te=10000 K`, `ne=1000 cm^-3`, and `teff=100000 K`, while the bottom panel varies `Teff` from 30000 to 300000 K at fixed `logU=-3`. It writes `oxygen_pie_ion_fractions.png` and `oxygen_pie_ion_fractions.eps` by default.

Install plotting dependencies with `pip install matplotlib` or `pip install chianti-tools[plot]`.

## External benchmark examples

These examples require optional third-party packages or bundled validation files.  Detailed interpretation is in `docs/validation_report.md`.

```bash
# ChiantiPy: requires a full, uncleaned CHIANTI database.
export XUVTOP=/path/to/full/CHIANTI_11.0.2_database
python examples/benchmark_chiantipy.py

# PyNeb: requires PyNeb and XUVTOP.
export XUVTOP=/path/to/CHIANTI_database
python examples/benchmark_pyneb.py

# pyEQUIB/AtomNeb.
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb

# AtomNeb-py O II/N II recombination-line readers.
python examples/benchmark_atomneb_oii_nii.py --base-dir /path/to/AtomNeb-py/atomneb

# AtomNeb-py/proEQUIB O II/N II ORL abundance calculations.
python examples/benchmark_atomneb_oii_nii_orl_abundances.py --base-dir /path/to/AtomNeb-py/atomneb

# AtomDB/APEC.
export ATOMDB=/path/to/atomdb
python examples/benchmark_atomdb.py

# XSTAR and Cloudy use bundled CSV validation files.
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

Additional helper demonstration:

```bash
python examples/xray_helpers.py
```

`xray_helpers.py` demonstrates the `chianti_tools.xray` helper functions without requiring PyAtomDB.

`extinction_law_plot.py` plots several available extinction laws in the form `X(lambda) = A(lambda) / E(B-V)` using `chianti_tools.ext.redlaw_x(...)`, and writes `extinction_law_plot.png`.

For extinction examples, the public law names are `GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, and `LMC`. `GAL`, `GAL2`, `CCM`, `JBK`, and `FM` follow the pyEQUIB-style interface, while `SMC` and `LMC` are smooth SMC/LMC-style curves for practical plotting. Duplicate `IRAF_*` aliases are intentionally not part of the public law list.


In v0.2.05, coupled cross Te--ne Monte Carlo diagnostics use compiled backend loops when `diag_solver="cpp"`, `diag_solver="cpp_fast"`, `diag_solver="f90"`, or `diag_solver="f90_fast"` is selected.  The C++ symbol is `ct_solve_cross_temden_mc`; the Fortran90 symbol is `ct_f90_solve_cross_temden_mc`.  The pure-Python `diag_solver="equib"` path remains the reference/debug implementation.

## Optional O II recombination-line data

The full Storey et al. (2017) O II recombination-line table `OIIlines_ABC` is large and is not included in the package or downloaded by `download_rc()`.  Download it explicitly before using future SSB17 O II ORL workflows:

```python
import chianti_tools as ct
ct.download_rc_oii()
```

The file is downloaded from `https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC` and placed in `rc_data/rc_o_iii_SSB17/OIIlines_ABC` by default.

### O II and N II optical recombination-line sources

``chianti-tools`` can use the larger AtomNeb/rc2atomneb recombination-line data families for O II and N II optical recombination-line work.  The O II Storey, Sochi & Bastin (2017) data are optional because the full CDS ``OIIlines_ABC`` file is large; download it explicitly with:

```python
import chianti_tools as ct
ct.download_rc_oii()
```

Then select the source explicitly when computing ORL emissivities or abundances:

```python
from chianti_tools import rc

abund_o2_orl = rc.calc_abund_o_ii_rl(
    temperature=10000.0,
    density=5000.0,
    wavelength=4649.13,
    line_flux=1.20,
    o_ii_source="SSB17",
)

abund_n2_orl = rc.calc_abund_n_ii_rl(
    temperature=10000.0,
    density=5000.0,
    wavelength=5679.56,
    line_flux=0.35,
    n_ii_source="FSL13",
)
```

By default, the SSB17 O II implementation reads the compact ``rc_o_iii_SSB17/OIIlines_ABC_ORL_b`` Case-B optical cache for speed.  This cache is built from the full ``OIIlines_ABC`` table by ``download_rc_oii()`` or ``build_o_ii_ssb17_orl_b_cache()``.  Use ``o_ii_source="SSB17_full"`` to force the full table.  The interpolation follows the AtomNeb/proEQUIB temperature/density-grid workflow.  The FSL13 N II implementation reads ``rc_n_iii_FSL13/table3.dat``--``table6.dat`` directly.


### CEL abundance Monte Carlo

```bash
python examples/cel_abundance_monte_carlo.py
```

This example propagates line-intensity, H-beta, temperature, and density uncertainties into a CEL ionic abundance using `ct.calc_abundance(..., error_method="mc")`.

The scalar CEL abundance path also accepts `pop_solver="cpp"` or `pop_solver="f90"` for testing the first-stage compiled abundance backends. For abundance MC, keep backend selection under `pop_solver` rather than `diag_solver`: `pop_solver="cpp_fast"` and `pop_solver="f90_fast"` select the dedicated compiled MC-loop backends, matching the diagnostic solver naming style.


### General ORL ionic-abundance dispatch and source selection

The generic recombination-line dispatcher accepts both spectroscopic line labels and ionic-abundance labels.  For heavy-element ORLs, the label names the recombining ion abundance: `O++` is measured from O II lines, `N2+` from N II lines, `C++` from C II lines, `C3+` from C III lines, and `N3+` from N III lines.  Helium aliases are also supported: `He+` uses He I lines and `He++` uses He II lines.

```python
from chianti_tools import rc

he1 = rc.calc_abund_rl("He+", 10000.0, 5000.0, 4471.50, line_flux=2.10)
he2 = rc.calc_abund_rl("He++", 10000.0, 5000.0, 4686.0, line_flux=0.40)
c2  = rc.calc_abund_rl("C++", 10000.0, 5000.0, 6151.43, line_flux=0.028)
c3  = rc.calc_abund_rl("C3+", 10000.0, 5000.0, 4647.42, line_flux=0.030)
n3  = rc.calc_abund_rl("N3+", 10000.0, 5000.0, 4640.64, line_flux=0.040)
o2  = rc.calc_abund_rl("O++", 10000.0, 5000.0, 4649.13, line_flux=1.20)
n2  = rc.calc_abund_rl("N2+", 10000.0, 5000.0, 5679.56, line_flux=0.35)
```

The default heavy-element ORL sources are chosen for the best current optical workflow: O II uses Storey, Sochi & Bastin (2017; `SSB17`) and N II uses Fang, Storey & Liu (2013; `FSL13`).  Older AtomNeb/pyEQUIB-style collection data remain available explicitly:

```python
o2_old = rc.calc_abund_rl("O++", 10000.0, 5000.0, 4613.68, line_flux=0.009, source="collection")
n2_old = rc.calc_abund_rl("N2+", 10000.0, 5000.0, 4442.02, line_flux=0.010, source="collection")
```

To inspect supported sources, use:

```python
rc.available_rl_sources("O++")
rc.available_rl_sources("N2+")
rc.available_rl_sources()
```

### AtomNeb-compatible N II/O II ORL readers

For direct comparisons with AtomNeb-py, `chianti-tools` provides `examples/benchmark_atomneb_oii_nii.py`.  Run it with the AtomNeb-py directory that contains `atomic-data-rc`, or set `ATOMNEB_BASE_DIR`, `ATOMNEB_PY_BASE_DIR`, or `PYEQUIB_ATOMNEB_BASE_DIR`:

```bash
python examples/benchmark_atomneb_oii_nii.py --base-dir /path/to/AtomNeb-py/atomneb
# or
ATOMNEB_BASE_DIR=/path/to/AtomNeb-py/atomneb python examples/benchmark_atomneb_oii_nii.py
```

The default benchmark checks the O II SSB17 Case-B optical reader over 5320--5330 Å and the N II FSL13 reader over 4400--7100 Å, comparing selected-line counts and wavelength ordering against AtomNeb-py FITS products.

For abundance-level validation, run `examples/benchmark_atomneb_oii_nii_orl_abundances.py`.  It reads the AtomNeb-py O II SSB17 and N II FSL13 FITS files, evaluates the embedded proEQUIB-compatible `recomb_o_ii_new` and `recomb_n_ii_new` helper equations, and compares those reference abundances with `rc.calc_abund_o_ii_rl(..., o_ii_source="SSB17")` and `rc.calc_abund_n_ii_rl(..., n_ii_source="FSL13")`:

```bash
python examples/benchmark_atomneb_oii_nii_orl_abundances.py --base-dir /path/to/AtomNeb-py/atomneb
```

The default abundance test uses O II 4649.13 Å with `I(λ)=1.20` and N II 5679.56 Å with `I(λ)=0.35`, both relative to `Hβ=100`, at `T_e=10000 K` and `n_e=5000 cm^-3`.

`chianti-tools` also provides AtomNeb-style reader wrappers for the FSL13 N II and SSB17 O II recombination datasets:

```python
from chianti_tools import rc

oii = rc.read_aeff_o_ii_ssb17(
    None, "o", "iii", "B", [5320.0, 5330.0], wavelength=True
)
nii = rc.read_aeff_n_ii_fsl13(
    None, "n", "iii", [4400.0, 7100.0], wavelength=True
)
```

These wrappers return dictionaries with AtomNeb-like keys such as `wavelength`, `aeff`, `lower_term`, `upper_term`, `tr`, and `trans`, while the lower-level `read_o_ii_ssb17_data()` and `read_n_ii_fsl13_data()` functions return the full internal `chianti-tools` records.


### Abundance Monte Carlo solver benchmark update

`examples/benchmark_abundance_monte_carlo_solvers.py` keeps samples by default so `numpy`, `cpp`, `f90`, `cpp_fast`, and `f90_fast` can be compared by both summary values and sample arrays. Use `--summary-only` to test the optimized production path where samples are not returned. In v0.2.25/v0.2.26, the compiled fast abundance MC loops precompute collision-transition metadata and line-emissivity coefficients outside the sample loop. The `--summary-only` mode tests the no-sample-return path; timings can remain similar to the default keep-samples mode because the per-sample level-population solve dominates.

The ORL Monte Carlo example preloads H I and source-specific ORL recombination data once before the sample loops, so it avoids repeated `rc_data` file reads for every Monte Carlo draw.



Note: the ORL Monte Carlo example checks cached and direct scalar abundance paths before running the MC loop. He II cached ORL paths use the native Case-B SH95 reader object so the cached He II 4686 result matches `rc.calc_abund_rl("He++", ...)`.


 The ORL Monte Carlo example preloads recombination data and uses vectorized NumPy interpolation for supported cached ORL sources.

`pb6_mcmc_abundance_analysis.py` is the real-data PB 6 combined post-processing example. It keeps the CEL and RL ionic-abundance benchmarks separate, then combines their retained MC samples with `chianti_tools.icf` to compute ADF(O++), classical ICF total abundances, and abundance ratios, and compare supported rows with table13.dat. The required PB 6 data tables can be downloaded from `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`. The DMS14 counterpart, `pb6_mcmc_abundance_analysis_dm14.py`, uses the same data and representative ionic-abundance samples but selects `scheme="DMS14"` for total abundances and ratios. The table-output companion `pb6_mcmc_abundance_classic_dms14.py` prints rows with the same column order as `table13.dat`, allowing the classical and DMS14 ICF rows to be inspected side by side. The all-objects wrapper `table13_mcmc_abundance_classic_dms14_all_objects.py` applies that table-output workflow to every unique object in `table13.dat` and saves the result as a text file.


## He I recombination temperature diagnostic

`he_i_temperature_diagnostic.py` demonstrates `rc.calc_he_i_temperature(...)` for proEQUIB-style He I optical recombination-line ratios such as `5876/4471`, with optional Monte Carlo propagation of line-ratio and density uncertainties.

```bash
python examples/he_i_temperature_diagnostic.py --ratio 5876/4471 --nsample 10000 --sample-distribution uniform --ci 90
```

`pb6_mcmc_he_i_temperature.py` benchmarks the PB 6 He I recombination-temperature diagnostics against Danehkar (2021) `table6.dat`. It reads He I 4471, 5876, and 6678 dereddened intensities from `table4.dat`, propagates line-flux and density uncertainties, and compares the 5876/4471, 6678/4471, and mean He I temperatures with the published values. The data files can be downloaded from `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`.

```bash
python examples/pb6_mcmc_he_i_temperature.py table4.dat table6.dat --nsample 10000 --sample-distribution uniform --ci 90
```


Extinction workflow update: `examples/ic4997_mcmc_balmer_extinction.py` supports `--balmer-set short`, `--balmer-set full`, and `--balmer-set selected --balmer-wavelengths ...` for multi-Balmer c(Hbeta) calculations.


### PIE ICF Monte Carlo abundance propagation

`pie_mcmc_icf_abundance.py` demonstrates the recommended global PIE ICF workflow. It runs `icf.calc_icfs(..., scheme="pie", error_method="mc", return_samples=True)` once, then reuses the returned `icf_result` in `icf.calc_total_abundances_mc(..., scheme="pie", icf_result=pie_mc)` so the PIE solver is not rerun for each element. The example prints input ions, PIE ICFs, and total elemental abundances with lower and upper confidence limits.

```bash
python examples/pie_mcmc_icf_abundance.py --nsample 2000 --ci 68
```

`pie_icfs_auto_teff.py` demonstrates `pie.calc_icfs(...)` without an explicit `teff`. It compares the two automatic Teff modes: `auto_teff_mode="twozone_ionic"`, which uses the full O+/O++/He+/He++ ionic set and can select a two-zone ionic-logU Teff from O++/O+ and He++/He+, and `auto_teff_mode="emission_proxy"`, which predicts [O III]5007/Hbeta and He II4686/Hbeta from O++/H+ and He++/H+ before solving the PIE ICFs. The example prints the selected automatic Teff, the hybrid status/source field, `logU_low`, `logU_high`, `weight_high`, and ICFs for both modes.

```bash
python examples/pie_icfs_auto_teff.py
```


### PIE one-zone Teff/logU inversion

`pie_teff_logu_from_o_he.py` compares distinct Teff diagnostics: the Dopita--Meatheringham EC/Teff emission-line benchmark, the `pie.calc_teff_emis(...)` one-zone PIE line-ratio solver for `[O III] 5007/Hbeta` and `He II 4686/Hbeta`, an explicitly labeled abundance-feasible He-rich diagnostic case, and optional O/He ionic-fraction diagnostics `pie.calc_teff_ions(...)` plus `pie.calc_teff_twozone_ions(...)`.  The example states explicitly that the O/He ionic-fraction diagnostics are physical consistency checks and are not calibrated to reproduce the DM90 EC--Teff scale.  It also prints line-ratio abundance-feasibility diagnostics, including the minimum He/H implied by the observed He II/Hbeta ratio. The PB 6 standalone example uses the table6 [O III] CEL temperature for consistency with the ApJS benchmark script; changing Te changes the inferred PIE temperature because [O III] 5007 is a CEL line.

```bash
python examples/pie_teff_logu_from_o_he.py
```

`benchmark_pie_line_ratio_dm90_apjs257.py` benchmarks the one-zone blackbody PIE line-ratio solver against the Dopita--Meatheringham EC--Teff scale for objects in Danehkar (2021, ApJS, 257, 58).  It reads external CDS `table4.dat`, `table6.dat`, and `table13.dat`, extracts `[O III] 5007/Hbeta`, `He II 4686/Hbeta`, Te/ne, and object-specific O/H and He/H, then prints DM90 Teff, PIE Teff, feasibility flags, and the minimum He/H required by the observed He II/Hbeta ratio.  The O/He ionic-fraction diagnostics remain available in the package, but this benchmark tests the DM90-like line-ratio problem directly.  The PB 6 benchmark uses object-specific `He/H` from `table13.dat`, so it is not expected to match the separate `He/H=0.24` diagnostic sensitivity example exactly.  Objects with missing or zero He II 4686 are included by default and are treated as He II non-detections.  The default zero-HeII mode uses a configurable He II/Hbeta upper-limit target (`--zero-heii-upper-hbeta`, default 1e-3) so the PIE line-ratio solver solves both Teff and logU.  Use `--zero-heii-mode fixed-logu` only to recover the older conditional OIII-only fixed-logU diagnostic, or `--no-include-zero-heii` to restrict the benchmark to positive-HeII rows.

CDS/VizieR machine-readable tables:

* https://doi.org/10.26093/cds/vizier.22570058
* https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py table4.dat table6.dat table13.dat
```
To include objects with no detected He II 4686 line in the DM90 comparison table:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py table4.dat table6.dat table13.dat --include-zero-heii
```



Note for the ApJS 257, 58 PIE benchmark: objects with He II 4686/Hbeta = 0 are included by default, but the default benchmark does not report a single PIE_Teff/logU for those rows. [O III] 5007/Hbeta alone provides only one detected constraint for the two PIE unknowns Teff and logU, so their default status is `zero_HeII_degenerate`. The `--zero-heii-mode upper-limit` and `--zero-heii-mode fixed-logu` options are available only as conditional diagnostics.

### PIE Teff/logU benchmark from [O III] and He II

`benchmark_pie_line_ratio_dm90_apjs257.py` benchmarks the flux-proxy PIE Teff/logU estimator against the Danehkar (2021, ApJS, 257, 58) line tables:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat
```

The default table reports the joint one-zone `PIE_Teff`/`logU` plus split-line diagnostics `Teff_O3` and `Teff_HeII` when He II is usable.  The split diagnostics use the same flux-closure `logU`, so separate the redundant split-line logU columns columns are not printed.  Optional two-zone details are hidden by default; add `--show-twozone-details` to print `logU_high` and `weight_high` for diagnostic fallback rows.

Timing and cache diagnostics can be enabled with:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --timing
```

The one-run Python PIE evaluation cache is enabled by default.  Use `--no-pie-eval-cache` to compare uncached timing or `--pie-cache-digits` to change cache-key rounding.

### PIE Teff solver backend selection (v0.3.83)

The ApJS 257, 58 Teff benchmark accepts `--solver python`, `--solver cpp`, or `--solver auto` for the flux-proxy PIE Teff/logU evaluations.  The default `auto` option tries the optional C++ Teff-grid backend first and falls back to the reference Python/NumPy path if the library is unavailable. Use `--solver python` to force the reference Python implementation.  The `cpp` option requests the optional `libctpie.so` backend built from `src/chianti_tools/cpp/ct_pie_backend.cpp`; `auto` tries the C++ backend and falls back to Python if the library is unavailable.  Use `--pie-cpp-lib /path/to/libctpie.so` to select a specific shared library.

Example:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --solver auto --timing
```

The timing report prints the requested backend, effective backend, C++ fallback count, scalar cache statistics, and Teff-grid cache statistics.  The C++ backend currently accelerates optional batched proxy-model arithmetic and the existing PIE adjacent-chain kernels; the high-level branch selection, weak-HeII handling, split-line diagnostics, and status labels remain in Python.


### PIE Teff benchmark profiling and local refinement (v0.3.84)

The ApJS 257, 58 PIE Teff benchmark now disables local scalar refinement by default for faster benchmark runs.  The default solver uses the cached coarse Teff grid; enable local polishing only when needed:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --proxy-local-refine
```

The benchmark also supports coarse profiling:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --solver auto --timing --profile-timing
```

The timing report lists elapsed wall time, cache/grid statistics, the requested and effective backend, C++ fallback counts, and phase-level timers such as table reading, proxy-scale calibration, Teff-grid construction, and local scalar refinement.  Local refinement is skipped automatically when the coarse-grid minimum is on a Teff bound, since these are usually capped/no-physical-solution cases.

### PIE Teff benchmark grouped grid cache and logU profiling (v0.3.85)

The ApJS 257, 58 PIE Teff benchmark now groups rows by the rounded `(Te, ne, logU)` grid key before solving rows.  This lets the joint one-zone proxy and the split-line `Teff_O3`/`Teff_HeII` diagnostics share the same cached coarse Teff grid.  The default `--pie-cache-digits` value is now `3`, which is usually sufficient for this benchmark estimator and avoids rebuilding nearly identical grids.

Use `--profile-by-logu` to print the rounded grid keys and see which `logU` values are responsible for cache misses:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --solver auto --timing --profile-timing --profile-by-logu
```

The C++ backend remains optional.  In v0.3.85 the benchmark explicitly reports the requested/effective solver and C++ fallback count; the Python code still owns branch selection and diagnostics, while the optional backend is used only where the available compiled kernels support the requested operation.

### PIE Teff single-object lazy grids (v0.3.86)

The PIE flux-proxy benchmark now builds Teff grids lazily by default.  This matches the API/single-object workflow: only the grid needed for the current `(Te, ne, logU)` is constructed, and split-line diagnostics reuse that same grid.  The previous benchmark-wide grouped prebuild is now available only with `--prebuild-pie-grids`, which is useful for profiling full benchmark grid reuse but can delay the first printed row.

Use `--solver python|cpp|auto` to select the backend, `--timing --profile-timing` to measure runtime, and `--profile-by-logu` to list the lazy grid keys that were actually built.

### PIE Teff C++ Teff-grid kernel (v0.3.88)

The flux-proxy Teff benchmark now uses an optional C++ backend for the actual
O/He Teff-grid adjacent-chain kernel when ``--solver cpp`` or ``--solver auto``
is selected.  Python still reads atomic data and evaluates the blackbody
photoionization rate arrays, but the full Teff grid of O++ and He++ PIE
fractions is normalized in one batched call to ``ctpie_eval_ohe_teff_grid_many``.
The pure-Python path remains available with ``--solver python`` and is the
fallback used when the optional ``libctpie.so`` is unavailable.

Use timing diagnostics to confirm the backend path::

    python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
        table4.dat table6.dat table13.dat --solver auto --timing --profile-timing

The timing report prints ``solver requested``, ``solver effective``, and C++
fallback counts, plus separate timing for the C++ and Python Teff-grid kernels.


### Faster interpolated PIE Teff grid (v0.3.89)

The PIE flux-proxy Teff solver now uses a coarser default Teff grid of 40 log-spaced points instead of 120.  Accuracy is maintained by sub-grid interpolation: `[O III]`-only and He II-only diagnostics find residual sign changes and interpolate the crossing in `log10(Teff)`, while the joint `[O III] + He II` proxy fit uses a three-point parabolic interpolation around the coarse-grid residual minimum.  Local scalar refinement remains available with `--proxy-local-refine`, but is disabled by default for faster single-object/API calculations.

Use a denser grid only when needed, for example:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py table4.dat table6.dat table13.dat \
    --proxy-grid-size 120 --proxy-local-refine
```

### PIE Teff row timing and strong-HeII early split shortcut (v0.3.90)

The ApJS PIE Teff benchmark now includes `--profile-row-timing`, which prints per-object wall times after the main timing report. This is useful when one difficult object appears to pause the row-by-row output.

For strong-HeII/modest-[O III] rows, such as M 3-30, the default benchmark first computes the split-line diagnostics `Teff_O3` and `Teff_HeII`. If the He II-only diagnostic reaches the configured Teff cap while the [O III]-only diagnostic is much cooler, the joint one-zone proxy fit is skipped because the two lines do not admit a common one-zone Teff below the cap. The controls are:

```bash
--profile-row-timing
--proxy-early-split-shortcut
--no-proxy-early-split-shortcut
--proxy-early-split-dex 0.50
```

This shortcut does not change ordinary OIII-only rows or HeII rows with compatible split-line diagnostics.


### Hybrid PIE Teff examples

`pie_hybrid_teff_pb6.py` demonstrates the single-object hybrid diagnostic for PB 6. It uses O+/H+, O++/H+, He+/H+, and He++/H+ to predict [O III] 5007/Hβ and He II 4686/Hβ, then calls `pie.calc_teff_hybrid()`; the same calculation is available as `pie.calc_teff(..., method="hybrid")`. Observed [O III], He II, and Hβ fluxes are not required.

```bash
python examples/pie_hybrid_teff_pb6.py
```

`benchmark_pie_hybrid_teff_apjs257.py` reads Danehkar (2021, ApJS, 257, 58) `table6.dat` and `table13.dat`, selects objects with O+/O++, He+/He++, and He++ detections, and prints hybrid Teff/logU columns including `Teff`, `logU_low`, `logU_high`, `weight_high`, `Teff_O3`, `Teff_HeII`, `Teff_O3_low`, and `Teff_HeII_high`.

```bash
python examples/benchmark_pie_hybrid_teff_apjs257.py table4.dat table6.dat table13.dat
```

`benchmark_pie_hybrid_teff_all_apjs257.py` is the all-object version. It runs `pie.calc_teff_hybrid()` for every object/component with a usable CEL O++ abundance. Rows without He++ use the OIII-only branch, while rows with He++ use both predicted [O III] 5007/Hbeta and He II 4686/Hbeta; use `--require-hepp` to reproduce the He++-only selection.

```bash
python examples/benchmark_pie_hybrid_teff_all_apjs257.py table4.dat table6.dat table13.dat
python examples/benchmark_pie_hybrid_teff_all_apjs257.py table4.dat table6.dat table13.dat --require-hepp
```

`benchmark_pie_hybrid_teff_all_two_zone_apjs257.py` prints CEL O+/H, CEL O++/H, ORL He+/H, and ORL He++/H columns for all objects/components with a usable CEL O++ abundance. Rows with missing He++ use the OIII-only branch, rows with O++ and He++ use the OIII+HeII branch, and rows with the full O+/O++/He+/He++ set can additionally attempt the two-zone ionic logU fallback.

```bash
python examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py table4.dat table6.dat table13.dat
```


## M12.1 native RT interface foundation

From the source tree:

```bash
make -C src/chianti_tools/cpp rt OPENMP=1
PYTHONPATH=src python examples/rt_state_example.py
```

`rt_native_example.cpp` is an independent C++ static-link consumer of ABI 1.
Both examples use prescribed fractions only; neither computes PIE or radiation
transport. See `qualification/rt/M12_1_STATUS.md`.

## Shared spectral energy distributions

[examples/sed](sed/README.md) contains the PG 1211+143 relative spectral
shape for reuse by the radiation, PIE and RT examples.

```bash
PYTHONPATH=src python examples/rt_sed_example.py \
    --sed examples/sed/pg1211_spectrum.dat --format nu_nuFnu \
    --relative-shape --ionizing-luminosity 1.567e45
```

## BlackHoleWeather optically thin hybrid PIE+CIE (MPI)

See [Uniform 64³, eight MPI processes](bhw_uniform64/README.md) for the reference-bound snapshot-to-maps, selected-line spectra and PPV example. No historical qualification archive is required by the direct-input workflow. All 33 selected-line inputs are generated from CHIANTI and verified Cloudy C25 supplementary data.

### M12.9.1 geometry-only smoke (v0.6.9 candidate)

`m12_9_1_native_geometry.py --help` describes the existing snapshot-reader
adapter, explicit code units and cell-budget guards. It builds a resident
Cartesian geometry index and reports three central ray chords without
calculating ionic fractions or opacities. The manufactured qualification
is `qualification/amr/qualify_m12_9_1.py` (run from package root).

### M12.9.2 fixed-state spectral ray

`m12_9_2_direct_spectrum.py --help` documents the NPZ geometry and ionic
population contract, source/target coordinates and grouped PG1211 default.
The standalone qualification script is
`qualification/amr/qualify_m12_9_2.py`.

### M12.9.3 direct center-ray coupled PIE

`m12_9_3_pie.py --help` describes the explicit fixed-state input and
electron rate table NPZ schema. Use the existing qualified providers to
prepare the rate table. It creates new converged populations, preserving
hydrodynamic temperatures; --mpi distributes ray targets and charge
balance but not the entire geometry. See the scoped qualification driver
`qualification/amr/qualify_m12_9_3.py`.

### M12.9.6 BHW/superwind RT applications

`m12_9_6_applications.py`: bounded H/He/O fixed-temperature CIE, optically
thin and attenuated PIE, continuum escape, direct absorption and supported
Thomson-band force, O III line profile/PV and BHW moments. Use
`--application bhw|superwind --help` and the application guide
`docs/sphinx/amr_applications_m12_9_6.md`. Actual snapshots required for
workstation qualification; `--fixture` uses manufactured hydro/emission.
