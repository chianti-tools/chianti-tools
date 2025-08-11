# chianti-tools examples

These examples cover the main public features discussed during development.

## Data setup

Use bundled downloads:

```bash
python examples/download_data.py
```

In interactive Python sessions, `import chianti_tools as ct` offers to download
missing bundled CHIANTI data, and `from chianti_tools import rc` offers to
download missing bundled `rc_data`.  Set `CHIANTI_TOOLS_NO_PROMPT=1` to suppress
these prompts.

or set external data roots:

```bash
export CHIANTI_ROOT=/path/to/chianti
export RC_ROOT=/path/to/rc_data
```

## Core CHIANTI readers

```bash
python examples/read_o3.py
python examples/atomneb_compatible_omij.py
```

## CEL diagnostics and n-level atom calculations

```bash
python examples/equib_like_diagnostics.py
python examples/temperature_density_abundance_examples.py
python examples/diagnostics_o3.py
python examples/builtin_diagnostics.py
python examples/diagnostic_grid_plot.py
```

`temperature_density_abundance_examples.py` is the simplest diagnostic workflow.
It uses the compact ion-name API and wavelength-based shorthand, for example
`ct.calc_temperature("s_ii", upper_wave="6731+6716", lower_wave="4069", ...)`,
`ct.calc_density("s_ii", upper_wave="6731", lower_wave="6716", ...)`,
`ct.calc_emissivity("o_iii", wave="5007", ...)`, and
`ct.calc_abundance("o_iii", wave="5007", ...)`.
You do not need to manually call `ct.read_elj`, `ct.read_aij`, `ct.read_omij`,
or `rc.read_h_i_aeff` for this common use case; those explicit-data calls remain
available for advanced workflows.

`diagnostic_grid_plot.py` is an optional Matplotlib example (`pip install matplotlib` or `pip install chianti-tools[plot]`). It uses
`ct.calc_ratio_grid()` to make diagnostic diagrams for
`log10([O III] 4363/(5007+4959))` and `log10([S II] 6731/6716)`, with
`log10(ne)` on the x-axis and `Te` on the y-axis. It writes `diagnostic_grid_plot.png`
and `diagnostic_grid_overlay.png`; large grids still require one statistical-equilibrium solve per `(Te, ne)` point.


## Classical ICF / PN abundance post-processing

```bash
python examples/pn_icf_abundance_workflow.py
```

`pn_icf_abundance_workflow.py` starts from example ionic abundances relative to H+ and applies the classical ICF helpers in `chianti_tools.icf`. It demonstrates total He, O, N, Ne, S, Ar, Cl, and C abundances, classical N/O, Ne/O, C/O ratios, and the ADF helpers `ct.calc_adf(...)` and `ct.calc_log_adf(...)`.

## Recombination lines

```bash
python examples/simple_recombination.py
python examples/equib_like_recombination.py
python examples/vectorized_recombination.py
python examples/he_wavelength_sources.py
```

`simple_recombination.py` uses the concise auto-loading API.

`equib_like_recombination.py` shows explicit data-object style similar to pyEQUIB.

`vectorized_recombination.py` shows list/NumPy-array wavelength inputs.

`he_wavelength_sources.py` prints available He I and He II wavelengths for selected sources.

## Generic recombination and reddening

```bash
python examples/generic_recombination_dispatch.py
python examples/reddening_extinction.py
```

`reddening_extinction.py` demonstrates both a fixed intrinsic Balmer decrement (`Halpha/Hbeta = 2.86`) and a temperature/density-dependent decrement computed from SH95 H I recombination emissivities with `rc.calc_emiss_h_i_rl(...)`.


## Optional ChiantiPy benchmark

```bash
export XUVTOP=/path/to/CHIANTI_11.0.2_database
python examples/benchmark_chiantipy.py
```

`benchmark_chiantipy.py` requires ChiantiPy as an optional dependency. It compares [S II] temperature, [S II] density, O III 5007 emissivity, and S II populations against ChiantiPy using the same CHIANTI database. The O III comparison converts ChiantiPy `ion.emiss()` values to the chianti-tools nebular coefficient convention using `4*pi/Ne`. The benchmark also prints chianti-tools direct [S II] critical densities and explains that no direct public ChiantiPy critical-density API is used; density-grid ChiantiPy populations confirm the same density-sensitive behavior, but population-turnover densities are not formal critical densities and are not compared element-by-element.


## Optional PyNeb benchmark

```bash
python examples/benchmark_pyneb.py
```

Set `CHIANTI_ROOT=/path/to/CHIANTI_database` only if you want to override the saved/default chianti-tools CHIANTI root. `benchmark_pyneb.py` requires PyNeb as an optional dependency. It compares the O III quantities printed by `ct.print_ionic("o_iii", 10000, 1000, level_num=5)` with PyNeb's `pn.Atom("O", 3).printIonic(...)` and also prints numerical tables for level populations, critical densities, and transition emissivity coefficients. The script prints PyNeb's default O III atom/collision files; in a typical PyNeb setup these are `o_iii_atom_FFT04-SZ00.dat` and `o_iii_coll_SSB14.dat`, so small differences from CHIANTI 11 values should be interpreted as atomic-data differences rather than unit-convention errors. Very weak transitions may be zero in CHIANTI-style data and tiny nonzero in PyNeb's default dataset; this reflects atomic-data differences rather than a numerical failure.

## Optional pyEQUIB/AtomNeb benchmark

```bash
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
```

`benchmark_pyequib.py` requires pyEQUIB and AtomNeb as optional external dependencies. A convenient setup is `git clone --recursive https://github.com/equib/pyEQUIB`; then the AtomNeb base directory is usually `externals/atomneb` inside the pyEQUIB checkout. The example uses AtomNeb FITS data, by default `atomic-data/chianti90` plus SH95 H I recombination data from `atomic-data-rc`, and compares the resulting `pyequib.print_ionic(...)` output with `ct.print_ionic(...)`. Set `CHIANTI_ROOT` only if you want to override the saved/default chianti-tools CHIANTI root. In this run, pyEQUIB uses AtomNeb FITS data from `atomic-data/chianti90`, while chianti-tools uses the selected CHIANTI folder directly. Therefore the comparison validates consistency of the solver and `print_ionic` bookkeeping, not identity of the underlying atomic datasets.

## Optional AtomDB/APEC X-ray benchmark

```bash
export ATOMDB=/path/to/atomdb
python examples/benchmark_atomdb.py
```

`benchmark_atomdb.py` requires PyAtomDB as an optional dependency.  AtomDB is not imported by `chianti_tools`; it is used only in this example to validate X-ray line-list bookkeeping against external APEC data.  The example follows the same normalization used in the superwind post-processing script: CHIANTI line coefficients are scaled by `ne*nH*abundance*ion_fraction`, while PyAtomDB line-list photon emissivities are multiplied by photon energy and `keV_to_erg` and then by `ne*nH`.

Note for `examples/benchmark_atomdb.py`: this is a CIE/APEC benchmark using PyAtomDB as an optional example-only dependency. The line-list comparison includes H-like O VIII Ly-alpha and Ne X Ly-alpha complexes. AtomDB `CIESession.return_linelist` rows are filtered to the selected element/ion and ground-state decays; lower-ion satellite/blend rows in the same wavelength intervals are excluded. For O VIII, AtomDB has two selected line-list components while CHIANTI finds three wavelength-matched components, so the example reports both the full CHIANTI complex and the subset matching the AtomDB upper levels. H-like X-ray resonance lines can have very large A-values, so the example prints the n-level population-solver coefficient, the coronal direct-excitation coefficient, and the selected CHIANTI coefficient used for the comparison. The example also includes a broad-band CIE/APEC check; AtomDB bands are full line+continuum bands, while CHIANTI band sums include only the selected Ly-alpha complexes. NEI/APEC spectra are intentionally not used for this CHIANTI comparison.

## XSTAR wavelength benchmark

```bash
python examples/benchmark_xstar.py
```

Note for `examples/benchmark_xstar.py`: this benchmark uses only the bundled CSV files `docs/validation/xstar_test_lines/xstar_o8_lya_lines.csv` and `docs/validation/xstar_test_lines/xstar_o7_triplet_lines.csv`. It compares XSTAR O VIII Ly-alpha and O VII triplet wavelengths against CHIANTI wavelengths from `ct.get_wavelengths(...)`. XSTAR `emit_outward` values are printed only as context and are not compared as emissivity coefficients. The XSTAR run commands and FITS-to-CSV extraction commands are recorded in `docs/validation/xstar_test_lines/README.md`.

## Cloudy line-ratio benchmark

```bash
python examples/benchmark_cloudy.py
```

`benchmark_cloudy.py` reads the bundled Cloudy 17.02 and Cloudy 25.00 O III + H I line tables in `docs/validation/cloudy_o3_hydrogen/` and compares robust H I and [O III] line ratios against chianti-tools. Cloudy 17.02 reports CHIANTI v7.1.4 for some ionic emission data, while Cloudy 25.00 reports reprocessed CHIANTI 10.1 data. chianti-tools uses the selected CHIANTI folder directly. This benchmark validates line-ratio scale and bookkeeping rather than exact identity of all atomic data or model emissivities.

## X-ray helper-function example

```bash
export CHIANTI_ROOT=/path/to/CHIANTI_11.0.2_database  # optional override
python examples/xray_helpers.py
```

`xray_helpers.py` demonstrates `xray.line_volume_emissivity(...)`, `xray.chianti_coeff_for_pairs_with_coronal_fallback(...)`, `xray.atomdb_linelist_energy_coeff(...)`, and `xray.spectrum_band_coefficients(...)`. The AtomDB line-list part uses a small structured mock array, so PyAtomDB is not required for this helper demonstration.

See `docs/validation_report.md` for a concise interpretation of the current ChiantiPy, PyNeb, pyEQUIB, AtomDB/APEC, and XSTAR validation examples.


### H I recombination helpers (v0.1.36)

The recombination module now includes H I helpers: `rc.read_h_i_aeff()`, `rc.calc_emiss_h_i_rl()`, `rc.calc_emiss_h_beta()`, `rc.calc_emiss_h_alpha()`, `rc.get_h_i_wavelengths()`, and `rc.get_h_i_energies()`.  The generic dispatcher also supports `rc.calc_emiss_rl("h_i", T, ne, 4861.33)`, `rc.get_rl_wavelengths("h_i")`, and `rc.get_rl_energies("h_i")`. Wavelength helpers accept `unit="A"`, `"um"`, `"cm"`, `"eV"`, or `"keV"`; energy helpers default to eV.

- `h_i_recombination.py` — H I SH95 case-B H alpha/H beta emissivities, selected Balmer/Paschen lines, and wavelength/energy unit helpers.
- `h_i_series_recombination.py` — loops over several H I Balmer and Paschen lines, demonstrates vectorized H I calls, and shows SH95/PPB91 wavelength helper usage.

- `cel_wavelengths.py` — list available CHIANTI CEL wavelengths and photon energies with `ct.get_wavelengths()` and `ct.get_energies()`.



`ct.download_chianti("latest", overwrite=True)` replaces any existing CHIANTI database at the chosen destination; `ct.update_chianti()` is a convenience wrapper for updating to the latest saved release.

- `temperature_density_abundance_examples.py` also demonstrates wavelength-ratio diagnostics such as `wave_ratio="(6731+6716)/4069"`, plus `ct.print_transition()`, `ct.match_wavelength()`, `ct.match_wave_ratio()`, `ct.calc_emissivity_grid()`, `ct.calc_ratio_grid()`, and `ct.calc_cross_temden()`.


Most examples rely on the saved/default `datapath` roots. Any `ct.set_root(...)` or `rc.set_rc_root(...)` lines are commented so running examples does not overwrite the user’s saved data paths.

- `builtin_diagnostics.py` -- built-in CEL diagnostic names and common line-label lookup.
