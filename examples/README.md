# chianti-tools examples

These examples cover the main public features discussed during development.

## Data setup

Use bundled downloads:

```bash
python examples/download_data.py
```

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
```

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


## Optional ChiantiPy benchmark

```bash
export XUVTOP=/path/to/CHIANTI_11.0.2_database
python examples/benchmark_chiantipy.py
```

`benchmark_chiantipy.py` requires ChiantiPy as an optional dependency. It compares [S II] temperature, [S II] density, O III 5007 emissivity, and S II populations against ChiantiPy using the same CHIANTI database. The O III comparison converts ChiantiPy `ion.emiss()` values to the chianti-tools nebular coefficient convention using `4*pi/Ne`. The benchmark also prints chianti-tools direct [S II] critical densities and explains that no direct public ChiantiPy critical-density API is used; density-grid ChiantiPy populations confirm the same density-sensitive behavior, but population-turnover densities are not formal critical densities and are not compared element-by-element.


## Optional AtomDB/APEC X-ray benchmark

```bash
export XUVTOP=/path/to/CHIANTI_11.0.2_database
export ATOMDB=/path/to/atomdb
python examples/benchmark_atomdb.py
```

`benchmark_atomdb.py` requires PyAtomDB as an optional dependency.  AtomDB is not imported by `chianti_tools`; it is used only in this example to validate X-ray line-list bookkeeping against external APEC data.  The example follows the same normalization used in the superwind post-processing script: CHIANTI line coefficients are scaled by `ne*nH*abundance*ion_fraction`, while PyAtomDB line-list photon emissivities are multiplied by photon energy and `keV_to_erg` and then by `ne*nH`.


Note for `examples/benchmark_atomdb.py`: this is a CIE/APEC benchmark using PyAtomDB as an optional example-only dependency.  The primary comparison uses AtomDB `CIESession.return_linelist` rows for the O VIII Ly-alpha complex, filtered to H-like oxygen lines decaying to the ground level; lower-ion satellite/blend rows in the same wavelength interval are excluded.  AtomDB has two selected O VIII Ly-alpha line-list components in this interval, while CHIANTI finds three wavelength-matched components, so the example reports both the full CHIANTI complex and the subset matching the AtomDB upper levels.  H-like X-ray resonance lines can have very large A-values, so the example prints the n-level population-solver coefficient, the coronal direct-excitation coefficient, and the selected CHIANTI coefficient used for the comparison.  The example also includes a broad-band CIE/APEC check; AtomDB bands are full line+continuum bands, while CHIANTI band sums include only the selected O VIII Ly-alpha line complex.  NEI/APEC spectra are intentionally not used for this CHIANTI comparison.
