# chianti-tools validation report

This report summarizes the current validation state of `chianti-tools` v0.1.51.  It is based on the local benchmark output generated with CHIANTI 11.0.2, ChiantiPy 0.16.0, PyNeb, PyAtomDB/APEC CIE mode, and small XSTAR line-list CSV outputs.

## Scope

The package itself reads CHIANTI atomic data directly and does not depend on ChiantiPy or AtomDB.  The external packages are used only in examples:

```bash
python examples/benchmark_chiantipy.py
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py
python examples/benchmark_atomdb.py
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

The ChiantiPy benchmark validates the nebular/statistical-equilibrium parts of the package against ChiantiPy using the same CHIANTI database.  The PyNeb benchmark compares O III `print_ionic`-style output against PyNeb default O III data, highlighting expected differences from different atomic datasets.  The pyEQUIB benchmark compares O III `print_ionic` output against pyEQUIB using user-supplied AtomNeb FITS data.  The AtomDB benchmark validates X-ray CIE line-list and broad-band bookkeeping against APEC-style data products.  The XSTAR benchmark validates X-ray wavelength and transition identification using small CSV line lists extracted from XSTAR `xout_lines1.fits` outputs.  The Cloudy benchmark validates H I and [O III] line-ratio scale using bundled Cloudy 17.02 and Cloudy 25.00 one-zone output tables.

## ChiantiPy benchmark

The ChiantiPy benchmark uses the same CHIANTI 11.0.2 database for both packages.  The latest benchmark log reports:

```text
Temperature from [S II]
  chianti-tools : 8221.17314721 K
  ChiantiPy     : 8219.40906979 K
  relative diff : +2.146e-04

Density from [S II]
  chianti-tools : 3006.6394138 cm^-3
  ChiantiPy     : 3021.23902102 cm^-3
  relative diff : -4.832e-03

O III 5007 emissivity
  chianti-tools coefficient      : 3.539486123588e-21 erg cm^3 s^-1
  ChiantiPy converted coefficient: 3.539552624066e-21 erg cm^3 s^-1
  ratio chianti-tools / ChiantiPy: 0.99998121218
```

The O III comparison converts the raw ChiantiPy emissivity convention to the `chianti-tools` nebular coefficient convention using `4*pi/Ne`.  With that conversion, O III 5007 agrees at the `~2e-5` level.  The [S II] temperature and density diagnostics agree to better than one percent.

The benchmark also prints the first five S II populations from both packages and their differences.  The populations agree closely.  `chianti-tools` prints direct S II critical densities, while the ChiantiPy side is described qualitatively because no direct public critical-density API is used in this example.  Density-grid ChiantiPy populations confirm the same density-sensitive behavior, but population-turnover densities are not formal critical densities and are not compared element-by-element.


## PyNeb O III benchmark

The PyNeb benchmark compares the O III quantities printed by:

```python
ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
```

against:

```python
O3 = pn.Atom("O", 3)
O3.printIonic(tem=10000.0, den=1e3, printA=True, printPop=True, printCrit=True)
```

The example prints PyNeb's default O III atom/collision files before the comparison.  A typical PyNeb setup reports `o_iii_atom_FFT04-SZ00.dat` and `o_iii_coll_SSB14.dat`, with transition probabilities from Storey and Zeippen (2000) plus Froese Fischer et al. (2004), and collision strengths from Storey, Sochi, and Badnell (2014).  `chianti-tools` uses the selected CHIANTI data files, for example CHIANTI 11.0.2.  Therefore small differences in wavelengths, A-values, critical densities, populations, and emissivities are expected and should be interpreted as atomic-data differences rather than unit-convention errors.

The example reports numerical tables for level populations, critical densities, and transition emissivity coefficients, then prints both `ct.print_ionic(...)` and `PyNeb.printIonic(...)` output for side-by-side inspection. Very weak transitions may be zero in CHIANTI-style data and tiny nonzero in PyNeb's default dataset; this reflects atomic-data differences rather than a numerical failure.

## pyEQUIB/AtomNeb O III benchmark

The pyEQUIB benchmark compares `ct.print_ionic(...)` with `pyequib.print_ionic(...)` using AtomNeb FITS files supplied by the user. A convenient setup is a recursive pyEQUIB checkout, where the AtomNeb base directory is usually `externals/atomneb`. The example accepts `--base-dir`, `ATOMNEB_BASE_DIR`, or `PYEQUIB_ATOMNEB_BASE_DIR`. By default it reads CEL FITS files from `atomic-data/chianti90` and H I SH95 recombination data from `atomic-data-rc`. This benchmark is useful for comparing against the older pyEQUIB/AtomNeb workflow while keeping AtomNeb and pyEQUIB as optional external dependencies. In this run, pyEQUIB uses AtomNeb FITS data from `atomic-data/chianti90`, while chianti-tools uses the selected CHIANTI folder directly. Therefore the comparison validates consistency of the solver and `print_ionic` bookkeeping, not identity of the underlying atomic datasets.

## AtomDB/APEC CIE benchmark

The AtomDB benchmark intentionally uses CIE/APEC equilibrium mode, not NEI/APEC, because the goal is to compare against CHIANTI equilibrium line bookkeeping.  The current benchmark uses:

```text
T      = 3.0e6 K
ne,nH  = 1, 1 cm^-3
O/H    = 4.9e-4 for CHIANTI volume scaling
mode   = PyAtomDB CIESession + AtomDB CIE ion balance
```

The current example compares H-like Ly-alpha line-list complexes.  O VIII Ly-alpha remains the reference detailed comparison because the latest local log gives explicit values:

```text
AtomDB line-list coeff    : 3.886383e-24 erg cm^3 s^-1
AtomDB line-list eps      : 3.886383e-24 erg cm^-3 s^-1

Full CHIANTI complex:
  selected CHIANTI coeff  : 1.367585e-20 erg cm^3 s^-1 per ion per electron
  CHIANTI line eps        : 2.415988e-24 erg cm^-3 s^-1
  eps_CHIANTI / eps_AtomDB_line_list = 6.216546e-01

AtomDB-matched CHIANTI subset:
  selected CHIANTI coeff  : 1.138011e-20 erg cm^3 s^-1 per ion per electron
  CHIANTI line eps        : 2.010422e-24 erg cm^-3 s^-1
  eps_CHIANTI_matched / eps_AtomDB_line_list = 5.172989e-01
```

AtomDB selects two O VIII Ly-alpha line-list components in the 18.967--18.973 A interval, while CHIANTI finds three wavelength-matched components.  The benchmark therefore reports both the full CHIANTI complex and the subset matching the AtomDB upper levels.  The remaining factor-of-order-two difference is interpreted as a difference in database atomic data, line emissivity conventions, and level representation rather than a unit-conversion error.

For high-A H-like resonance lines, the n-level population-solver coefficient can be numerically zero at low density because the excited-state populations are extremely small.  The benchmark therefore reports:

```text
n-level population-solver coeff
coronal direct-excitation coeff
selected CHIANTI coeff
```

The selected CHIANTI coefficient is the larger of the population-solver and coronal direct-excitation values.  This is the physically stable coronal-limit comparison for H-like X-ray resonance lines.

The benchmark also prints broad-band checks.  AtomDB bands are full CIE/APEC line+continuum bands, while CHIANTI band sums include only the selected Ly-alpha complexes used in the line-list benchmark.  The latest local O VIII-only log reported:

```text
XRAY_0p5_2p0:
  AtomDB total-band eps       = 9.588671e-24
  CHIANTI full-complex eps    = 2.415988e-24
  ratio                       = 2.519627e-01

XRAY_0p6_1p0:
  AtomDB total-band eps       = 6.253336e-24
  CHIANTI full-complex eps    = 2.415988e-24
  ratio                       = 3.863518e-01
```

These broad-band ratios are not expected to be unity because the AtomDB values include all CIE/APEC line and continuum photons in the band, while the CHIANTI side includes only selected line complexes.

## XSTAR wavelength-identification benchmark

The XSTAR benchmark is intentionally limited to wavelength and transition identification.  It uses only two bundled CSV files:

```text
docs/validation/xstar_test_lines/xstar_o8_lya_lines.csv
docs/validation/xstar_test_lines/xstar_o7_triplet_lines.csv
```

These CSV files were extracted from direct XSTAR `xout_lines1.fits` outputs.  The original XSTAR run commands and the FITS-to-CSV extraction commands are recorded in `docs/validation/xstar_test_lines/README.md`; the FITS files themselves are not bundled.  Specifically, `xstar_o7_triplet_lines.csv` comes from `modelname='xstar_o7_xi15'` (`rlogxi=1.5`, O-only gas) and `xstar_o8_lya_lines.csv` comes from `modelname='xstar_o_ne_xi3'` (`rlogxi=3.0`, O+Ne gas).

The benchmark compares XSTAR wavelengths against CHIANTI wavelengths returned by `ct.get_wavelengths(...)` for:

```text
O VIII Ly-alpha around 18.967--18.973 A
O VII triplet lines around 21.6--22.1 A
```

XSTAR `emit_inward` and `emit_outward` values are full model outputs.  They depend on XSTAR's ion fractions, geometry, column density, gas density, radiation field, and radiative-transfer treatment.  They are printed only as context and are not compared directly to local `chianti-tools` emissivity coefficients.


## Cloudy O III + H I line-ratio benchmark

The Cloudy benchmark is a file-based line-ratio validation example.  By default it reads both bundled Cloudy selected-line CSV files:

```text
docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen_cloudy17_lines.csv
docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen_cloudy25_lines.csv
```

Both CSV files were extracted from the included one-zone, constant-temperature Cloudy input:

```text
docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen.in
```

The Cloudy 17.02 run reports that some ionic emission data are from CHIANTI v7.1.4.  The Cloudy 25.00 run reports a reprocessed CHIANTI 10.1 database.  `chianti-tools` uses the selected CHIANTI folder directly, for example CHIANTI 11.0.2, so the benchmark is not expected to produce identical numbers in all cases.  It is designed to validate line-ratio scale and emissivity bookkeeping.

The bundled Cloudy selected-line emissivities are:

```text
Cloudy 17.02:
Halpha      6562.81 A  3.3576e-19 erg cm^-3 s^-1
Hbeta       4861.33 A  1.2951e-19 erg cm^-3 s^-1
OIII_4363   4363.21 A  1.1508e-20 erg cm^-3 s^-1
OIII_4959   4958.91 A  5.8819e-19 erg cm^-3 s^-1
OIII_5007   5006.84 A  1.7549e-18 erg cm^-3 s^-1

Cloudy 25.00:
Halpha      6562.81 A  3.3562e-19 erg cm^-3 s^-1
Hbeta       4861.33 A  1.2946e-19 erg cm^-3 s^-1
OIII_4363   4363.21 A  1.1586e-20 erg cm^-3 s^-1
OIII_4959   4958.91 A  6.0195e-19 erg cm^-3 s^-1
OIII_5007   5006.84 A  1.7398e-18 erg cm^-3 s^-1
```

The robust ratios used by the benchmark are:

```text
Halpha / Hbeta
[O III] 5007 / 4959
[O III] 4363 / 5007
```

Cloudy [O III]/Hbeta ratios are printed only as context, because they depend on Cloudy's O++ ion fraction, oxygen abundance, and model normalization.  The constant-temperature input intentionally simplifies the gas structure, and Cloudy reports cautions associated with that simplification; these are acceptable for this line-ratio validation scope.

## Recommended interpretation

- Use `examples/benchmark_chiantipy.py` as the main validation of nebular CEL diagnostics, emissivity units, and n-level populations.
- Use `examples/benchmark_pyneb.py` as an O III `print_ionic` comparison against PyNeb default atomic data.
- Use `examples/benchmark_pyequib.py` as an O III `print_ionic` comparison against pyEQUIB/AtomNeb FITS data.
- Use `examples/benchmark_atomdb.py` as an external CIE/APEC comparison for X-ray line-list and band-bookkeeping conventions.
- Use `examples/benchmark_xstar.py` as a wavelength/transition-identification check for XSTAR O VIII Ly-alpha and O VII triplet CSV line lists.
- Use `examples/benchmark_cloudy.py` as a Cloudy 17.02 and Cloudy 25.00 line-ratio check for H I and [O III] selected lines.
- Treat the AtomDB comparison as a consistency check, not an expectation of exact equality.  CHIANTI and AtomDB/APEC use different atomic datasets, level conventions, and line emissivity tables.
- For H-like X-ray resonance lines, prefer the coronal direct-excitation coefficient when the n-level population-solver coefficient underflows to zero.

## Files to inspect

```text
examples/benchmark_chiantipy.py
examples/benchmark_pyneb.py
examples/benchmark_pyequib.py
examples/benchmark_atomdb.py
examples/benchmark_xstar.py
examples/benchmark_cloudy.py
examples/xray_helpers.py
docs/validation/xstar_test_lines/README.md
docs/validation/xstar_test_lines/xstar_o8_lya_lines.csv
docs/validation/xstar_test_lines/xstar_o7_triplet_lines.csv
docs/validation/cloudy_o3_hydrogen/README.md
docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen.in
docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen_cloudy17_lines.csv
  docs/validation/cloudy_o3_hydrogen/cloudy_o3_hydrogen_cloudy25_lines.csv
src/chianti_tools/xray.py
```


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
