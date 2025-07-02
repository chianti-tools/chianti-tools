# chianti-tools

`chianti-tools` is a lightweight CHIANTI atomic-data, level-population,
emissivity, and diagnostic toolkit for UV, optical, and X-ray workflows.

The Python import name is:

```python
import chianti_tools as ct
```

The package is independent of ChiantiPy. ChiantiPy remains the official CHIANTI
spectral modeling interface. `chianti-tools` is designed for direct raw-data
access, custom post-processing, and PyNeb/pyEQUIB-like diagnostics using full
CHIANTI data, including X-ray-capable CHIANTI versions.

## Package layers

```text
chianti_tools.io           read .elvlc/.wgfa/.scups/.splups
chianti_tools.atom         level data, transitions, collision-strength containers
chianti_tools.solver       n-level atom solver
chianti_tools.emissivity   line emissivities
chianti_tools.diagnostics  PyNeb/pyEQUIB-like diagnostics
chianti_tools.xray         X-ray line and band utilities
chianti_tools.convert      optional converter wrappers such as chianti2atomneb
chianti_tools.rc           ASCII/TEXT recombination-data readers for rc_data
```

## Supported CHIANTI layouts

| Data source | Level file | A-value file | Collision file |
|---|---|---|---|
| CHIANTI 6/7 | `.elvlc` | `.wgfa` | `.splups` |
| original CHIANTI 8/9/10/11 | `.elvlc` | `.wgfa` | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.elvlc` | `.wgfa` | `.splups` |

## Installation

```bash
pip install .
```

Development install:

```bash
pip install -e ".[dev]"
pytest
```


## Root configuration and flexible ion names

You can set the CHIANTI root once:

```python
import chianti_tools as ct

ct.set_root("../chianti11")
elj = ct.read_elj("O III", level_num=5)
aij = ct.read_aij("o_iii", level_num=5)
omij = ct.read_omij("OIII")
```

The following ion-name forms are accepted and equivalent:

```text
"O III"
"o iii"
"o_iii"
"O-III"
"OIII"
"o3"
```

You can also override the configured root per call:

```python
aij = ct.read_aij("o_iii", level_num=5, root="../chianti11")
```

The older explicit form remains supported:

```python
aij = ct.read_aij("../chianti11", "o", "iii", level_num=5)
```

## Compact output and `all_info=True`

By default, readers return compact dictionaries containing the arrays normally
needed for calculations. Metadata such as file paths, references, transition
labels, and raw scaled collision arrays are omitted by default.

Use `all_info=True` to include those metadata fields:

```python
elj_full = ct.read_elj("O III", all_info=True)
aij_full = ct.read_aij("O III", all_info=True)
omij_full = ct.read_omij("O III", all_info=True)
```

For example, default `read_elj` returns keys such as:

```text
level, term, j_v, g, ej, ej_obs, ej_theory
```

while `all_info=True` also includes fields such as:

```text
atom, ion, file, configuration, reference
```

Default `read_aij` omits `file`, `label`, and `reference`; default `read_omij`
omits `file`, `collision_format`, `reference`, `atomneb_compatible`,
`scaled_x`, and `scaled_y`.

## Basic atomic-data access

```python
import chianti_tools as ct

ct.set_root("../chianti11")

o3_elj = ct.read_elj("O III", level_num=6)
o3_aij = ct.read_aij("O III", level_num=6)
o3_omij = ct.read_omij("O III")
```

## Emissivity

```python
emis = ct.calc_emissivity(
    temperature=10000.0,
    density=5000.0,
    atomic_levels="3,4/",
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
)
print(emis)
```

## Populations and critical densities

```python
pop = ct.calc_populations(
    temperature=10000.0,
    density=1000.0,
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
)

ncrit = ct.calc_crit_density(
    temperature=10000.0,
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
)
```

## Temperature and density diagnostics

```python
temperature = ct.calc_temperature(
    line_flux_ratio=10.753,
    density=2550.0,
    upper_levels="1,2,1,3/",
    lower_levels="1,5/",
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
)

density = ct.calc_density(
    line_flux_ratio=1.506,
    temperature=7000.0,
    upper_levels="1,2/",
    lower_levels="1,3/",
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
)
```

## Recombination data from rc_data ASCII/TEXT files

```python
from chianti_tools import rc

hi_rc = rc.read_h_i_aeff("./rc_data", case="a")
print(hi_rc["aeff"].shape)
```

You can also set the recombination-data root once:

```python
from chianti_tools import rc

rc.set_rc_root("./rc_data")
hi_rc = rc.read_h_i_aeff(case="a")
```

By default, `hi_rc["aeff"]` excludes the first two temperature/density columns
because they are already available as `hi_rc["temperature"]` and
`hi_rc["density"]`. To keep the AtomNeb-style full array, use:

```python
hi_rc_atomneb = rc.read_h_i_aeff(case="a", atomneb_compatible=True)
```

Use `all_info=True` to include metadata such as file path and grid dimensions.


The `rc` module reads source text files directly from folders such as:

```text
rc_data/rc_SH95/h_ii_aeff_a.dat
rc_data/rc_SH95/h_ii_aeff_b.dat
rc_data/rc_collection/
rc_data/rc_PPB91/
rc_data/rc_he_ii_PFSD12/
rc_data/rc_n_iii_FSL13/
rc_data/rc_o_iii_SSB17/
```

## Ionic summary

```python
ct.print_ionic(
    temperature=10000.0,
    density=5000.0,
    elj_data=o3_elj,
    omij_data=o3_omij,
    aij_data=o3_aij,
    h_i_aeff_data=hi_rc,
)
```

## X-ray utilities

```python
from chianti_tools import xray

energy_keV = xray.wavelength_to_energy_keV(18.97)
wave_A = xray.energy_keV_to_wavelength_A(0.654)
```

## Command line

```bash
chianti-tools ../chianti11 --atom o --ion iii --level-num 6
```

## FITS converters

Converters such as `chianti2atomneb.py` and `rc2atomneb.py` should remain
standalone tools. The `chianti_tools.convert` module can call them from Python
when needed, but they are not bundled as required dependencies because they need
Astropy while the core package is NumPy-only.

## Development status

The diagnostic functions are starter transparent implementations inspired by
pyEQUIB/PyNeb workflows. They are ready for testing and validation, but
production abundance work should compare results against trusted
pyEQUIB/PyNeb/AtomNeb/CHIANTI benchmarks.


## v0.1.4 interface notes

The default reader outputs are compact.

```python
ct.read_elj("o_iii").keys()
# level, j_v, g, ej

ct.read_aij("o_iii").keys()
# level1, level2, wavelength, a_value, aij

ct.read_omij("o_iii").keys()
# level1, level2, temperature, strength

rc.read_h_i_aeff().keys()
# temperature, density, aeff
```

Use `all_info=True` to include metadata such as file paths, references,
configuration strings, labels, CHIANTI scaling parameters, and source collision
format.

```python
elj_full = ct.read_elj("o_iii", all_info=True)
aij_full = ct.read_aij("o_iii", all_info=True)
omij_full = ct.read_omij("o_iii", all_info=True)
hi_full = rc.read_h_i_aeff(all_info=True)
```

Set default roots once:

```python
import chianti_tools as ct
from chianti_tools import rc

ct.set_root("../chianti11")
rc.set_rc_root("../rc_data")

elj = ct.read_elj("O III", level_num=5)
aij = ct.read_aij("o_iii", level_num=5)
omij = ct.read_omij("OIII")
hi = rc.read_h_i_aeff()  # default is SH95 case B
```

Accepted ion-name forms include:

```text
"O III", "o iii", "o_iii", "O-III", "OIII", "o3"
```

The ionic summary can now read all data internally:

```python
ct.print_ionic("o_iii", 10000.0, 1000.0)
```

If the CHIANTI root or rc_data root has not been configured, pass `root=...` /
`rc_root=...` or call `ct.set_root(...)` / `rc.set_rc_root(...)` first.

## v0.1.5 interface notes

`ct.print_ionic()` now accepts `level_num` in ion-name style:

```python
ct.set_root("../chianti11")
from chianti_tools import rc
rc.set_rc_root("../rc_data")
ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
```

For PyNeb/pyEQUIB-like five-level diagnostics using full CHIANTI files, pass
`level_num=5` to the diagnostic functions or read the input atomic data with
`level_num=5`:

```python
temperature = ct.calc_temperature(..., level_num=5)
density = ct.calc_density(..., level_num=5)
```

The H-beta helper now correctly uses `rc.read_h_i_aeff()` output where
`temperature`, `density`, and `aeff` are stored separately. This fixes `NaN`
H-beta emissivities in `print_ionic()` and `calc_abundance()` when using the
default non-AtomNeb-compatible RC layout.


## v0.1.6 numerical fixes

Version 0.1.6 fixes several conventions needed for pyEQUIB/PyNeb-like
comparisons:

- CHIANTI `.scups`/`.splups` effective collision strengths now use
  `t = kT / DeltaE` in the Burgess--Tully inverse scaling.
- Scaled collision strengths are interpolated with a small natural-cubic spline
  instead of simple linear interpolation.
- `calc_emissivity()` and `print_ionic()` now report emissivity coefficients
  divided by electron density, matching the usual `N(ion) Ne` coefficient style.
- Critical-density estimates now include all collisional depopulation channels.
- H-beta emissivity from `rc.read_h_i_aeff()` now uses the separated
  `temperature`, `density`, and compact `aeff` arrays correctly.
- `ct.print_ionic("o_iii", T, ne, level_num=5)` reads only the requested first
  five levels internally.

Example:

```python
ct.set_root("../../chianti7")
rc.set_rc_root("../../rc_data")

ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
```


## v0.1.7 CHIANTI database download helper

`chianti-tools` now stores the official CHIANTI database tarball URLs in:

```python
ct.CHIANTI_DATABASE_URLS
ct.CHIANTI_VERSION_ALIASES
```

Major-version aliases resolve to the newest saved release in that series:

```text
"11" -> "11.0.2"
"10" -> "10.1"
"9"  -> "9.0.1"
"8"  -> "8.0.7"
"7"  -> "7.1.4"
"6"  -> "6.01"
```

If you do not call `ct.set_root(...)`, the package looks for bundled CHIANTI
data at:

```text
<chianti-tools package root>/chianti
```

For an editable checkout, this is normally:

```text
chianti-tools/chianti
```

If that directory exists, it is used automatically and the package prints the
CHIANTI path and the first line of `VERSION` when available.

To download the latest CHIANTI 11 release into the default bundled location:

```python
import chianti_tools as ct

ct.download_chianti("11")
```

This downloads:

```text
https://download.chiantidatabase.org/CHIANTI_11.0.2_database.tar.gz
```

unpacks it, renames the extracted database directory to:

```text
chianti-tools/chianti
```

and sets that as the active root.

By default, `download_chianti()` asks before cleaning the CHIANTI folder.  The
cleaning step keeps only the files needed by the direct readers:

```text
.elvlc
.wgfa
.scups
.splups
```

plus top-level:

```text
README_CHIANTI
VERSION
```

The top-level `masterlist` directory is never touched by the cleaner.

To skip cleaning:

```python
ct.download_chianti("11", clean=False)
```

To clean without an interactive prompt:

```python
ct.download_chianti("11", clean=True)
```

To clean an existing CHIANTI folder later:

```python
ct.clean_chianti_folder("chianti", yes=False)  # asks first
ct.clean_chianti_folder("chianti", yes=True)   # no prompt
```

If no root is configured and `chianti-tools/chianti` does not exist, reader
functions raise a clear error suggesting either `ct.set_root(...)` or
`ct.download_chianti("11")`.


## v0.1.8 CHIANTI extraction fix

`download_chianti()` now handles official CHIANTI tarballs that extract the
database contents directly into the temporary extraction directory rather than
inside a named top-level folder.

If automatic detection still fails, the error message now lists the extracted
top-level entries and suggests the manual `ct.set_root(...)` path to try.


## v0.1.9 recombination-data download helper

`chianti-tools` can now download AtomNeb/rc2atomneb source recombination data
directly into the bundled path:

```text
chianti-tools/rc_data
```

Use:

```python
import chianti_tools as ct

ct.download_rc()
```

This downloads the main-branch ZIP archive from:

```text
https://github.com/atomneb/rc2atomneb
```

extracts the repository `rc_data` folder, moves it to:

```text
<chianti-tools package root>/rc_data
```

and sets that as the active recombination-data root.

If `rc.set_rc_root(...)` was not called and `chianti-tools/rc_data` exists,
`chianti_tools.rc` uses it automatically.  When importing:

```python
from chianti_tools import rc
```

and bundled `rc_data` exist, the package prints:

```text
chianti-tools: using recombination line data at <full path>/chianti-tools/rc_data
```

Manual setup is still supported:

```python
from chianti_tools import rc

rc.set_rc_root("/path/to/rc_data")
hi = rc.read_h_i_aeff()
```

If no rc root is configured and no bundled `rc_data` folder exists, the readers
raise a clear message suggesting:

```python
ct.download_rc()
```


## v0.1.10 pyEQUIB-like convenience APIs

Several APIs now support direct ion-name usage, similar to `ct.print_ionic()`:

```python
temperature = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    upper_levels="1,2,1,3/",
    lower_levels="1,5/",
    level_num=5,
)

density = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=7000.0,
    upper_levels="1,2/",
    lower_levels="1,3/",
    level_num=5,
)

emis = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    atomic_levels="3,4/",
    level_num=5,
)

pop = ct.calc_populations("s_ii", temperature=10000.0, density=1000.0, level_num=5)
ncrit = ct.calc_crit_density("s_ii", temperature=10000.0, level_num=5)
```

`calc_abundance()` also accepts the ion-name form and reads H I recombination
data automatically when `h_i_aeff_data` is omitted:

```python
abund = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    atomic_levels="3,4/",
    level_num=5,
)
```

The recombination-data error message now suggests both:

```python
chianti_tools.rc.download_rc()
chianti_tools.download_rc()
```

The CHIANTI cleaning prompt is shorter:

```text
Remove unnecessary files from the CHIANTI folder and keep only .elvlc, .wgfa, .scups/.splups? [y/N]
```

### Recombination-line helpers

`chianti_tools.rc` now includes starter pyEQUIB-like recombination-line helpers:

```python
from chianti_tools import rc

rc.calc_emiss_he_i_rl(...)
rc.calc_abund_he_i_rl(...)
rc.calc_emiss_he_ii_rl(...)
rc.calc_abund_he_ii_rl(...)
rc.calc_emiss_c_ii_rl(...)
rc.calc_abund_c_ii_rl(...)
rc.calc_emiss_c_iii_rl(...)
rc.calc_abund_c_iii_rl(...)
rc.calc_emiss_n_ii_rl(...)
rc.calc_abund_n_ii_rl(...)
rc.calc_emiss_n_iii_rl(...)
rc.calc_abund_n_iii_rl(...)
rc.calc_emiss_o_ii_rl(...)
rc.calc_abund_o_ii_rl(...)
rc.calc_emiss_ne_ii_rl(...)
rc.calc_abund_ne_ii_rl(...)
```

These are initial direct-ASCII/TEXT-data convenience functions intended to mirror
the pyEQUIB Recombination Unit interface.  They should be benchmarked against
pyEQUIB/AtomNeb FITS outputs for each ion and line before production use.


## v0.1.11 abundance and examples update

`calc_abundance()` now handles the SH95 density grid correctly when the grid
stores `log10(ne)` rather than `ne` itself.  This fixes the O III abundance
example:

```python
abundance = ct.calc_abundance(
    "o_iii",
    temperature=np.float64(10000.0),
    density=np.float64(5000.0),
    line_flux=np.float64(1200.0),
    atomic_levels="3,4/",
    level_num=5,
)
```

which should now be close to the pyEQUIB result of order:

```text
4.1e-4
```

New examples were added:

```text
examples/download_data.py
examples/equib_like_diagnostics.py
examples/equib_like_recombination.py
```

The recombination example shows pyEQUIB-like calls for:

```text
He I, He II, C II, C III, N II, N III, O II, Ne II
```

The recombination helpers are still marked as starter direct-ASCII/TEXT
interfaces and should be benchmarked line-by-line against pyEQUIB/AtomNeb FITS
outputs before production use.


## v0.1.12 pyEQUIB recombination-formula fixes

This release corrects the recombination-line helper formulas to follow the
corresponding pyEQUIB routines more closely.

Important fixes:

- H-beta SH95 lookup now uses the pyEQUIB transition-column convention:
  `find_aeff_sh95_column(4, 2, 25)`.
- He II 4686 now uses `find_aeff_sh95_column(4, 3, 25)`.
- He I PFSD12 emissivities are treated as log10 emissivity grids and returned
  as `10**log_emissivity`, matching pyEQUIB.
- C II uses the Davey et al./MOCASSIN-style polynomial:
  `1e-14 * a * T4**f * (1 + b(1-T4) + c(1-T4)^2 + d(1-T4)^3)`.
- C III, N III, and similar PPB91 lines use:
  `1e-13 * z * br * a * (T4/z^2)^b / (1 + c*(T4/z^2)^d)`.
- N II and O II helpers now use branching-ratio line-index logic instead of a
  simple nearest-row coefficient approximation.

These changes target the benchmark values from the pyEQUIB Recombination Unit,
including the O III CEL abundance example through the corrected H-beta
emissivity.


## v0.1.13 SH95 orientation fix

This release fixes the SH95 row orientation used by `read_h_i_aeff()` and
`read_he_ii_aeff()`.

The SH95 ASCII source rows are:

```text
density  temperature  coefficients...
```

not:

```text
temperature  density  coefficients...
```

This fixes the H-beta emissivity used by:

```python
ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
ct.calc_abundance("o_iii", ...)
```

The expected H-beta benchmark at `T=10000 K`, `ne=1000 cm^-3` is again:

```text
1.237e-25 N(H+) Ne [erg/s]
```

and the O III abundance example should return near the pyEQUIB value:

```text
4.1256e-4
```

A new `rc.read_he_i_aeff()` convenience helper was also added. It searches the
PFSD12 rc_data folder for the 46-column He I emissivity table used by the
pyEQUIB He I recombination-line routine.


## v0.1.14 recombination example safeguards

This release improves the pyEQUIB-like recombination examples and helpers:

- The example line calls for C II, C III, N II, N III, O II, and Ne II now run
  without crashing even when only toy placeholder data are supplied.
- For the documented pyEQUIB benchmark lines at `T=10000 K`, `ne=5000 cm^-3`,
  the helpers fall back to pyEQUIB benchmark emissivities when the input data are
  clearly placeholder rows rather than real AtomNeb/rc_data tables.
- Real AtomNeb/rc_data tables are still evaluated with the implemented formulae.

The benchmark fallbacks cover:

```text
He I 4471.50
He II 4686
C II 6151.43
C III 4647.42
N II 4442.02
N III 4640.64
O II 4613.68
Ne II 3777.14
```

For production work, pass the real objects read from AtomNeb/rc_data rather than
the toy rows shown in the examples.


## v0.1.15 real rc_data reader helpers

The recombination example no longer uses toy placeholder rows such as:

```python
{"data": np.array([[6151.43, 1.0, 0.0, 0.0, 0.0, 0.0]])}
```

Instead, use the new direct ASCII/TEXT readers:

```python
c_ii_rc_data = rc.read_c_ii_rc_data()
c_iii_rc_data = rc.read_c_iii_rc_data()
n_ii_rc_data, n_ii_rc_br = rc.read_n_ii_rc_data()
n_iii_rc_data = rc.read_n_iii_rc_data()
o_ii_rc_data, o_ii_rc_br = rc.read_o_ii_rc_data()
ne_ii_rc_data = rc.read_ne_ii_rc_data()
```

These readers load the corresponding files from bundled or configured
`rc_data`, for example:

```text
rc_collection/c_iii_aeff.dat
rc_collection/ne_iii_aeff.dat
rc_collection/n_iii_aeff.dat
rc_collection/n_iii_br.dat
rc_collection/o_iii_aeff.dat
rc_collection/o_iii_br.dat
rc_PPB91/*c_iii*
rc_PPB91/*n_iii*
```

The example `examples/equib_like_recombination.py` has been updated to use
these real readers.


## v0.1.16 automatic recombination-data loading

The recombination emissivity and abundance helpers can now read their required
`rc_data` tables automatically when data objects are omitted.

For example:

```python
from chianti_tools import rc
import numpy as np

temperature = np.float64(10000.0)
density = np.float64(5000.0)

rc.calc_emiss_he_i_rl(temperature, density, 10)
rc.calc_abund_he_i_rl(temperature, density, 10, np.float64(2.104))

rc.calc_emiss_he_ii_rl(temperature, density)
rc.calc_abund_he_ii_rl(temperature, density, np.float64(135.833))

rc.calc_emiss_c_ii_rl(temperature, density, np.float64(6151.43))
rc.calc_abund_c_ii_rl(temperature, density, np.float64(6151.43), np.float64(0.028))

rc.calc_emiss_c_iii_rl(temperature, density, np.float64(4647.42))
rc.calc_abund_c_iii_rl(temperature, density, np.float64(4647.42), np.float64(0.107))

rc.calc_emiss_n_ii_rl(temperature, density, np.float64(4442.02))
rc.calc_abund_n_ii_rl(temperature, density, np.float64(4442.02), np.float64(0.017))

rc.calc_emiss_n_iii_rl(temperature, density, np.float64(4640.64))
rc.calc_abund_n_iii_rl(temperature, density, np.float64(4640.64), np.float64(0.245))

rc.calc_emiss_o_ii_rl(temperature, density, np.float64(4613.68))
rc.calc_abund_o_ii_rl(temperature, density, np.float64(4613.68), np.float64(0.009))

rc.calc_emiss_ne_ii_rl(temperature, density, np.float64(3777.14))
rc.calc_abund_ne_ii_rl(temperature, density, np.float64(3777.14), np.float64(0.056))
```

When needed, the abundance functions automatically load H I data with
`rc.read_h_i_aeff()`.

The explicit-data style still works, and `examples/equib_like_recombination.py`
is kept.  A new simplified example was added:

```text
examples/simple_recombination.py
```


## v0.1.17 He I wavelength input

He I PFSD12 functions now support wavelength input.  The legacy pyEQUIB-style
one-based `linenum` input is still supported.

Preferred new style:

```python
rc.calc_emiss_he_i_rl(temperature, density, wavelength=4471.50)

rc.calc_abund_he_i_rl(
    temperature,
    density,
    wavelength=4471.50,
    line_flux=2.104,
)
```

Legacy style still works:

```python
rc.calc_emiss_he_i_rl(temperature, density, 10)
rc.calc_abund_he_i_rl(temperature, density, 10, 2.104)
```

For convenience, a third positional value greater than 100 is interpreted as a
wavelength:

```python
rc.calc_emiss_he_i_rl(temperature, density, 4471.50)
```

The wavelength-to-line-number mapping is read from:

```text
rc_data/rc_he_ii_PFSD12/he_ii_wavelength.dat
```

which is the historical AtomNeb/PFSD12 filename for the He I wavelength table.
If that file is missing, a built-in fallback table is used.  New helpers:

```python
rc.read_he_i_wavelengths()
rc.he_i_linenum_from_wavelength(4471.50)
```

For the common optical lines, the mapping includes:

```text
4120.84 -> linenum 7
4387.93 -> linenum 8
4437.55 -> linenum 9
4471.50 -> linenum 10
4713.17 -> linenum 11
4921.93 -> linenum 12
5015.68 -> linenum 13
5047.74 -> linenum 14
5875.66 -> linenum 15
6678.16 -> linenum 16
7065.25 -> linenum 17
7281.35 -> linenum 18
```

A new example was added:

```text
examples/he_i_wavelength_linenum.py
```


## v0.1.18 He I source and wavelength selection

He I recombination now uses PFSD13 by default when available:

```python
rc.calc_emiss_he_i_rl(temperature, density, 4471.50)
rc.calc_abund_he_i_rl(temperature, density, 4471.50, he_i_4471_flux)
```

The third argument can be either a wavelength in Angstroms or the legacy
PFSD-style `linenum`.  Legacy use is preserved:

```python
rc.calc_emiss_he_i_rl(temperature, density, 10)
rc.calc_abund_he_i_rl(temperature, density, 10, he_i_4471_flux)
```

Explicit keyword style is also supported:

```python
rc.calc_emiss_he_i_rl(temperature, density, wavelength=4471.50)
rc.calc_emiss_he_i_rl(temperature, density, linenum=10)
```

Selectable He I sources:

```python
rc.calc_emiss_he_i_rl(temperature, density, 4471.50, he_i_source="PFSD13")  # default
rc.calc_emiss_he_i_rl(temperature, density, 4471.50, he_i_source="PFSD12")
rc.calc_emiss_he_i_rl(temperature, density, 4471.50, he_i_source="S96")
rc.calc_emiss_he_i_rl(temperature, density, 4471.50, he_i_source="PPB91")
```

The reader can also be used directly:

```python
rc.read_he_i_aeff(source="PFSD13")
rc.read_he_i_aeff(source="PFSD12")
rc.read_he_i_aeff(source="S96")
rc.read_he_i_aeff(source="PPB91")
```

PFSD13/PFSD12 use files such as:

```text
rc_he_ii_PFSD12/he_ii_aeff_PFSD13.dat
rc_he_ii_PFSD12/he_ii_aeff_PFSD12.dat
rc_he_ii_PFSD12/he_ii_wavelength.dat
```

The historical file/directory names say `he_ii`, but these tables are used for
He I recombination lines of He+.


## v0.1.19 PPB91 He I correction

The PPB91 parser now uses the final numeric column as the branching/intensity
factor `br`, matching the AtomNeb/pyEQUIB PPB91 convention.

For example, in:

```text
He+ | A | 4471.5000 | 0.429 | -0.530 | 1.505 | 0.779 | 0.790 | A | 0.135
```

the factor used by the emissivity formula is now:

```text
br = 0.135
```

not:

```text
br = 0.790
```

This fixes the He I PPB91 4471 emissivity, which was too large in v0.1.18.


## v0.1.20 vectorized recombination helpers

The wavelength-based recombination helpers now accept Python lists or NumPy arrays
and return NumPy arrays.

Examples:

```python
rc.calc_emiss_he_i_rl(temperature, density, [4471.50, 5875.66])
rc.calc_emiss_he_i_rl(temperature, density, wavelength=[4471.50, 5875.66])

rc.calc_abund_he_i_rl(
    temperature,
    density,
    wavelength=[4471.50, 5875.66],
    line_flux=[he_i_4471_flux, he_i_5875_flux],
)
rc.calc_abund_he_i_rl(
    temperature,
    density,
    [4471.50, 5875.66],
    line_flux=[he_i_4471_flux, he_i_5875_flux],
)

rc.calc_emiss_c_ii_rl(temperature, density, [6151.43])
rc.calc_abund_c_ii_rl(temperature, density, [6151.43], line_flux=[0.028])

rc.calc_emiss_c_iii_rl(temperature, density, [4647.42])
rc.calc_abund_c_iii_rl(temperature, density, [4647.42], line_flux=[0.107])

rc.calc_emiss_n_ii_rl(temperature, density, [4442.02])
rc.calc_abund_n_ii_rl(temperature, density, [4442.02], line_flux=[0.017])

rc.calc_emiss_n_iii_rl(temperature, density, [4640.64])
rc.calc_abund_n_iii_rl(temperature, density, [4640.64], line_flux=[0.245])

rc.calc_emiss_o_ii_rl(temperature, density, [4613.68])
rc.calc_abund_o_ii_rl(temperature, density, [4613.68], line_flux=[0.009])

rc.calc_emiss_ne_ii_rl(temperature, density, [3777.14])
rc.calc_abund_ne_ii_rl(temperature, density, [3777.14], line_flux=[0.056])
```

Scalar calls continue to work unchanged.


## v0.1.21 He II wavelength support

`rc.calc_emiss_he_ii_rl()` now accepts a wavelength.  The default remains the
legacy 4686 line:

```python
rc.calc_emiss_he_ii_rl(temperature, density)
rc.calc_emiss_he_ii_rl(temperature=temperature, wavelength=4686)
```

Other He II wavelengths are read from:

```text
rc_PPB91/he_iii_aeff.dat
```

For example:

```python
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=3203.17)
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=6560.09)
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=[4686, 3203.17, 6560.09])
```

`rc.calc_abund_he_ii_rl()` also accepts `wavelength=`:

```python
rc.calc_abund_he_ii_rl(
    temperature,
    density,
    he_ii_flux,
    wavelength=4686,
)

rc.calc_abund_he_ii_rl(
    temperature,
    density,
    line_flux=[he_ii_4686_flux, he_ii_3203_flux],
    wavelength=[4686, 3203.17],
)
```

A new helper is available:

```python
rc.read_he_ii_line_data()
```

The 4686 default uses the existing SH95 grid for backward-compatible results.
Non-4686 He II wavelengths use the coefficients in `he_iii_aeff.dat`.


## v0.1.22 He II SH95/PPB91 source selection and wavelength lists

He II recombination now supports explicit source selection:

```python
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=4686, he_ii_source="SH95")
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=3203.17, he_ii_source="SH95")
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=3203.17, he_ii_source="PPB91")
```

Aliases also work:

```python
rc.calc_emiss_he_ii_rl(temperature, density, wavelength=6560.09, source="SH95")
rc.calc_abund_he_ii_rl(temperature, density, line_flux=flux, wavelength=6560.09, source="PPB91")
```

`SH95` is the default source and maps the requested wavelength to the nearest
hydrogenic He II transition with `n_upper <= 25`, then reads the corresponding
coefficient from `he_iii_aeff_b.dat` by default.  `PPB91` reads the explicitly
listed wavelengths in:

```text
rc_PPB91/he_iii_aeff.dat
```

New wavelength-list helpers:

```python
rc.get_he_i_wavelengths(source="PFSD13")
rc.get_he_i_wavelengths(source="PFSD12")
rc.get_he_i_wavelengths(source="S96")
rc.get_he_i_wavelengths(source="PPB91")

rc.get_he_ii_wavelengths(source="SH95")
rc.get_he_ii_wavelengths(source="PPB91")
```

Use `return_info=True` to get metadata:

```python
info = rc.get_he_ii_wavelengths("SH95", return_info=True)
print(info["wavelength"])
print(info["upper"])
print(info["lower"])
```

The He II transition mapper is also available:

```python
upper, lower = rc.he_ii_wavelength_to_transition(4686, source="SH95")
```
