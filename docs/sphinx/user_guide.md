# chianti-tools user guide

`chianti-tools` is a lightweight Python toolkit for reading raw CHIANTI atomic
data, solving small n-level atoms, computing line emissivities, and running
PyNeb/pyEQUIB-like diagnostics.  It also includes readers and convenience
functions for AtomNeb-style recombination data stored as ASCII/TEXT files in
`rc_data`.

The import name is:

```python
import chianti_tools as ct
from chianti_tools import rc
```

The package is independent of ChiantiPy.  ChiantiPy remains the official CHIANTI
spectral modeling interface; `chianti-tools` is intended for direct raw-data
access, custom post-processing, validation workflows, and UV/optical/X-ray
atomic calculations with full CHIANTI data trees.

## Package layers

```text
chianti_tools.io           read CHIANTI .elvlc/.wgfa/.scups/.splups files
chianti_tools.atom         level, transition, and collision containers
chianti_tools.solver       n-level statistical-equilibrium solver
chianti_tools.emissivity   CEL emissivity utilities
chianti_tools.diagnostics  temperature, density, abundance, print_ionic
chianti_tools.xray         X-ray line and band utility layer
chianti_tools.convert      optional converter wrappers such as chianti2atomneb
chianti_tools.rc           recombination-data readers and RL emissivities
```

## Installation

From the source tree:

```bash
pip install .
```

Development install:

```bash
pip install -e ".[dev]"
pytest
```

## Supported CHIANTI layouts

| Data source | Level file | A-value file | Collision file |
|---|---|---|---|
| CHIANTI 6/7 | `.elvlc` | `.wgfa` | `.splups` |
| Original CHIANTI 8/9/10/11 | `.elvlc` | `.wgfa` | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.elvlc` | `.wgfa` | `.splups` |

## Downloading data

### CHIANTI

Download a supported CHIANTI release.  The default target is a valid saved
`datapath` entry when available, otherwise `chianti-tools/chianti`:

```python
import chianti_tools as ct

ct.download_chianti("latest")
```

In an interactive session, `ct.download_chianti("latest")` asks where to place
the database; pressing Enter uses the default path.  A lightweight terminal progress indicator is shown during the download.
After extraction it also asks whether to clean the database down to the files
needed by `chianti-tools`.
Version aliases are supported, for example `"latest"`, `"11"`, `"10"`, `"9"`,
`"8"`, `"7"`, and `"6"`.

If the target folder already contains a CHIANTI database, pass `overwrite=True`
to replace it explicitly.  This works for both the latest release and older
major-version aliases, for example:

```python
ct.download_chianti("latest", overwrite=True)  # replace with latest saved CHIANTI
ct.download_chianti("10", overwrite=True)      # replace with CHIANTI 10 series
```

For the common case of updating the configured/default CHIANTI database to the
latest saved release, use:

```python
ct.update_chianti()
```

`ct.update_chianti()` is equivalent to `ct.download_chianti("latest", overwrite=True)`.

The chosen CHIANTI data root is saved in a small `chianti-tools/datapath` file,
so the next `import chianti_tools as ct` can find the database automatically.
Invalid or stale pytest temporary paths are ignored, so packaged source trees default back to `chianti-tools/chianti`.

If no valid saved path is available, but `chianti-tools/chianti` exists, that bundled
path is used.

In interactive Python sessions, `import chianti_tools as ct` also checks for a
saved or bundled CHIANTI database.  If none is available, it asks whether to
download the latest saved CHIANTI database.  Reply `y` or `yes`, then press
Enter to accept the default target path or type a different destination.  No
prompt is shown in non-interactive scripts, tests, or batch jobs; set
`CHIANTI_TOOLS_NO_PROMPT=1` to suppress the prompt explicitly.

The same behavior is available programmatically:

```python
ct.prompt_download_chianti_if_missing()
```

You can also set an external CHIANTI root:

```python
ct.set_root("/path/to/chianti")
```

### Recombination data

Download AtomNeb/rc2atomneb recombination data.  The default target is the
valid saved `datapath` entry when available, otherwise `chianti-tools/rc_data`:

```python
import chianti_tools as ct
from chianti_tools import rc

ct.download_rc()
# or
rc.download_rc()
```

In an interactive session, `rc.download_rc()` asks where to place the data;
pressing Enter uses the default path.  The chosen `rc_data` root is saved in
`chianti-tools/datapath`, so later imports can find it automatically. Invalid or stale pytest temporary paths are ignored, so packaged source trees default back to `chianti-tools/rc_data`.

In interactive Python sessions, importing `chianti_tools` or
`from chianti_tools import rc` also checks for a saved or bundled `rc_data`
root.  If none is available, it asks whether to download the AtomNeb/rc2atomneb
`rc_data` tree.  Reply `y` or `yes`, then press Enter to accept the default
target path or type a different destination.  No prompt is shown in
non-interactive scripts, tests, or batch jobs; set `CHIANTI_TOOLS_NO_PROMPT=1`
to suppress the prompt explicitly.

The same behavior is available programmatically:

```python
rc.prompt_download_rc_if_missing()
# or, through the top-level namespace
ct.prompt_download_rc_if_missing()
```

Set an external `rc_data` root with:

```python
rc.set_rc_root("/path/to/rc_data")
```

## Root configuration and flexible ion names

Set the CHIANTI root once:

```python
import chianti_tools as ct

ct.set_root("../chianti")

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

Override the root per call:

```python
aij = ct.read_aij("o_iii", level_num=5, root="../chianti")
```

The older explicit form remains supported:

```python
aij = ct.read_aij("../chianti", "o", "iii", level_num=5)
```

## Compact readers and `all_info=True`

By default, readers return compact dictionaries with the arrays normally needed
for calculations.

```python
elj = ct.read_elj("o_iii", level_num=5)
aij = ct.read_aij("o_iii", level_num=5)
omij = ct.read_omij("o_iii")
```

Default compact fields:

```text
elj["level"]
elj["j_v"]
elj["g"]
elj["ej"]

aij["level1"]
aij["level2"]
aij["wavelength"]
aij["a_value"]
aij["aij"]

omij["level1"]
omij["level2"]
omij["temperature"]
omij["strength"]
```

Use `all_info=True` to include paths, references, terms/configurations, raw
scaled collision metadata, and extra table columns:

```python
elj_full = ct.read_elj("o_iii", all_info=True)
aij_full = ct.read_aij("o_iii", all_info=True)
omij_full = ct.read_omij("o_iii", all_info=True)
```

## Reading CHIANTI data

### Energy levels

```python
elj = ct.read_elj("o_iii", level_num=6)

print(elj["level"])
print(elj["j_v"])
print(elj["g"])
print(elj["ej"])  # cm^-1
```

### Transition probabilities

```python
aij = ct.read_aij("o_iii", level_num=6)

print(aij["level1"])
print(aij["level2"])
print(aij["wavelength"])
print(aij["a_value"])
print(aij["aij"])
```

Dense matrix convention:

```text
aij["aij"][lower - 1, upper - 1] = A(upper -> lower)
```

### Collision strengths

```python
import numpy as np

temperature = np.array([100.0, 158.5, 251.2, 398.1, 631.0])
omij = ct.read_omij("o_iii", temperature=temperature)

print(omij["level1"])
print(omij["level2"])
print(omij["temperature"])
print(omij["strength"])
```

`strength` has shape:

```text
n_transition x n_temperature
```

### AtomNeb-compatible collision layout

```python
omij = ct.read_omij_atomneb("o_iii")

print(omij["level1"][:5])
print(omij["level2"][:5])
print(omij["strength"][0])  # temperature pseudo-row
```

## CEL diagnostics and n-level calculations

`chianti-tools` provides PyNeb/pyEQUIB-like convenience functions.
The full example `examples/temperature_density_abundance_examples.py` uses this compact ion-name style.
It does not manually read `elj_data`, `omij_data`, `aij_data`, or H I recombination data; these are loaded internally when an ion name such as `"s_ii"` or `"o_iii"` is supplied.

### Temperature diagnostic

```python
temperature = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    upper_levels="1,2,1,3/",
    lower_levels="1,5/",
    level_num=5,
)
print("Electron Temperature:", temperature)
```

Equivalent wavelength shorthand:

```python
temperature = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    upper_wave="6731+6716",  # [S II] red doublet
    lower_wave="4069",       # [S II] auroral line
    level_num=5,
)
```

Compact wavelength-ratio expression:

```python
temperature = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    wave_ratio="(6731+6716)/4069",
    level_num=5,
)
```

### Density diagnostic

```python
density = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=7000.0,
    upper_levels="1,2/",
    lower_levels="1,3/",
    level_num=5,
)
print("Electron Density:", density)
```

Equivalent wavelength shorthand:

```python
density = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=7000.0,
    upper_wave="6731",
    lower_wave="6716",
    level_num=5,
)
```

Compact wavelength-ratio expression:

```python
density = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=7000.0,
    wave_ratio="6731/6716",
    level_num=5,
)
```

### CEL emissivity

```python
emis = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    atomic_levels="3,4/",
    level_num=5,
)
print("Emissivity(O III 5007):", emis)
```

Equivalent wavelength shorthand:

```python
emis = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    wave="5007",
    level_num=5,
)
```

To see the matched transition, request metadata:

```python
info = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    wave="5007",
    level_num=5,
    return_info=True,
)
print(info["value"])
print(info["matches"])
```

### Level populations

```python
pop = ct.calc_populations(
    "s_ii",
    temperature=10000.0,
    density=1000.0,
    level_num=5,
)
print(pop)
```

### Critical densities

```python
ncrit = ct.calc_crit_density(
    "s_ii",
    temperature=10000.0,
    level_num=5,
)
print(ncrit)
```

### CEL ionic abundance

`calc_abundance()` uses H I recombination data for Hβ.  If `h_i_aeff_data` is
omitted, it is read automatically with `rc.read_h_i_aeff()`.

```python
abundance = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    atomic_levels="3,4/",
    level_num=5,
)
print("N(O^2+)/N(H+):", abundance)
```

Equivalent wavelength shorthand:

```python
abundance = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    wave="5007",
    level_num=5,
)
```


The explicit level-string style remains available and is useful for fully
controlled or ambiguous cases.  Wavelength matches can also be inspected
directly:

```python
ct.match_wavelength("o_iii", 5007, level_num=5)
ct.match_wavelengths("s_ii", "6731+6716", level_num=5)
ct.match_wave_ratio("o_iii", "4363/(5007+4959)", level_num=5)
```


Additional PyNeb-inspired helpers are available for safer wavelength matching,
emissivity grids, ratio grids, and coupled temperature-density diagnostics:

```python
ct.print_transition("o_iii", "5007+4959", level_num=5)

em_grid = ct.calc_emissivity_grid(
    "o_iii",
    temperature=np.linspace(8000.0, 12000.0, 25),
    density=np.logspace(2.0, 5.0, 30),
    wave="5007",
    level_num=5,
)

ratio_grid = ct.calc_ratio_grid(
    "o_iii",
    temperature=np.linspace(8000.0, 12000.0, 25),
    density=np.logspace(2.0, 5.0, 30),
    wave_ratio="4363/(5007+4959)",
    level_num=5,
)

Te, ne = ct.calc_cross_temden(
    temp_ion="o_iii",
    temp_ratio=0.01,
    temp_wave_ratio="4363/(5007+4959)",
    dens_ion="s_ii",
    dens_ratio=1.506,
    dens_wave_ratio="6731/6716",
    temperature_init=10000.0,
    density_init=1000.0,
    temp_level_num=5,
    dens_level_num=5,
)
```

`ct.print_transition()` prints the selected transition, matched wavelength,
wavelength offset, and A-value. `ct.calc_cross_temden()` iterates between a
temperature diagnostic and a density diagnostic until both are self-consistent.
It pre-loads atomic data once per ion and chooses the diagnostic root closest to
the current iteration, which avoids spurious low-temperature roots in coupled
nebular diagnostics such as `[N II] 5755/6548` with `[S II] 6731/6716`.

Optional diagnostic-grid plotting example:

```bash
python examples/diagnostic_grid_plot.py
```

`diagnostic_grid_plot.py` requires Matplotlib (for example, `pip install matplotlib` or `pip install chianti-tools[plot]`) and uses `ct.calc_ratio_grid()`
to make diagnostic diagrams for `log10([O III] 4363/(5007+4959))` and `log10([S II] 6731/6716)`, with `log10(ne)` on the x-axis and `Te` on the y-axis.
The ratio-grid helper reuses each solved population vector for both lines in a ratio, but large grids still require one statistical-equilibrium solve per `(Te, ne)` point.
It writes `diagnostic_grid_plot.png` and `diagnostic_grid_overlay.png` in the current working directory.

### `print_ionic`

```python
ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
```

Explicit data style also remains available:

```python
elj = ct.read_elj("o_iii", level_num=5)
aij = ct.read_aij("o_iii", level_num=5)
omij = ct.read_omij("o_iii")
hi = rc.read_h_i_aeff()

ct.print_ionic(10000.0, 1000.0, elj, omij, aij, h_i_aeff_data=hi)
```


## CEL wavelength and energy helpers

Use `ct.get_wavelengths()` and `ct.get_energies()` to list available CHIANTI
collisional-excitation line wavelengths or equivalent photon energies without
running `ct.print_ionic()`.  The list is read from the CHIANTI `.wgfa`
transition data.  If `level_num` is supplied, only transitions within those
levels are returned.

```python
waves = ct.get_wavelengths("o_iii")
waves_5 = ct.get_wavelengths("o_iii", level_num=5)
waves_um = ct.get_wavelengths("o_iii", level_num=5, unit="um")
waves_cm = ct.get_wavelengths("o_iii", level_num=5, unit="cm")
energies_ev = ct.get_energies("o_iii", level_num=5)
energies_kev = ct.get_energies("o_iii", level_num=5, unit="keV")
```

The default wavelength unit is Angstrom. Supported wavelength/energy output
units are:

```text
A / Angstrom
um
cm
eV
keV
```

Use `return_info=True` to get transition metadata with lower/upper level
numbers and A-values:

```python
info = ct.get_wavelengths("o_iii", level_num=5, return_info=True)
print(info["wavelength"])
print(info["level1"])   # lower level
print(info["level2"])   # upper level
print(info["a_value"])
```

Aliases are also available:

```python
ct.available_wavelengths("o_iii", level_num=5)
ct.available_energies("o_iii", level_num=5)
```

See `examples/cel_wavelengths.py`.

## Built-in CEL diagnostics and common line lists

`chianti-tools` includes a small built-in registry of common CEL diagnostics and line labels.  These names are convenience aliases only; emissivities are still calculated from the selected CHIANTI data folder.

```python
import chianti_tools as ct

ct.list_diagnostics()
ct.get_diagnostic("[O III] 4363/(5007+4959)")

Te = ct.calc_temperature_diagnostic(
    "[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
)

ne = ct.calc_density_diagnostic(
    "[S II] 6731/6716",
    line_flux_ratio=1.506,
    temperature=10000.0,
)

# Equivalent compact form:
Te = ct.calc_temperature(
    diagnostic="[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
)

ne = ct.calc_density(
    diagnostic="[S II] 6731/6716",
    line_flux_ratio=1.506,
    temperature=10000.0,
)

ct.list_lines("o_iii")
ct.get_line("o_iii", 5007)
ct.get_line_label("o_iii", 5007)
ct.print_line_list("o_iii")
```


## Recombination data readers

The `rc` submodule reads ASCII/TEXT data from AtomNeb/rc2atomneb `rc_data`.

### H I and He II SH95

```python
hi = rc.read_h_i_aeff()             # default case B
hi_a = rc.read_h_i_aeff(case="a")

heii = rc.read_he_ii_aeff(case="b", atomneb_compatible=True)
```

Default H I compact fields:

```text
h_i_aeff_data["temperature"]
h_i_aeff_data["density"]
h_i_aeff_data["aeff"]
```

### He I sources

Available He I sources:

```text
PFSD13  default when available
PFSD12
S96
PPB91
```

Read the selected table:

```python
he_i = rc.read_he_i_aeff(source="PFSD13")
he_i = rc.read_he_i_aeff(source="PFSD12")
he_i = rc.read_he_i_aeff(source="S96")
he_i = rc.read_he_i_aeff(source="PPB91")
```

### Heavy-element recombination readers

```python
c_ii_rc_data = rc.read_c_ii_rc_data()
c_iii_rc_data = rc.read_c_iii_rc_data()
n_ii_rc_data, n_ii_rc_br = rc.read_n_ii_rc_data()
n_iii_rc_data = rc.read_n_iii_rc_data()
o_ii_rc_data, o_ii_rc_br = rc.read_o_ii_rc_data()
ne_ii_rc_data = rc.read_ne_ii_rc_data()
```

## Recombination-line emissivities and abundances

All recombination abundance functions use `Hβ = 100` by default.  Use
`hbeta_flux=` to change that normalization.

### He I

Wavelength style is preferred:

```python
temperature = 10000.0
density = 5000.0
he_i_4471_flux = 2.104

emiss_he_i = rc.calc_emiss_he_i_rl(
    temperature,
    density,
    wavelength=4471.50,
    he_i_source="PFSD13",
)

abund_he_i = rc.calc_abund_he_i_rl(
    temperature,
    density,
    wavelength=4471.50,
    line_flux=he_i_4471_flux,
    he_i_source="PFSD13",
)
```

The third positional argument may also be a wavelength:

```python
rc.calc_emiss_he_i_rl(temperature, density, 4471.50)
```

Legacy PFSD line numbers are preserved:

```python
rc.calc_emiss_he_i_rl(temperature, density, linenum=10)
rc.calc_emiss_he_i_rl(temperature, density, 10)
```

Choose the He I source:

```python
for source in ["PFSD13", "PFSD12", "S96", "PPB91"]:
    print(source, rc.calc_emiss_he_i_rl(
        temperature, density, wavelength=4471.50, he_i_source=source
    ))
```

### He II

`SH95` is the default He II source.

```python
he_ii_4686_flux = 135.833

emiss_he_ii = rc.calc_emiss_he_ii_rl(
    temperature,
    density,
    wavelength=4686,
    he_ii_source="SH95",
)

abund_he_ii = rc.calc_abund_he_ii_rl(
    temperature,
    density,
    line_flux=he_ii_4686_flux,
    wavelength=4686,
    he_ii_source="SH95",
)
```

The default call is equivalent to the SH95 4686 line:

```python
rc.calc_emiss_he_ii_rl(temperature, density)
```

PPB91 is available for explicitly tabulated `he_iii_aeff.dat` lines:

```python
rc.calc_emiss_he_ii_rl(
    temperature,
    density,
    wavelength=3203.17,
    he_ii_source="PPB91",
)
```

SH95 supports all hydrogenic He II transitions with `n_upper <= 25` through a
wavelength-to-transition mapper:

```python
rc.calc_emiss_he_ii_rl(
    temperature,
    density,
    wavelength=5412.0,
    he_ii_source="SH95",
)
```

### C, N, O, and Ne recombination lines

Concise auto-loading style:

```python
rc.calc_emiss_c_ii_rl(temperature, density, wavelength=6151.43)
rc.calc_abund_c_ii_rl(temperature, density, wavelength=6151.43, line_flux=0.028)

rc.calc_emiss_c_iii_rl(temperature, density, wavelength=4647.42)
rc.calc_abund_c_iii_rl(temperature, density, wavelength=4647.42, line_flux=0.107)

rc.calc_emiss_n_ii_rl(temperature, density, wavelength=4442.02)
rc.calc_abund_n_ii_rl(temperature, density, wavelength=4442.02, line_flux=0.017)

rc.calc_emiss_n_iii_rl(temperature, density, wavelength=4640.64)
rc.calc_abund_n_iii_rl(temperature, density, wavelength=4640.64, line_flux=0.245)

rc.calc_emiss_o_ii_rl(temperature, density, wavelength=4613.68)
rc.calc_abund_o_ii_rl(temperature, density, wavelength=4613.68, line_flux=0.009)

rc.calc_emiss_ne_ii_rl(temperature, density, wavelength=3777.14)
rc.calc_abund_ne_ii_rl(temperature, density, wavelength=3777.14, line_flux=0.056)
```

Explicit data style remains supported:

```python
c_ii = rc.read_c_ii_rc_data()
hi = rc.read_h_i_aeff()

emiss = rc.calc_emiss_c_ii_rl(
    temperature,
    density,
    wavelength=6151.43,
    c_ii_rc_data=c_ii,
)

abund = rc.calc_abund_c_ii_rl(
    temperature,
    density,
    wavelength=6151.43,
    line_flux=0.028,
    c_ii_rc_data=c_ii,
    h_i_aeff_data=hi,
)
```

## Available wavelength helpers

### He I

```python
waves = rc.get_he_i_wavelengths(source="PFSD13")
waves = rc.get_he_i_wavelengths(source="PFSD12")
waves = rc.get_he_i_wavelengths(source="S96")
waves = rc.get_he_i_wavelengths(source="PPB91")
```

Alias:

```python
waves = rc.available_he_i_wavelengths(source="PFSD13")
```

Metadata:

```python
info = rc.get_he_i_wavelengths("PFSD13", return_info=True)
print(info["linenum"])
print(info["wavelength"])
print(info["upper"])
print(info["lower"])
```

Map wavelength to legacy PFSD line number:

```python
linenum = rc.he_i_wavelength_to_linenum(4471.50)
```

### He II

```python
waves = rc.get_he_ii_wavelengths(source="SH95")
waves = rc.get_he_ii_wavelengths(source="PPB91")
```

Alias:

```python
waves = rc.available_he_ii_wavelengths(source="SH95")
```

Metadata:

```python
info = rc.get_he_ii_wavelengths("SH95", return_info=True)

print(info["wavelength"])
print(info["upper"])
print(info["lower"])
print(info["column"])
```

Map wavelength to SH95 transition:

```python
upper, lower = rc.he_ii_wavelength_to_transition(4686.0, source="SH95")
```

## Vectorized recombination calls

Wavelength-based recombination helpers accept Python lists or NumPy arrays and
return NumPy arrays.

### He I

```python
import numpy as np

waves = np.array([4471.50, 5875.66])
fluxes = np.array([2.104, 15.0])

emiss = rc.calc_emiss_he_i_rl(temperature, density, waves)
abund = rc.calc_abund_he_i_rl(
    temperature,
    density,
    wavelength=waves,
    line_flux=fluxes,
)
```

### He II

```python
emiss = rc.calc_emiss_he_ii_rl(
    temperature,
    density,
    wavelength=[4686.0, 3203.17, 6560.09],
    he_ii_source="SH95",
)
```

### Heavy-element recombination lines

```python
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

If both wavelength and line flux are arrays, they must have the same shape.



## Generic recombination dispatchers

The ion-specific recombination functions remain available, but v0.1.24 adds
generic dispatchers:

```python
rc.calc_emiss_rl("he_i", temperature, density, 4471.50)
rc.calc_emiss_rl("he_ii", temperature, density, 4686.0)
rc.calc_emiss_rl("c_ii", temperature, density, 6151.43)
rc.calc_emiss_rl("c_iii", temperature, density, 4647.42)
rc.calc_emiss_rl("n_ii", temperature, density, 4442.02)
rc.calc_emiss_rl("n_iii", temperature, density, 4640.64)
rc.calc_emiss_rl("o_ii", temperature, density, 4613.68)
rc.calc_emiss_rl("ne_ii", temperature, density, 3777.14)
```

Generic abundance calls:

```python
rc.calc_abund_rl("he_i", temperature, density, 4471.50, line_flux=2.104)
rc.calc_abund_rl("he_ii", temperature, density, 4686.0, line_flux=135.833)
rc.calc_abund_rl("c_ii", temperature, density, 6151.43, line_flux=0.028)
```

Generic wavelength discovery:

```python
rc.get_rl_wavelengths("he_i")
rc.get_rl_wavelengths("he_ii")
rc.get_rl_wavelengths("c_ii")
rc.get_rl_wavelengths("c_iii")
rc.get_rl_wavelengths("n_ii")
rc.get_rl_wavelengths("n_iii")
rc.get_rl_wavelengths("o_ii")
rc.get_rl_wavelengths("ne_ii")
```

The typo-compatible alias requested during development is also available:

```python
rc.get_rel_wavelengths("he_ii")
```

## Classical ICF and abundance-discrepancy helpers

`chianti_tools.icf` provides post-processing helpers for classical planetary-nebula ionization correction factors (ICFs).  These functions operate on ionic abundances that have already been derived relative to H+.  They do not replace the CEL/RL abundance solvers; they convert observed ionic abundances into approximate total elemental abundances.

The implemented default scheme is `"classic"`, the classical Kingsburgh & Barlow (1994, MNRAS, 271, 257) optical PN set, plus the Liu et al. (2000, MNRAS, 312, 585) chlorine prescription.  Modern model-grid ICFs such as Delgado-Inglada et al. (2014) are intentionally not included in this classical module.

The main implemented formulas include: `O/H = (O+ + O++) * (1 + He++/He+)^(2/3)` for the common optical oxygen case, optional high-ionization oxygen corrections using O3+ and/or N4+, `N/H = N+ * (O/O+)`, `Ne/H = Ne++ * (O/O++)`, and `Ne/H = 1.5 * (Ne++ + Ne4+)` when both Ne++ and Ne4+ are observed.  Sulphur uses `S/H = (S+ + S++) * [1 - (1 - O+/O)^3]^(-1/3)`; if only S+ is supplied, S++ is estimated from the Kingsburgh & Barlow Appendix A relation `S++ = S+ * [4.677 + (O++/O+)^0.433]` before applying the sulphur ICF.  Argon supports `Ar/H = (Ar++ + Ar3+ + Ar4+) / (1 - N+/N)`, the special `Ar/H = 1.87 * Ar++` case when only Ar++ is observed, and the rare only-Ar3+ case using `Ar/H = Ar3+ * (Ne/Ne++)`.  Carbon supports the common `C/H = C++ * (O/O++)` case plus the additional Kingsburgh & Barlow Appendix A cases for C+, C3+, C4+, He++, and N4+ when those ions are supplied.  Chlorine uses the Liu et al. (2000) prescription `Cl/H = Cl++ * (S/S++)`.

```python
import chianti_tools as ct
from chianti_tools import icf

ions = {
    "He+": 0.105,
    "He++": 0.004,
    "O+": 1.2e-5,
    "O++": 3.5e-4,
    "N+": 2.4e-6,
    "Ne++": 7.0e-5,
    "S+": 1.5e-7,
    "S++": 4.5e-6,
    "Ar++": 8.0e-7,
    "Ar3+": 2.0e-7,
    "Cl++": 1.0e-8,
    "C++": 2.2e-4,
}

O_H = icf.calc_element_abundance("O", ions)
N_H = icf.calc_element_abundance("N", ions)
Ne_H = icf.calc_element_abundance("Ne", ions)
S_H = icf.calc_element_abundance("S", ions)
Ar_H = icf.calc_element_abundance("Ar", ions)
Cl_H = icf.calc_element_abundance("Cl", ions)
C_H = icf.calc_element_abundance("C", ions)

print(O_H.value, O_H.icf, O_H.formula)
print(N_H.value, N_H.icf, N_H.formula)

# Classical ratios
print(icf.calc_n_over_o(ions=ions).value)
print(icf.calc_ne_over_o(ions=ions).value)
print(icf.calc_c_over_o(ions=ions).value)

# Abundance discrepancy factor
adf_o2 = ct.calc_adf(orl_abundance=7.0e-4, cel_abundance=3.5e-4)
print(adf_o2)
```

`calc_element_abundance()` returns an `ICFResult` object with transparent metadata:

```python
result = icf.calc_element_abundance("S", ions)
print(result.value)     # total S/H
print(result.icf)       # applied ICF
print(result.observed)  # observed ionic sum before ICF
print(result.formula)   # formula summary
print(result.note)      # additional context
```

Convenience functions are also exported at top level, for example `ct.calc_element_abundance(...)`, `ct.calc_total_abundances(...)`, `ct.calc_adf(...)`, and `ct.calc_log_adf(...)`.  See `examples/pn_icf_abundance_workflow.py`.



## Reddening/extinction unit

v0.1.24 adds:

```python
from chianti_tools import ext
```

The `ext` module provides a lightweight Reddening Unit with pyEQUIB-like names:

```python
ext.redlaw(wavelength, ext_law="GAL")
ext.redlaw_ccm(wavelength, rv=3.1)
ext.redlaw_gal(wavelength, rv=3.1)
ext.redlaw_gal2(wavelength)
ext.redlaw_jbk(wavelength)
ext.redlaw_fm(wavelength, rv=3.1)
ext.redlaw_smc(wavelength)
ext.redlaw_lmc(wavelength)
```

Deredden absolute fluxes:

```python
flux_dered = ext.deredden_flux(
    wavelength=6563.0,
    flux=1.0,
    m_ext=1.0,
    ext_law="GAL",
)
```

Deredden H-beta-relative fluxes:

```python
rel_dered = ext.deredden_relflux(
    wavelength=6563.0,
    relflux=286.0,
    m_ext=1.0,
    ext_law="GAL",
)
```

The same H-beta-relative correction is also available with a convenience
helper for nebular line lists:

```python
I_lambda = ext.deredden_intensity(
    wavelength=6563.0,
    flux=286.0,
    c_hbeta=1.0,
)
# I(lambda) = F(lambda) * 10**(c(Hbeta) * f(lambda))
```

For absolute observed fluxes, include the H-beta absolute correction with
``relative=False``:

```python
I_abs = ext.deredden_intensity(
    wavelength=6563.0,
    flux=1.0e-13,
    c_hbeta=1.0,
    relative=False,
)
# I(lambda) = F(lambda) * 10**(c(Hbeta) * (1 + f(lambda)))
```


Estimate the radio H-beta extinction from a 5 GHz radio free-free continuum flux
density and observed H-beta flux using the Milne & Aller (1975) relation:

```python
c_radio = ext.c_hbeta_from_radio_hbeta(
    s_5ghz_jy=0.10,
    hbeta_flux=1.0e-11,
    temperature=10000.0,
    he_abund=0.11,
    he2_fraction=0.0,
)
```

Here `s_5ghz_jy` is in Jy, `hbeta_flux` is in erg cm^-2 s^-1, `temperature` is in K, `he_abund = N(He)/N(H)`, and `he2_fraction = N(He++)/N(He)`.

Estimate c(Hbeta) from a Balmer ratio:

```python
c_hbeta = ext.c_hbeta_from_balmer(
    observed_ratio=4.0,
    intrinsic_ratio=2.86,
    wavelength_num=6563.0,
    wavelength_den=4861.0,
)
```

Convert between c(Hbeta) and E(B-V):

```python
ebv = ext.ebv_from_c_hbeta(c_hbeta)
c_hbeta = ext.c_hbeta_from_ebv(ebv)
```

Use H I recombination emissivities to compute a temperature- and density-dependent intrinsic Balmer decrement instead of a fixed value:

```python
from chianti_tools import ext, rc

T_e = 10000.0
n_e = 1000.0
observed_ha_hb = 4.0

j_halpha = rc.calc_emiss_h_i_rl(T_e, n_e, wavelength=6562.77)
j_hbeta = rc.calc_emiss_h_i_rl(T_e, n_e, wavelength=4861.33)
intrinsic_ha_hb = j_halpha / j_hbeta

c_hbeta = ext.c_hbeta_from_balmer(
    observed_ratio=observed_ha_hb,
    intrinsic_ratio=intrinsic_ha_hb,
    wavelength_num=6562.77,
    wavelength_den=4861.33,
)
```

The example `examples/reddening_extinction.py` prints both the common fixed `Halpha/Hbeta = 2.86` calculation and the SH95 H I case-B value from `rc.calc_emiss_h_i_rl(...)` for the chosen `T_e` and `n_e`.

The reddening law is normalized as:

```text
f(lambda) = A(lambda) / A(Hbeta) - 1
```

so `f(Hbeta) = 0`, and relative fluxes use:

```text
I(lambda) = F(lambda) * 10**(c(Hbeta) * f(lambda))
```

## Data-cleaning utilities

After downloading a full CHIANTI database, you can remove files not needed by
`chianti-tools` while keeping the atomic files needed by the readers:

```python
ct.clean_chianti_folder("/path/to/chianti")
```

The cleaning routine keeps:

```text
.elvlc
.wgfa
.scups
.splups
README_CHIANTI
VERSION
```

It does not remove content from the package `masterlist` directory.


## X-ray line and band helper examples

The `chianti_tools.xray` module contains lightweight helpers for X-ray line and band bookkeeping.  These helpers do not make AtomDB a package dependency; AtomDB/PyAtomDB arrays can be passed in by optional examples or user scripts.

A CHIANTI line coefficient can be converted to a local optically thin volume emissivity with `xray.line_volume_emissivity(...)`:

```python
from chianti_tools import xray

emissivity = xray.line_volume_emissivity(
    emissivity_coeff=1.0e-20,     # erg cm^3 s^-1 per ion per electron
    electron_density=1.0,         # cm^-3
    hydrogen_density=1.0,         # cm^-3
    abundance=4.9e-4,             # O/H
    ion_fraction=0.36,
)
```

For high-A H-like X-ray resonance lines, the ordinary n-level population solver may return a numerically tiny or zero upper-level population.  The helper `xray.chianti_coeff_for_pairs_with_coronal_fallback(...)` reports both the n-level coefficient and a coronal direct-excitation coefficient, then selects the larger coefficient for the comparison:

```python
pairs = [(1, 3, 18.9725), (1, 4, 18.9671)]  # CHIANTI lower, upper, wavelength
coeff, pop_coeff, direct_coeff = xray.chianti_coeff_for_pairs_with_coronal_fallback(
    "o_viii",
    temperature=3.0e6,
    density=1.0,
    pairs=pairs,
    level_num=80,
)
```

PyAtomDB line lists can be converted without importing PyAtomDB inside `chianti_tools`.  Pass the structured array returned by `CIESession.return_linelist()` to `xray.atomdb_linelist_energy_coeff(...)` after masking the rows you want:

```python
mask = xray.atomdb_linelist_mask(
    linelist,
    element=8,
    ion=8,
    lower_level=1,
    wavelength_min_A=18.967,
    wavelength_max_A=18.973,
)
coeff_atomdb = xray.atomdb_linelist_energy_coeff(linelist, mask=mask)
```

For binned spectra, use `xray.spectrum_band_coefficients(...)` to convert raw photon bins to energy coefficients and integrate them over named or custom bands:

```python
coeffs = xray.spectrum_band_coefficients(
    energy_keV,
    photon_spectrum,
    ["XRAY_0p5_2p0", "0.6-1.0"],
)
```

See `examples/xray_helpers.py` for a compact self-contained demonstration of these four helper paths.

## Validation examples and report

The validation examples are:

```bash
python examples/benchmark_chiantipy.py
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py
python examples/benchmark_atomdb.py
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

`benchmark_chiantipy.py` validates the optical/nebular solver against ChiantiPy using the same CHIANTI database.  It compares [S II] temperature, [S II] density, O III 5007 emissivity, and S II populations.  The O III comparison converts ChiantiPy emissivities to the `chianti-tools` coefficient convention with `4*pi/Ne`.


`benchmark_pyneb.py` is an optional PyNeb comparison for O III `print_ionic`-style output. It compares level populations, critical densities, and transition emissivity coefficients for `ct.print_ionic("o_iii", 10000, 1000, level_num=5)` against `pn.Atom("O", 3).printIonic(...)`. The script prints PyNeb's default O III atomic-data files; typical PyNeb defaults use `o_iii_atom_FFT04-SZ00.dat` and `o_iii_coll_SSB14.dat`, while chianti-tools uses the selected CHIANTI database. Differences in wavelengths, A-values, collision strengths, and emissivities should therefore be interpreted as atomic-data differences rather than a failure of the solver normalization. Very weak transitions may be zero in CHIANTI-style data and tiny nonzero in PyNeb's default dataset; this reflects atomic-data differences rather than a numerical failure.

`benchmark_pyequib.py` is an optional pyEQUIB/AtomNeb comparison for O III `print_ionic` output. It uses pyEQUIB plus AtomNeb FITS data, by default `atomic-data/chianti90` and SH95 H I recombination data from `atomic-data-rc`, and compares that output with `ct.print_ionic(...)`. Run it with `--base-dir /path/to/pyEQUIB/externals/atomneb` or set `ATOMNEB_BASE_DIR`/`PYEQUIB_ATOMNEB_BASE_DIR`. In this run, pyEQUIB uses AtomNeb FITS data from `atomic-data/chianti90`, while chianti-tools uses the selected CHIANTI folder directly. Therefore the comparison validates consistency of the solver and `print_ionic` bookkeeping, not identity of the underlying atomic datasets.

`benchmark_atomdb.py` is an optional PyAtomDB CIE/APEC validation example.  It compares H-like Ly-alpha line-list complexes, currently O VIII and Ne X, and also prints a broad-band CIE/APEC check.  AtomDB is used only in the example; `chianti_tools` itself does not depend on AtomDB/PyAtomDB.  NEI/APEC spectra are intentionally not used for this CHIANTI equilibrium comparison.

`benchmark_xstar.py` is a lightweight XSTAR wavelength/transition-identification benchmark.  It uses only the bundled CSV files `docs/validation/xstar_test_lines/xstar_o8_lya_lines.csv` and `docs/validation/xstar_test_lines/xstar_o7_triplet_lines.csv`, which were extracted from XSTAR `xout_lines1.fits` outputs.  The example compares XSTAR O VIII Ly-alpha and O VII triplet wavelengths with CHIANTI wavelengths from `ct.get_wavelengths(...)`; it does not compare absolute `emit_outward` values because XSTAR line outputs depend on the full model ionization balance, geometry, column density, gas density, and radiative transfer.  The XSTAR run and FITS-to-CSV commands used to create the CSV files are recorded in `docs/validation/xstar_test_lines/README.md`. The bundled CSV provenance records the exact XSTAR commands: `modelname='xstar_o7_xi15'` with `rlogxi=1.5` for the O VII triplet, and `modelname='xstar_o_ne_xi3'` with `rlogxi=3.0` for O VIII Ly-alpha.

`benchmark_cloudy.py` is a file-based Cloudy validation example. It reads the bundled Cloudy 17.02 and Cloudy 25.00 selected-line CSV files under `docs/validation/cloudy_o3_hydrogen/`, which were made from the included one-zone O III + H I input. The example compares robust line ratios such as Halpha/Hbeta, [O III] 5007/4959, and [O III] 4363/5007. Cloudy 17.02 reports CHIANTI v7.1.4 for some ionic emission data, while Cloudy 25.00 reports reprocessed CHIANTI 10.1 data. chianti-tools uses the selected CHIANTI folder directly, so this benchmark validates line-ratio scale and bookkeeping rather than exact identity of all atomic data or model emissivities.

A short interpretation of the current validation state is included in `docs/validation_report.md`.

## Sphinx documentation

Build HTML docs from the Sphinx directory:

```bash
cd docs/sphinx
make html
```

The documentation uses `sphinx-rtd-theme` when installed.


## H I recombination lines and wavelength/energy units

Version 0.1.36 adds H I recombination-line helpers alongside the existing He I,
He II, and heavy-element recombination-line functions. The default H I source is
Storey & Hummer (1995; `SH95`) case B, using `rc_SH95/h_ii_aeff_b.dat`; case A
uses `rc_SH95/h_ii_aeff_a.dat`.  PPB91 H I rows can also be used when the
corresponding `rc_PPB91/h_ii_aeff.dat` table is available in the local `rc_data`
tree.

```python
from chianti_tools import rc

# Read H I SH95 case-B data explicitly.
h_i_aeff_data = rc.read_h_i_aeff(case="b")

# H beta is the default H I line.
j_hbeta = rc.calc_emiss_h_i_rl(10000.0, 5000.0)

# Explicit H beta and H alpha wavelengths, in Angstrom.
j_hbeta = rc.calc_emiss_h_i_rl(10000.0, 5000.0, wavelength=4861.33)
j_halpha = rc.calc_emiss_h_i_rl(10000.0, 5000.0, wavelength=6562.8)

# Legacy-style convenience names.
j_hbeta = rc.calc_emiss_h_beta(10000.0, 5000.0)
j_halpha = rc.calc_emiss_h_alpha(10000.0, 5000.0)

# Generic recombination dispatcher.
j_hbeta = rc.calc_emiss_rl("h_i", 10000.0, 5000.0, 4861.33)

# PPB91, if an H I PPB91 table is present.
j_hbeta_ppb91 = rc.calc_emiss_h_i_rl(
    10000.0, 5000.0, wavelength=4861.33, h_i_source="PPB91"
)
```

The wavelength-list helpers now accept common wavelength and energy units.  The
default is Angstrom (`unit="A"` or `unit="Angstrom"`).  Other accepted units are
`"um"`, `"cm"`, `"eV"`, and `"keV"`.

```python
rc.get_h_i_wavelengths()                  # Angstrom, SH95 by default
rc.get_h_i_wavelengths(unit="um")          # micrometers
rc.get_h_i_wavelengths(unit="cm")          # centimeters
rc.get_h_i_wavelengths(source="PPB91")     # PPB91 wavelengths if available

rc.get_he_i_wavelengths(unit="um")
rc.get_he_ii_wavelengths(unit="keV")
rc.get_rl_wavelengths("h_i", unit="um")
rc.get_rl_wavelengths("he_ii", unit="eV")

rc.get_h_i_energies()                     # eV by default
rc.get_h_i_energies(unit="keV")
rc.get_he_i_energies(unit="eV")
rc.get_he_ii_energies(unit="keV")
rc.get_rl_energies("h_i")
```

`get_h_i_energies`, `get_he_i_energies`, `get_he_ii_energies`, and
`get_rl_energies` are convenience wrappers whose default unit is `"eV"`; they
also accept wavelength units such as `"A"`, `"um"`, and `"cm"` when an equivalent
wavelength list is desired.

### Multiple H I lines

The SH95 H I helper can also be used for other hydrogenic transitions in the
SH95 grid, not only H beta and H alpha.  For example:

```python
for label, wave in [
    ("H alpha", 6562.77),
    ("H beta", 4861.33),
    ("H gamma", 4340.47),
    ("H delta", 4101.74),
    ("P10", 9014.91),
]:
    upper, lower = rc.h_i_wavelength_to_transition(wave)
    emiss = rc.calc_emiss_h_i_rl(10000.0, 5000.0, wavelength=wave)
    print(label, upper, lower, emiss)
```

The example `examples/h_i_series_recombination.py` loops over selected Balmer
and Paschen lines, demonstrates vectorized H I emissivity calls, and prints the
corresponding wavelength/energy helper outputs.


## Examples

The `examples/` directory includes:

```text
download_data.py
roots_and_available_data.py
read_o3.py
atomneb_compatible_omij.py
diagnostics_o3.py
equib_like_diagnostics.py
temperature_density_abundance_examples.py
simple_recombination.py
equib_like_recombination.py
vectorized_recombination.py
he_i_wavelength_linenum.py
he_wavelength_sources.py
h_i_recombination.py
python examples/generic_recombination_dispatch.py
python examples/reddening_extinction.py
python examples/benchmark_chiantipy.py
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py
python examples/benchmark_atomdb.py
python examples/xray_helpers.py
```

Run, for example:

```bash
python examples/download_data.py
python examples/equib_like_diagnostics.py
python examples/simple_recombination.py
python examples/vectorized_recombination.py
python examples/he_wavelength_sources.py
python examples/h_i_recombination.py
h_i_recombination.py
python examples/generic_recombination_dispatch.py
python examples/reddening_extinction.py
python examples/benchmark_chiantipy.py
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py
python examples/benchmark_atomdb.py
python examples/xray_helpers.py
```

## v0.1.25 recombination-source fixes

This release fixes the generic RL dispatch for C III, N III, and O II benchmark examples.

- `C III` now reads PPB91 `c_iv_aeff.dat` by default, matching the pyEQUIB `atom='c', ion='iv'` example.
- `N III` now reads PPB91 `n_iv_aeff.dat` by default, matching the pyEQUIB `atom='n', ion='iv'` example.
- PPB91 branching-ratio parsing now uses the pyEQUIB/AtomNeb convention: He I uses the final numeric branch column, while C/N/O/Ne PPB91 rows use the intermediate branch column.
- C III, N III, and O II emissivity/abundance helpers now accept `source=` plus ion-specific source keywords.

Examples:

```python
rc.calc_emiss_rl("c_iii", temperature, density, 4647.42)
rc.calc_emiss_rl("n_iii", temperature, density, 4640.64)
rc.calc_emiss_rl("o_ii", temperature, density, 4613.68)

rc.calc_emiss_c_iii_rl(temperature, density, 4647.42, source="PPB91")
rc.calc_emiss_n_iii_rl(temperature, density, 4640.64, source="PPB91")
rc.calc_emiss_o_ii_rl(temperature, density, 4613.68, source="pyEQUIB")
rc.calc_emiss_o_ii_rl(temperature, density, 4613.68, source="rc_collection")
```

The default O II source in the generic dispatcher is the pyEQUIB-compatible benchmark path for the documented example line; `source="rc_collection"` uses the direct collection formula.


Note for `examples/benchmark_atomdb.py`: this is a CIE/APEC benchmark using PyAtomDB as an optional example-only dependency. The line-list comparison now includes H-like O VIII Ly-alpha and Ne X Ly-alpha complexes. AtomDB `CIESession.return_linelist` rows are filtered to the selected element/ion and ground-state decays; lower-ion satellite/blend rows in the same wavelength intervals are excluded. For O VIII, AtomDB has two selected line-list components while CHIANTI finds three wavelength-matched components, so the example reports both the full CHIANTI complex and the subset matching the AtomDB upper levels. H-like X-ray resonance lines can have very large A-values, so the example prints the n-level population-solver coefficient, the coronal direct-excitation coefficient, and the selected CHIANTI coefficient used for the comparison. The example also includes a broad-band CIE/APEC check; AtomDB bands are full line+continuum bands, while CHIANTI band sums include only the selected Ly-alpha complexes. NEI/APEC spectra are intentionally not used for this CHIANTI comparison.


