# chianti-tools

`chianti-tools` reads raw CHIANTI atomic data, solves compact n-level atoms,
computes collisionally excited line (CEL) and recombination-line (RL)
emissivities, and provides PyNeb/pyEQUIB-style diagnostics, validation examples,
extinction utilities, X-ray helpers, and classical ICF post-processing. It also provides ionization equilibrium, radiative heating and cooling, spherical radial and bounded 3D direct transfer, and optically thin and partially optically thick hybrid PIE+CIE post-processing of HD/MHD simulations. Global, self-consistent full-native 3D transfer remains under development.

```python
import chianti_tools as ct
from chianti_tools import rc, ext, icf
```

## 1. Installation and Data Setup

### 1.1 Installing chianti-tools

Install from PyPI (when a matching release is published):

```bash
python -m pip install chianti-tools
python -m pip install "chianti-tools[synth,plot]"
```

From the source tree:

```bash
pip install .
```

Default source builds compile C++ CEL, C++ PIE, and Fortran CEL using GNU Make, C++17 and GNU Fortran in an isolated temporary stage. Set `CHIANTI_TOOLS_NATIVE=required` (the default) or `CHIANTI_TOOLS_NATIVE=off` for a Python-only build. See the README for Linux, macOS and MinGW-w64 UCRT64 prerequisites.

#### Native runtime diagnostics

Check compiled backend status with:

```python
import chianti_tools as ct
print(ct.compiled_backend_status())
```

A compiled backend is considered usable only if its shared library exists, loads on the current machine, and exposes all required symbols. This catches stale `.so` files copied from another computer or built for an incompatible compiler/runtime.

The optional AMR synthesis backend is a separate manual GNU Make build on qualified Linux systems:

```bash
make -C src/chianti_tools/cpp synth OPENMP=1
python -c "from chianti_tools import synth; print(synth.native_synth_status())"
```

The standard native wheels build the three CEL/PIE libraries, not the optional AMR synthesis library.

#### Pure-Python opt-out install

The default source installation builds all three compiled backends. Users who intentionally want a pure-Python install can opt out explicitly:

```bash
CHIANTI_TOOLS_NATIVE=off pip install .
```

For a public PyPI source install, force source mode so the environment variable is honored:

```bash
CHIANTI_TOOLS_NATIVE=off pip install --no-binary chianti-tools chianti-tools
```

Windows shell examples:

```powershell
# PowerShell
$env:CHIANTI_TOOLS_NATIVE = "off"
pip install --no-binary chianti-tools chianti-tools
```

```batch
REM Command Prompt
set CHIANTI_TOOLS_NATIVE=off
pip install --no-binary chianti-tools chianti-tools
```

A skipped-backend install still supports pure-Python functionality such as recombination-line emissivities and abundances, vectorized RL MC, ICF/ADF sample propagation, table utilities, extinction helpers, and He I temperature diagnostics. It does not provide `diag_solver="cpp_fast"`, `diag_solver="f90_fast"`, `pop_solver="cpp_fast"`, or `pop_solver="f90_fast"`; explicit requests for those compiled solvers raise a clear error.

Prebuilt wheels, when available, are installed as-is by pip. The skip variable affects source builds; it does not remove compiled libraries from a wheel that already contains them.

For development (strict editable link tree; reinstall after native code changes or adding modules; keep the build directory):

```bash
pip install -e ".[dev]"
```

Optional plotting examples use Matplotlib:

```bash
pip install chianti-tools[plot]
```

### 1.2 CHIANTI data: full vs cleaned/minimal database

Cleaned downloads preserve the complete `abundance/` directory and nested `.abund` references as of v0.5.7. Restore any tables removed by older downloads before using `synth.Composition.from_chianti()`.

`chianti-tools` can work directly from raw CHIANTI directory trees.  The core CEL readers need only the level, radiative transition, and collision-strength files used by the n-level solver.  A cleaned/minimal database is sufficient for legacy CEL diagnostics only, while external packages such as ChiantiPy require the full uncleaned CHIANTI tree.

| Data source | Level file | A-value file | Collision file |
|---|---|---|---|
| CHIANTI 6/7 | `.elvlc` | `.wgfa` | `.splups` |
| Original CHIANTI 8/9/10/11 | `.elvlc` | `.wgfa` | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.elvlc` | `.wgfa` | `.splups` |

The CHIANTI cleaning utility keeps the files needed by the current direct-data workflow:

```text
.elvlc
.wgfa
.scups
.splups
README_CHIANTI
VERSION
ioneq/chianti.ioneq
masterlist/
abundance/
```

The complete `abundance/` and `masterlist/` directories are preserved starting in v0.5.7, including original references. The `ioneq` folder is not deleted when `ioneq/chianti.ioneq` is present.  The
cleaner preserves that file for CIE ion-fraction workflows and removes other
files or subfolders inside `ioneq`.

A cleaned/minimal CHIANTI folder is sufficient for legacy CEL diagnostics, but not for the full PIE/NEI development workflow or ChiantiPy.  ChiantiPy needs a full, uncleaned CHIANTI tree with files such as `ip/chianti.ip`, abundance tables, and ionization-potential tables.  Use a full database for `examples/benchmark_chiantipy.py`.

### 1.3 Recombination rc_data

Recombination-line calculations use AtomNeb/rc2atomneb-style tables from the
version-pinned supplementary data release:

```python
import chianti_tools as ct
from chianti_tools import rc

ct.download_rc()      # base data, including the compact Case-B optical O II cache
ct.download_rc_oii()  # optional full Storey et al. (2017) O II Cases A, B, C
# The same functions are available as rc.download_rc() and rc.download_rc_oii().
```

The base archive includes `rc_o_iii_SSB17/OIIlines_ABC_ORL_b`. The optional
archive adds the original CDS/VizieR VI/150 `OIIlines_ABC` table to the same
directory, without duplicating the cache. Use `o_ii_source="SSB17_full"` for
the full table. The small `OIIlines_ABC.txt` is a parser-test fixture only.
The default download source is Zenodo, not the live GitHub or CDS server.

### 1.4 Datapath file and environment variables

Downloaded data roots are saved in the package `datapath` file so later imports
can find them automatically.  The default locations are:

```text
chianti-tools/chianti
chianti-tools/rc_data
chianti-tools/hydrogenic_data  (optional RT)
chianti-tools/heliumlike_data  (optional reference)
chianti-tools/cloudy_data  (legacy optional RT)
```

Interactive imports can offer to download missing data.  Disable interactive
prompts in scripts, tests, and batch jobs with:

```bash
export CHIANTI_TOOLS_NO_PROMPT=1
```

Environment variables can override roots in examples:

```bash
export CHIANTI_ROOT=/path/to/chianti
export RC_ROOT=/path/to/rc_data
```

You can also set roots in Python, but example files keep these lines commented
so they do not overwrite saved datapath settings:

```python
# ct.set_root("/path/to/chianti")
# rc.set_rc_root("/path/to/rc_data")
```

### 1.5 Updating CHIANTI data

Download or update CHIANTI data:

```python
ct.download_chianti()  # qualified CHIANTI 11.0.2, full tree
ct.download_chianti("10", overwrite=True)
ct.update_chianti()  # reinstall qualified 11.0.2
ct.update_chianti(version="latest")  # explicitly opt into latest
```

In interactive sessions, the downloader asks where to place the data. The complete tree is preserved without a cleaning prompt by default. Use `clean=True` for a reduced diagnostics-only tree, or `clean=None` to ask.

### 1.6 Supplementary atomic and recombination-line data

The external dataset **chianti-tools: Supplementary Atomic and Recombination-Line Data**
is independently versioned. The installers pin release 1.0.0,
[version DOI 10.5281/zenodo.25700590](https://doi.org/10.5281/zenodo.25700590).
The [concept DOI](https://doi.org/10.5281/zenodo.25700589) identifies the
collection across versions; it is not used as a mutable download target.

| Archive | Approximate download | Purpose |
|---|---:|---|
| `hydrogenic_data.tar.gz` | 11.29 MB | Six hydrogenic tables |
| `heliumlike_data.tar.gz` | 2.91 MB | Six helium-like reference tables |
| `rc_data.tar.gz` | 7.83 MB | Base recombination-line tables and optical O II cache |
| `rc_oii.tar.gz` | 29.95 MB | Complete SSB17 O II coefficient source |

```python
import chianti_tools as ct

ct.download_hydrogenic_data()
ct.download_heliumlike_data()
ct.download_rc()
ct.download_rc_oii()
```

Each download is independent. The installers check pinned archive size and
SHA-256, safely extract regular files, and validate the included checksum
manifest. Data citations, formats and provenance are documented in the
archive READMEs. No external archives are bundled in the Python distribution.
Explicit `archive="/path/to/archive.tar.gz"` enables offline installation
with the same integrity checks. Existing compatible data are reused; conflicting
files require explicit `overwrite=True`. Installing the two recombination
archives in either order preserves the other archive's data.

Configure existing data with `ct.set_hydrogenic_root(...)`,
`ct.set_heliumlike_root(...)` and `rc.set_rc_root(...)`. Sequence roots are
resolved from explicit configuration, `CHIANTI_TOOLS_HYDROGENIC_DATA` or
`CHIANTI_TOOLS_HELIUMLIKE_DATA`, saved datapath entries and the conventional
directories. Compatible previously installed Cloudy sequence tables remain
usable. Use `ct.hydrogenic_data_path(name)` or
`ct.heliumlike_data_path(name)` for verified member paths.

```python
from chianti_tools.rt import hydrogenic_data
rr = hydrogenic_data.read_rr(ct.hydrogenic_data_path("h_iso_recomb.dat"), sequence="H")
```

CLI equivalents are `chianti-tools download-hydrogenic`,
`download-heliumlike`, `download-rc` and `download-rc-oii` (each supports
`--archive`). Noninteractive jobs never download implicitly; set
`CHIANTI_TOOLS_NO_PROMPT=1` to suppress interactive offers.
The historical `ct.download_cloudy_data()` and `ct.cloudy_data_path()`
remain available for explicit legacy workflows requiring the larger C25.00
inventory. There is no need to download the approximately 1 GB Cloudy
release for the new hydrogenic workflow.

These interfaces concern acquisition and provenance, not new scientific
qualification. The helium-like data are reference tables; they do not
establish a new helium-like emission or ionization solver. Existing
scope-specific physical qualifications and the separate atomic tables in
`atomic/` are unchanged.

## 2. Quick Start

### 2.1 Set/check data roots

Usually no explicit root call is needed if `datapath` is configured.  To inspect
or override roots:

```python
import chianti_tools as ct
from chianti_tools import rc

# ct.set_root("../chianti")
# rc.set_rc_root("../rc_data")
```

### 2.2 Compute a CEL emissivity

This example computes the volume-emissivity coefficient for the [O III] 5007 Angstrom collisionally excited line at a specified electron temperature and density. The `wave` argument asks `chianti-tools` to match the requested wavelength to the closest CHIANTI transition within the selected `level_num` model, so users do not need to write the explicit level string for common lines.

```python
j5007 = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    wave="5007",
    level_num=5,
)
print("[O III] 5007 emissivity:", j5007)
```

```{literalinclude} ../generated/quickstart_cel_emissivity_oiii_5007.txt
:language: text
```

### 2.3 Compute a recombination-line emissivity

Recombination-line helpers live in `chianti_tools.rc` and use the installed `rc_data` tables. The H beta and He II 4686 examples below demonstrate the common scalar API: provide temperature, density, and a wavelength, and the function returns the interpolated effective-emissivity coefficient for that recombination line.

```python
hbeta = rc.calc_emiss_h_i_rl(10000.0, 1000.0, wavelength=4861.33)
heii4686 = rc.calc_emiss_he_ii_rl(10000.0, 1000.0, wavelength=4686.0)
print("H-beta emissivity:", hbeta)
print("He II 4686 emissivity:", heii4686)
```

```{literalinclude} ../generated/quickstart_rl_emissivities_hbeta_heii4686.txt
:language: text
```

### 2.4 Compute Te, ne, and abundance from common diagnostics

This short workflow combines the diagnostic registry with the abundance solver. First the [O III] auroral-to-nebular ratio gives an electron temperature, then the [S II] doublet gives an electron density, and finally the [O III] 5007 line intensity is converted to an O++/H+ abundance using those physical conditions.

```python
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

opp = ct.calc_abundance(
    "o_iii",
    temperature=Te,
    density=ne,
    line_flux=1200.0,
    wave="5007",
    level_num=5,
)
print("Te([O III]):", Te)
print("ne([S II]):", ne)
print("O++/H+:", opp)
```

```{literalinclude} ../generated/quickstart_diagnostics_abundance.txt
:language: text
```

## 3. Collisionally Excited Lines: CELs

### 3.1 Reading CHIANTI atomic data

Flexible ion names are supported, for example `"O III"`, `"o iii"`, `"o_iii"`, `"O-III"`, `"OIII"`, and `"o3"`.  The compact readers return the arrays normally needed for CEL diagnostics and emissivity calculations.

```python
elj = ct.read_elj("o_iii", level_num=5)
aij = ct.read_aij("o_iii", level_num=5)
omij = ct.read_omij("o_iii")
```

The compact dictionaries include the commonly used fields:

```text
elj["level"], elj["j_v"], elj["g"], elj["ej"]
aij["level1"], aij["level2"], aij["wavelength"], aij["a_value"], aij["aij"]
omij["level1"], omij["level2"], omij["temperature"], omij["strength"]
```

Use `all_info=True` to include paths, references, terms/configurations, raw scaled collision metadata, and extra table columns:

```python
elj_full = ct.read_elj("o_iii", all_info=True)
aij_full = ct.read_aij("o_iii", all_info=True)
omij_full = ct.read_omij("o_iii", all_info=True)
```

The dense A-value matrix follows the convention:

```text
aij["aij"][lower - 1, upper - 1] = A(upper -> lower)
```

The AtomNeb-compatible collision layout is also available when validating against pyEQUIB/AtomNeb workflows:

```python
omij_atomneb = ct.read_omij_atomneb("o_iii")
```

### 3.2 n-level populations and critical densities

The n-level solver computes statistical-equilibrium level populations for an ion at a chosen temperature and density. Critical densities and `print_ionic` summaries use the same atomic data and are useful for checking whether a line is in the low-density or high-density regime before interpreting diagnostics.

```python
pops = ct.calc_populations("o_iii", temperature=10000.0, density=1000.0, level_num=5)
ncrit = ct.calc_crit_density("o_iii", temperature=10000.0, level_num=5)
```

The printed ionic summary is generated from the tagged LaTeX listing by `docs/generate_doc_outputs.py`:

```python
ct.print_ionic("o_iii", 10000.0, 1000.0, level_num=5)
```

```{literalinclude} ../generated/print_ionic_oiii.txt
:language: text
```

### 3.3 CEL emissivities

Level strings remain supported:

```python
j5007 = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    atomic_levels="3,4/",
    level_num=5,
)
print("[O III] 5007 emissivity from level string:", j5007)
```

```{literalinclude} ../generated/cel_emissivity_oiii_5007_level_string.txt
:language: text
```

The wavelength form is usually simpler:

```python
j5007 = ct.calc_emissivity("o_iii", 10000.0, 5000.0, wave="5007", level_num=5)
print("[O III] 5007 emissivity from wavelength:", j5007)
```

```{literalinclude} ../generated/cel_emissivity_oiii_5007_wavelength.txt
:language: text
```

### 3.4 Wavelength and energy helpers

The CEL wavelength/energy helpers list the radiative transitions available for an ion after the selected CHIANTI data and `level_num` limit have been applied. They are useful for interactive line discovery, checking unit conversions, and selecting wavelengths for the wavelength-based emissivity and diagnostic APIs.

```python
ct.get_wavelengths("o_iii", level_num=5)
ct.get_wavelengths("o_iii", level_num=5, unit="um")
ct.get_wavelengths("o_iii", level_num=5, unit="keV")
ct.get_energies("o_iii", level_num=5)  # eV by default
```

The `available_*` names are aliases retained for discoverability and for users who think of these as line-list availability queries:

```python
ct.available_wavelengths("o_iii", level_num=5)
ct.available_energies("o_iii", level_num=5, unit="keV")
```

Both families use Angstrom wavelengths by default. Accepted spectral units include `"A"`/`"Angstrom"`, `"um"`, `"cm"`, `"eV"`, and `"keV"` where the conversion is physically meaningful.

### 3.5 Wavelength matching and transition reports

These helpers translate user-facing wavelengths and wavelength-ratio expressions into the underlying CHIANTI transitions. They are useful for verifying which line was selected, debugging ambiguous blends, and recording matched transitions in reproducible analysis logs.

```python
ct.match_wavelength("o_iii", 5007, level_num=5)
ct.match_wavelengths("s_ii", "6731+6716", level_num=5)
ct.match_wave_ratio("o_iii", "4363/(5007+4959)", level_num=5)
```

The printable transition report is generated from the tagged LaTeX listing by `docs/generate_doc_outputs.py`:

```python
ct.print_transition("o_iii", "5007+4959", level_num=5)
```

```{literalinclude} ../generated/print_transition_oiii_5007_4959.txt
:language: text
```

For wavelength-based calculations, `return_info=True` returns both the value and
matched transitions.

### 3.6 Built-in CEL line lists

The built-in CEL line list provides familiar optical/IR line labels and approximate
reference wavelengths. It is useful for discovering common lines and for checking
which label corresponds to a wavelength such as 5007. Calculations still use the
selected CHIANTI `.wgfa` wavelengths and transition probabilities, so the line list
is a convenience catalog rather than a replacement for the CHIANTI atomic data.

```python
ct.list_lines("o_iii")             # all built-in O III CEL entries
ct.get_line("o_iii", 5007)        # closest built-in entry near 5007 A
ct.get_line_label("o_iii", 5007)  # e.g. a familiar O III 5007 label
```

The printable line-list report is generated from the tagged LaTeX listing by `docs/generate_doc_outputs.py`:

```python
ct.print_line_list("o_iii")       # readable table for interactive use
```

```{literalinclude} ../generated/print_line_list_oiii.txt
:language: text
```

### 3.7 Built-in CEL diagnostic definitions

Common nebular diagnostics are available by name. These definitions map a readable
label such as `[O III] 4363/(5007+4959)` to the ion name and wavelength ratio used
by the lower-level diagnostic solvers. This avoids retyping the same line ratios in
scripts and makes examples closer to PyNeb-style workflows while keeping the syntax
simple.

```python
ct.list_diagnostics()
ct.get_diagnostic("[O III] 4363/(5007+4959)")
```

Convenience wrappers choose the correct ion and diagnostic type from the built-in
definition:

```python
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
```

The same diagnostic names can also be passed directly to `ct.calc_temperature()`
and `ct.calc_density()`:

```python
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
```

For faster exploratory work, temperature and density diagnostics accept a
pyEQUIB-style coarse-to-fine root search through `diag_solver="equib"`.  The
older robust logarithmic-grid search remains available as `diag_solver="grid"`.
The `solver="equib"` keyword is also accepted as an alias for `diag_solver`.  The
CEL backend is controlled separately with `pop_solver`. Supported values
are `"numpy"`, `"auto"`, and `"cpp"`. The optional C++ shared-library backend
is used by `pop_solver="cpp"` when `libctcel.so` has been built, while
`pop_solver="auto"` uses the validated C++ fast backend for MC abundance work; explicit compiled solver requests raise an error if the backend is missing or incompatible.  Fast C++ diagnostic loops are available with `diag_solver="cpp_fast"` when
`libctcel.so` has been built.  This moves the coarse-to-fine diagnostic loop,
repeated population solves, and line-ratio evaluations into C++ for supported
fixed-temperature density diagnostics and temperature diagnostics.  The older
`diag_solver="cpp"` spelling is retained for the v0.1.96 density-only C++ path.

```python
Te_fast = ct.calc_temperature(
    diagnostic="[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
    diag_solver="equib",
    pop_solver="numpy",
)

ne_cpp = ct.calc_density(
    diagnostic="[S II] 6731/6716",
    line_flux_ratio=1.3,
    temperature=10000.0,
    diag_solver="cpp_fast",
    pop_solver="auto",
)

Te_f90 = ct.calc_temperature(
    diagnostic="[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
    diag_solver="f90_fast",
    pop_solver="auto",
)
```

Build the optional C++ shared library with `./build_lib.sh` or `make` in
`src/chianti_tools/cpp` before using explicit `pop_solver="cpp"`,
`diag_solver="cpp"`, or `diag_solver="cpp_fast"`. Build the optional Fortran90
shared library with `make` in `src/chianti_tools/f90` before using
`pop_solver="f90"` or `diag_solver="f90_fast"`.

Recommended solver choices are:

- for deterministic single diagnostics, `diag_solver="equib"` is usually sufficient;
- for Monte Carlo uncertainty propagation, `diag_solver="cpp_fast"` is recommended;
- the Fortran90 backend is retained as an independent compiled validation backend.

### 3.8 Temperature diagnostics

Temperature diagnostics solve for `Te` at a fixed density by matching an observed
line ratio. The most compact form is the wavelength-ratio syntax. For example,
`4363/(5007+4959)` is the standard [O III] auroral-to-nebular temperature ratio.

```python
Te = ct.calc_temperature(
    "o_iii",
    line_flux_ratio=0.01,
    density=1000.0,
    wave_ratio="4363/(5007+4959)",
    level_num=5,
)
```

A named diagnostic gives the same calculation with a built-in definition:

```python
Te = ct.calc_temperature(
    diagnostic="[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
)
```

The older numerator/denominator syntax remains available and is useful when the
observed ratio is naturally described as one summed group divided by another:

```python
Te = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    upper_wave="6731+6716",
    lower_wave="4069",
    level_num=5,
)
```

For full control, the original level-string interface is still supported:

```python
Te = ct.calc_temperature(
    "s_ii",
    line_flux_ratio=10.753,
    density=2550.0,
    upper_levels="1,2,1,3/",
    lower_levels="1,5/",
    level_num=5,
)
```

Auroral recombination excitation can add a non-CEL contribution to some
commonly used temperature lines.  `calc_temperature` can subtract the
Liu et al. (2000)-style recombination contribution before solving the CEL
temperature by using `recombination_correction="liu2000"`.  The supported
auroral corrections are:

- `[N II] 5755`, using an ORL `N2+/H+` abundance;
- `[O II] 7320+7330`, using an ORL `O2+/H+` abundance;
- `[O III] 4363`, using an ORL `O3+/H+` abundance when available.

The correction formula uses an ORL temperature through `t = Te(ORL)/10000` and
returns the recombination contribution on the same scale as `I(Hbeta)`.  The
most robust interface is to pass individual `line_fluxes`, because the auroral
flux can then be corrected before the diagnostic ratio is formed:

```python
Te_nii_rc = ct.calc_temperature(
    "n_ii",
    line_fluxes={"5755": 8.0, "6548": 120.0, "6584": 360.0},
    density=5000.0,
    wave_ratio="5755/(6548+6584)",
    level_num=5,
    recombination_correction="liu2000",
    recombination_temperature=8000.0,
    recombination_abundance=1.0e-4,  # N2+/H+ from N II ORLs
    recombination_hbeta_flux=100.0,
)

Te_oii_rc = ct.calc_temperature(
    "o_ii",
    line_fluxes={"7320": 4.0, "7330": 3.0, "3726": 80.0, "3729": 60.0},
    density=5000.0,
    wave_ratio="(7320+7330)/(3726+3729)",
    level_num=5,
    recombination_correction="liu2000",
    recombination_temperature=8000.0,
    recombination_abundance=3.0e-4,  # O2+/H+ from O II ORLs
    recombination_hbeta_flux=100.0,
)

Te_oiii_rc = ct.calc_temperature(
    "o_iii",
    line_fluxes={"4363": 12.0, "5007": 900.0, "4959": 300.0},
    density=5000.0,
    wave_ratio="4363/(5007+4959)",
    level_num=5,
    recombination_correction="liu2000",
    recombination_temperature=8000.0,
    recombination_abundance=1.0e-4,  # O3+/H+ if available
    recombination_hbeta_flux=100.0,
)
```

A runnable example covering all three corrections is provided in:

```bash
python examples/auroral_recombination_temperature_corrections.py
```

### 3.9 Density diagnostics

Density diagnostics solve for `ne` at a fixed temperature. The [S II] doublet is a
common example; the observed ratio below is interpreted as `F(6731)/F(6716)`.

```python
ne = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=10000.0,
    wave_ratio="6731/6716",
    level_num=5,
)
```

The same calculation can be written using the built-in diagnostic registry:

```python
ne = ct.calc_density(
    diagnostic="[S II] 6731/6716",
    line_flux_ratio=1.506,
    temperature=10000.0,
)
```

The explicit numerator/denominator and level-string interfaces remain available
for custom diagnostics:

```python
ne = ct.calc_density(
    "s_ii",
    line_flux_ratio=1.506,
    temperature=7000.0,
    upper_wave="6731",
    lower_wave="6716",
    level_num=5,
)
```

### 3.10 Line-flux-level Monte Carlo diagnostics

For uncertainty propagation, diagnostic functions can accept individual line fluxes instead of a precomputed ratio.  When `error_method="mc"` is used, `chianti-tools` samples the line fluxes first, forms the diagnostic ratio for each draw, and then solves the temperature or density.  This is preferred over perturbing a precomputed ratio because it preserves numerator/denominator sums, asymmetric line errors, and later blend or reddening uncertainty models.

```python
Te_dist = ct.calc_temperature(
    "o_iii",
    density=1800.0,
    wave_ratio="4363/(4959+5007)",
    line_fluxes={
        "4363": (15.2, 0.8),
        "4959": (430.0, 10.0),
        "5007": (1280.0, 25.0),
    },
    error_method="mc",
    nsample=1000,
    diag_solver="cpp_fast",
)

ne_dist = ct.calc_density(
    "s_ii",
    temperature=Te_dist,
    wave_ratio="6731/6716",
    line_fluxes={
        "6731": (85.0, 5.0),
        "6716": (64.0, 4.0),
    },
    error_method="mc",
    nsample=1000,
)
```

The returned `DiagnosticResult` stores the median value, percentile uncertainties, the nominal ratio, and optionally the Monte Carlo samples.  By default, Monte Carlo diagnostics use `sample_distribution="normal"` and `ci=68`, corresponding to Gaussian line-flux errors and the central 68% interval (16th, 50th, and 84th percentiles).  Use `sample_distribution="uniform"` to sample uniformly between `value - err_minus` and `value + err_plus`, and use `ci=90` for the central 90% interval (5th, 50th, and 95th percentiles).  If a `DiagnosticResult` is supplied as the fixed temperature or density of another diagnostic, its samples are propagated into the next calculation.  For Monte Carlo diagnostics, the default solver is `diag_solver="cpp_fast"`; this requires a validated compiled C++ backend and raises a clear error if the backend is missing or incompatible.  Use `diag_solver="equib"` explicitly for the pure-Python reference path.

Use `examples/benchmark_diagnostic_monte_carlo.py` to compare the pure-Python MC path with the optional compiled MC paths:

```bash
python examples/benchmark_diagnostic_monte_carlo.py --nsample 1000 --repeat 3
python examples/benchmark_cross_temden_monte_carlo.py --nsample 300 --repeat 1
python examples/pb6_mcmc_physical_conditions.py /path/to/table4.dat /path/to/table6.dat --nsample 1000
python examples/pb6_mcmc_cel_ionic_abundances.py /path/to/table4.dat /path/to/table11.dat /path/to/table6.dat --pop-solver cpp_fast --nsample 1000
```

The first script compares `error_method="mc", diag_solver="equib"`, `error_method="mc", diag_solver="cpp_fast"`, and `error_method="mc", diag_solver="f90_fast"` when the optional shared libraries are available.  The pure-Python `equib` path is the reference/debug path; for production Monte Carlo runs, `cpp_fast` is recommended because it keeps the sampled diagnostic solves inside the compiled backend.  The `f90_fast` path is useful as an independent compiled cross-check.  All MC benchmark scripts accept `--sample-distribution normal|uniform` and `--ci`, with package defaults of `normal` and `68`.

The PB 6 physical-condition benchmark example connects the observation-table reader with the Monte Carlo diagnostic engine. It reads Danehkar (2021, ApJS, 257, 58) `table4.dat`, constructs line-flux dictionaries from the dereddened intensities and their asymmetric percent errors, solves [N II] and [O III] temperatures plus [S II], [Ar IV], and [Cl III] densities, and compares the output with the published `table6.dat` values. Use `--nsample 1000` for quick tests and `--nsample 10000` for final validation. The package-wide MC defaults are normal sampling and `ci=68`; to mimic the paper convention, run the PB 6 example with `--sample-distribution uniform --ci 90`.

`examples/pb6_mcmc_cel_ionic_abundances.py` continues the same PB 6 workflow into CEL ionic abundances. It recomputes the Te/ne MC samples from `table4.dat`, passes those `DiagnosticResult` samples into the cached batch helper `obs.calc_cel_ionic_abundances_from_table(...)`, and compares selected line-by-line ionic abundances with published `table11.dat` values. A paper-like run is:

```bash
python examples/pb6_mcmc_cel_ionic_abundances.py table4.dat table11.dat table6.dat --nsample 10000 --sample-distribution uniform --ci 90 --pop-solver cpp_fast
```

The required `table4.dat`, `table6.dat`, and `table11.dat` files are not included in the package; they can be downloaded from the CDS/VizieR data record at `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`.

### 3.11 Cross Te–ne diagnostics

`ct.calc_cross_temden()` iterates between one temperature-sensitive ratio and one
density-sensitive ratio. This is the `chianti-tools` analogue of a standard
cross-diagnostic workflow: use the current density to solve `Te`, then use that
`Te` to solve `ne`, and repeat until convergence.

```python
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

A typical result for this example is near `Te = 1.27e4 K` and
`ne = 3.6e3 cm^-3` when using CHIANTI 11.0.2.

The cross diagnostic also accepts line-flux dictionaries and Monte Carlo uncertainty propagation.  This samples the individual temperature- and density-diagnostic line fluxes, forms both ratios for each draw, and then iterates the coupled Te--ne solution for each sample.  As with single diagnostics, `diag_solver="cpp_fast"` is the default for `error_method="mc"`; `diag_solver="equib"` gives the pure-Python reference path and `diag_solver="f90_fast"` gives the independent Fortran90 compiled cross-check.  The same `sample_distribution` and `ci` options control the line-flux sampling model and reported confidence interval.

```python
Te_cross, ne_cross = ct.calc_cross_temden(
    temp_ion="o_iii",
    temp_wave_ratio="4363/(4959+5007)",
    temp_line_fluxes={
        "4363": (15.2, 0.8),
        "4959": (430.0, 10.0),
        "5007": (1280.0, 25.0),
    },
    dens_ion="s_ii",
    dens_wave_ratio="6731/6716",
    dens_line_fluxes={
        "6731": (85.0, 5.0),
        "6716": (64.0, 4.0),
    },
    error_method="mc",
    nsample=1000,
    diag_solver="cpp_fast",
)
```

Use `diag_solver="cpp"` or `diag_solver="f90"` for deterministic cross diagnostics when you want the compiled population/density backend behavior without the full MC path.  For production Monte Carlo cross diagnostics, use `diag_solver="cpp_fast"`.

### 3.12 Emissivity and ratio grids

Grid helpers evaluate emissivities or line ratios over arrays of temperature and
density. They are useful for diagnostic plots and for precomputing lookup tables.
The ratio-grid helper reuses the population solution for all lines in a ratio at
each grid point.

```python
temps = [8000.0, 10000.0, 12000.0]
dens = [100.0, 1000.0, 10000.0]

jgrid = ct.calc_emissivity_grid("o_iii", temps, dens, wave="5007", level_num=5)
rgrid = ct.calc_ratio_grid(
    "o_iii",
    temps,
    dens,
    wave_ratio="4363/(5007+4959)",
    level_num=5,
)
```

### 3.13 Diagnostic plotting examples

The plotting examples use the grid helpers with Matplotlib to make diagnostic
contour diagrams. `diagnostic_grid_plot.py` shows a generic [O III]--[S II]
overlay used in the documentation. `ic4997_cross_diagnostic_plot.py` remains
available as an IC 4997-style [N II]--[Cl III] example, but its PNG/EPS output
is not generated by the documentation build. Danehkar & Parthasarathy (2022) reported
their low-ionization solution using Ne([O II]), but reproducing that
intersection requires CHIANTI 7.1.4-style [O II] atomic data. Later CHIANTI
versions can give different [O II] diagnostic curves and may not reproduce the
published Ne([O II]) intersection, so the documentation plot is shifted from
[O II] to [Cl III].

```bash
python examples/diagnostic_grid_plot.py
python examples/ic4997_cross_diagnostic_plot.py tablea1.dat \
    --c-hbeta 0.65 \
    --temp-recombination-correction liu2000 \
    --recombination-temperature 8000 \
    --recombination-abundance 1e-4
```

The generic script creates {numref}`Figure %s <fig-diagnostic-grid-plot>` and {numref}`Figure %s <fig-diagnostic-grid-overlay>`.
```{figure} ../generated/diagnostic_grid_plot.png
:name: fig-diagnostic-grid-plot
:width: 95%

Diagnostic grid contours generated by `examples/diagnostic_grid_plot.py`.
```

```{figure} ../generated/diagnostic_grid_overlay.png
:name: fig-diagnostic-grid-overlay
:width: 72%

Overlay of selected [O III] and [S II] diagnostic contours generated by `examples/diagnostic_grid_plot.py`.
```

### 3.14 Excitation class and central-star effective temperature

`diagnostics.calc_ec(...)` estimates the planetary-nebula excitation class from
dereddened optical line ratios.  `diagnostics.calc_teff(...)` then converts the
excitation class to an approximate central-star effective temperature.

The default method is the Dopita--Meatheringham scale:

```python
from chianti_tools import diagnostics

ec = diagnostics.calc_ec(
    hbeta=100.0,
    oiii_5007=600.0,
    heii_4686=None,
    method="DM90",
)
teff = diagnostics.calc_teff(ec=ec)
print(ec, teff)
```

For the low-excitation branch, both supported methods use:

```text
EC = 0.45 * I([O III] 5007) / I(Hbeta)
```

If [O III] 5007 is saturated or unavailable, the function can estimate it from
[O III] 4959 using `I(5007) = 2.98 I(4959)`, so the IC 4997-style form
`EC = 1.485 I(4959)/I(Hbeta)` is recovered.

For medium/high excitation, `method="DM90"` or `"DM91"` uses the
Dopita--Meatheringham Ex* form:

```text
EC = 5.54 * [I(He II 4686)/I(Hbeta) + 0.78]
```

`method="RP10"` uses the Reid--Parker Ex-rho form:

```text
EC = 5.54 * [I(He II 4686)/I(Hbeta)
             + log10((I([O III] 4959)+I([O III] 5007))/I(Hbeta))]
```

The central-star temperature conversion is:

```text
log10(Teff/K) = 4.439 + 0.1174 EC - 0.00172 EC^2
```

`calc_ec(..., return_info=True)` and `calc_teff(..., return_info=True)` return
`DiagnosticResult` objects with the selected branch and formula in `result.info`.

For PB 6, using the dereddened intensities `I(Hbeta)=100`,
`I([O III] 5007)=1189.087`, and `I(He II 4686)=137.443`, the DM90
high-excitation branch gives `EC=11.9355422` and
`Teff=3.93737e5 K`.  This is the emission-line excitation-class temperature,
not the stellar-spectrum temperature listed for the visible central star in
Danehkar (2021).  A discrepancy between the two can be physically meaningful,
for example if an additional hard ionizing source contributes to the nebular
He II emission.

The O/He ionic-fraction PIE Teff/logU diagnostics in `chianti_tools.pie` are
therefore complementary to, but not calibrated to reproduce, the DM90 EC--Teff
scale.  To compare with DM90, use the observed emission-line ratios directly
through `diagnostics.calc_ec` and `diagnostics.calc_teff`.

The combined convenience function returns both quantities:

```python
teff, ec = diagnostics.calc_teff_ec(
    hbeta=100.0,
    oiii_5007=763.00,
    oiii_4959=224.48,
    heii_4686=41.07,
    method="RP10",
)
```

A benchmark example using SuWt 2 line fluxes from Danehkar et al. (2013,
Table 2) is included:

```bash
python examples/suwt2_excitation_teff.py
```

The example compares the calculated values with the reported SuWt 2 values:
`EC = 6.6`, `Teff = 143 kK` for the Dopita--Meatheringham scale and
`EC = 7.8`, `Teff = 177 kK` for the Reid--Parker scale.  It uses the total
relative fluxes from the paper on the Hbeta = 100 scale:

```text
F(He II 4686)  = 41.07
F(Hbeta)       = 100.00
F([O III]4959) = 224.48
F([O III]5007) = 763.00
```

These helpers are part of `chianti_tools.diagnostics`, but lightweight wrappers
are also available in `chianti_tools.icf` so future ICF workflows can call the
same implementation without duplicating the EC calculation.

### Compiled Monte Carlo diagnostic entry points

The public Python API uses `error_method="mc"`.  When `diag_solver="cpp_fast"` is selected, the optional C++ backend uses `ct_solve_temperature_mc` and `ct_solve_density_mc` internally.  When `diag_solver="f90_fast"` is selected, the optional Fortran90 backend uses `ct_f90_solve_temperature_mc` and `ct_f90_solve_density_mc` internally.

In v0.2.05, coupled cross Te--ne Monte Carlo diagnostics use compiled backend loops when `diag_solver="cpp"`, `diag_solver="cpp_fast"`, `diag_solver="f90"`, or `diag_solver="f90_fast"` is selected.  The C++ symbol is `ct_solve_cross_temden_mc`; the Fortran90 symbol is `ct_f90_solve_cross_temden_mc`.  The pure-Python `diag_solver="equib"` path remains the reference/debug implementation.

## 4. Recombination Lines: RLs

### 4.0 RL atomic-data source names and references

The `source` keyword selects the recombination-data family used for a line or ion.  The table below summarizes the main source names exposed by `chianti-tools`; the names are intentionally short because they are used directly in calls such as `source="SH95"`, `he_i_source="PFSD13"`, or `o_ii_source="SSB17"`.

| Ion / lines | `chianti-tools` source | Main reference(s) | Notes |
|---|---|---|---|
| H+ / H I | `SH95` | Storey & Hummer (1995, MNRAS, 272, 41S) | Default H I Case-B source; Case A is also available when present. |
| H+ / H I | `PPB91` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680) | Optional legacy/collection-style source. |
| He+ / He I | `PFSD13` | Porter, Ferland, Storey & Detisch (2013, MNRAS, 433, L89) | Default He I source when available. |
| He+ / He I | `PFSD12` | Porter, Ferland, Storey & Detisch (2012, MNRAS, 425, L28) | Alternative He I source. |
| He+ / He I | `S96` | Smits (1996, MNRAS, 278, 683) | Legacy He I recombination data. |
| He+ / He I | `PPB91` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680) | Optional legacy source. |
| He++ / He II | `SH95` | Storey & Hummer (1995, MNRAS, 272, 41S) | Default hydrogenic He II source. |
| He++ / He II | `PPB91` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680) | Optional explicitly tabulated He II lines. |
| C++ / C II | `collection` | Davey, Storey & Kisielius (2000, A&AS, 142, 85); collection tables | AtomNeb/pyEQUIB-style collection source. |
| C3+ / C III | `PPB91` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680) | Default simple C III source used by the examples. |
| N2+ / N II | `FSL13` | Fang, Storey & Liu (2011, A&A, 530, A18) | Default modern N II optical recombination source. |
| N2+ / N II | `collection` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680); collection tables | Legacy collection-style N II source. |
| N3+ / N III | `PPB91` | Pequignot, Petitjean & Boisson (1991, A&A, 251, 680) | Default simple N III source used by the examples. |
| O++ / O II | `SSB17` | Storey, Sochi & Bastin (2017, MNRAS, 470, 379) | Default modern O II source; uses the compact Case-B optical cache when available. |
| O++ / O II | `SSB17_full` | Storey, Sochi & Bastin (2017, MNRAS, 470, 379) | Forces the full CDS `OIIlines_ABC` table. |
| O++ / O II | `collection` | Storey (1994, A&A, 282, 999); Liu et al. (1995, MNRAS, 272, 369); collection tables | Legacy collection-style O II source. |
| Ne++ / Ne II | `collection` | Kisielius et al. (1998, A&AS, 133, 257); Storey (unpublished); collection tables | Collection-style Ne II source. |

### 4.1 H I recombination lines

H I uses Storey & Hummer (1995; `SH95`) by default.  Case B is the default; case A is available when the corresponding table is present.

```python
hi = rc.read_h_i_aeff()          # default SH95 case B
hi_a = rc.read_h_i_aeff(case="a")

j_hbeta = rc.calc_emiss_h_i_rl(10000.0, 5000.0)
j_hbeta_wave = rc.calc_emiss_h_i_rl(10000.0, 5000.0, wavelength=4861.33)
j_halpha_wave = rc.calc_emiss_h_i_rl(10000.0, 5000.0, wavelength=6562.77)

j_hbeta_named = rc.calc_emiss_h_beta(10000.0, 5000.0)
j_halpha_named = rc.calc_emiss_h_alpha(10000.0, 5000.0)
print("H-beta emissivity:", j_hbeta)
print("H-beta emissivity from wavelength:", j_hbeta_wave)
print("H-alpha emissivity from wavelength:", j_halpha_wave)
print("H-beta emissivity from named helper:", j_hbeta_named)
print("H-alpha emissivity from named helper:", j_halpha_named)
```

```{literalinclude} ../generated/h_i_basic_emissivities.txt
:language: text
```

The generic dispatcher is useful when writing ion-agnostic recombination workflows:

```python
j_hbeta = rc.calc_emiss_rl("h_i", 10000.0, 5000.0, 4861.33)
print("H-beta emissivity from generic dispatcher:", j_hbeta)
```

```{literalinclude} ../generated/h_i_generic_dispatcher_emissivity.txt
:language: text
```

Other hydrogenic lines in the SH95 grid can be selected by wavelength.  The helper maps the wavelength to the nearest supported transition:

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

```{literalinclude} ../generated/h_i_transition_emissivity_examples.txt
:language: text
```

PPB91 H I rows can also be used when the `rc_PPB91/h_ii_aeff.dat` table is available:

```python
j_hbeta_ppb91 = rc.calc_emiss_h_i_rl(
    10000.0, 5000.0, wavelength=4861.33, h_i_source="PPB91"
)
print("H-beta PPB91 emissivity:", j_hbeta_ppb91)
```

```{literalinclude} ../generated/h_i_ppb91_hbeta_emissivity.txt
:language: text
```

### 4.2 He I recombination lines

The He I reader supports several sources.  `PFSD13` is the default when available; `PFSD12`, `S96`, and `PPB91` can also be selected explicitly.

```python
he_i = rc.read_he_i_aeff(source="PFSD13")
he_i = rc.read_he_i_aeff(source="PFSD12")
he_i = rc.read_he_i_aeff(source="S96")
he_i = rc.read_he_i_aeff(source="PPB91")

emiss_he_i = rc.calc_emiss_he_i_rl(
    10000.0,
    5000.0,
    wavelength=4471.50,
    he_i_source="PFSD13",
)

abund_he_i = rc.calc_abund_he_i_rl(
    10000.0,
    5000.0,
    wavelength=4471.50,
    line_flux=2.104,
    he_i_source="PFSD13",
)
print("He I 4471 emissivity:", emiss_he_i)
print("He+/H+ from He I 4471:", abund_he_i)
```

```{literalinclude} ../generated/he_i_emissivity_abundance.txt
:language: text
```

The third positional argument may also be a wavelength, while legacy PFSD line numbers remain supported:

```python
rc.calc_emiss_he_i_rl(10000.0, 5000.0, 4471.50)
rc.calc_emiss_he_i_rl(10000.0, 5000.0, linenum=10)
```

### 4.3 He II recombination lines

`SH95` is the default He II source, with wavelength mapping for hydrogenic He II transitions.  PPB91 can be selected for explicitly tabulated lines.

```python
emiss_he_ii = rc.calc_emiss_he_ii_rl(
    10000.0,
    5000.0,
    wavelength=4686.0,
    he_ii_source="SH95",
)

abund_he_ii = rc.calc_abund_he_ii_rl(
    10000.0,
    5000.0,
    wavelength=4686.0,
    line_flux=135.833,
    he_ii_source="SH95",
)

emiss_he_ii_5412 = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=5412.0, he_ii_source="SH95")
emiss_he_ii_3203 = rc.calc_emiss_he_ii_rl(10000.0, 5000.0, wavelength=3203.17, he_ii_source="PPB91")
print("He II 4686 emissivity:", emiss_he_ii)
print("He++/H+ from He II 4686:", abund_he_ii)
print("He II 5412 emissivity:", emiss_he_ii_5412)
print("He II 3203.17 PPB91 emissivity:", emiss_he_ii_3203)
```

```{literalinclude} ../generated/he_ii_emissivity_abundance.txt
:language: text
```

### 4.4 Heavy-element recombination lines

Concise auto-loading style is available for common C, N, O, and Ne recombination lines:

```python
rc.calc_emiss_c_ii_rl(10000.0, 5000.0, wavelength=6151.43)
rc.calc_abund_c_ii_rl(10000.0, 5000.0, wavelength=6151.43, line_flux=0.028)

rc.calc_emiss_c_iii_rl(10000.0, 5000.0, wavelength=4647.42)
rc.calc_abund_c_iii_rl(10000.0, 5000.0, wavelength=4647.42, line_flux=0.107)

rc.calc_emiss_n_ii_rl(10000.0, 5000.0, wavelength=4442.02)
rc.calc_abund_n_ii_rl(10000.0, 5000.0, wavelength=4442.02, line_flux=0.017)

rc.calc_emiss_n_iii_rl(10000.0, 5000.0, wavelength=4640.64)
rc.calc_abund_n_iii_rl(10000.0, 5000.0, wavelength=4640.64, line_flux=0.245)

rc.calc_emiss_o_ii_rl(10000.0, 5000.0, wavelength=4613.68)
rc.calc_abund_o_ii_rl(10000.0, 5000.0, wavelength=4613.68, line_flux=0.009)

rc.calc_emiss_ne_ii_rl(10000.0, 5000.0, wavelength=3777.14)
rc.calc_abund_ne_ii_rl(10000.0, 5000.0, wavelength=3777.14, line_flux=0.056)
```

Explicit data style remains available when users want to cache tables manually:

```python
c_ii = rc.read_c_ii_rc_data()
hi = rc.read_h_i_aeff()

emiss = rc.calc_emiss_c_ii_rl(
    10000.0, 5000.0, wavelength=6151.43, c_ii_rc_data=c_ii
)
```

### 4.5 RL wavelength and energy helpers

The default wavelength unit is Angstrom.  Wavelength helpers also accept `unit="um"`, `unit="cm"`, `unit="eV"`, and `unit="keV"`; energy helpers default to eV.

```python
rc.get_h_i_wavelengths()
rc.get_h_i_wavelengths(unit="um")
rc.get_h_i_wavelengths(source="PPB91")

rc.get_he_i_wavelengths(source="PFSD13")
rc.get_he_ii_wavelengths(source="SH95", unit="keV")
rc.get_rl_wavelengths("h_i", unit="um")
rc.get_rl_wavelengths("o_ii")

rc.get_h_i_energies()
rc.get_he_i_energies(unit="eV")
rc.get_he_ii_energies(unit="keV")
rc.get_rl_energies("h_i")
```

Metadata helpers are useful for matching wavelengths to transitions or legacy line numbers:

```python
info = rc.get_he_i_wavelengths("PFSD13", return_info=True)
print(info["linenum"], info["wavelength"], info["upper"], info["lower"])

linenum = rc.he_i_wavelength_to_linenum(4471.50)
upper, lower = rc.he_ii_wavelength_to_transition(4686.0, source="SH95")
```

### 4.6 RL emissivities and abundances

Vectorized recombination calls accept scalars, Python lists, and NumPy arrays for wavelength and line-flux inputs.  If both wavelength and line flux are arrays, they must have the same shape.

```python
emiss = rc.calc_emiss_he_i_rl(10000.0, 5000.0, wavelength=[4471.50, 5875.66])
abund = rc.calc_abund_he_i_rl(
    10000.0,
    5000.0,
    wavelength=[4471.50, 5875.66],
    line_flux=[2.104, 15.0],
)
```

Generic dispatchers provide a compact interface for all supported RL ions:

```python
rc.calc_emiss_rl("h_i", 10000.0, 5000.0, 4861.33)
rc.calc_emiss_rl("he_i", 10000.0, 5000.0, 4471.50)
rc.calc_emiss_rl("he_ii", 10000.0, 5000.0, 4686.0)
rc.calc_emiss_rl("c_ii", 10000.0, 5000.0, 6151.43)
rc.calc_emiss_rl("o_ii", 10000.0, 5000.0, 4613.68)

rc.calc_abund_rl("he_i", 10000.0, 5000.0, 4471.50, line_flux=2.104)
rc.calc_abund_rl("c_ii", 10000.0, 5000.0, 6151.43, line_flux=0.028)
```

### 4.7 RL plasma diagnostics

This section collects recombination-line plasma diagnostics.  These diagnostics
are separate from CEL statistical-equilibrium diagnostics because they are based
on recombination-line emissivity ratios or on least-squares fitting of ORL
emissivities.

### 4.7.1 He I recombination temperature diagnostics

He I recombination-line ratios can be used as an electron-temperature diagnostic independent of the CEL statistical-equilibrium solver.  The helper follows the proEQUIB-style fitted He I ratio formulae and supports the optical ratios `5876/4471`, `6678/4471`, `6678/5876`, `7281/4471`, `7281/5876`, and `7281/6678`.

```python
Te_he = rc.calc_he_i_temperature(
    (2.92, 0.05),
    density=(1800.0, 400.0),
    ratio="5876/4471",
    error_method="mc",
    nsample=10000,
    sample_distribution="uniform",
    ci=90,
    keep_samples=True,
)
```

The same diagnostic can be driven from line-flux dictionaries:

```python
Te_he = rc.calc_he_i_temperature(
    density=(1800.0, 400.0),
    line_fluxes={"5876": (120.0, 5.0), "4471": (41.0, 2.0)},
    ratio="5876/4471",
    error_method="mc",
    nsample=10000,
    ci=90,
)
```

This is a recombination-line fitted-ratio calculation and does not use the C++/Fortran CEL population backends.  The default coefficient branch is the one used by the proEQUIB-style IDL helper.  The `coeff_set="benjamin"` option follows the Benjamin et al. (1999, ApJ, 514, 307) analytic He I emissivity approach with Zhang et al. (2005, MNRAS, 358, 457) fitting-parameter style; the low-temperature extension is based on the Smits (1996, MNRAS, 278, 683) He I recombination model.

### 4.7.2 Heavy-element ORL plasma diagnostics: C II, N II, and O II

Heavy-element ORL plasma diagnostics use dereddened recombination-line
intensities and compare them with theoretical ORL intensities computed from
effective recombination coefficients.  C II is treated as a temperature
diagnostic at fixed density, while N II and O II can be fitted over Te--Ne
grids when density-sensitive coefficients are available.

The fitted scale factor is the ORL ionic abundance because the model is

```text
I(lambda) = abundance * I(Hbeta) * emiss(lambda, Te, Ne) / emiss(Hbeta, Te, Ne).
```

The low-level diagnostic API is:

```python
result = rc.calc_orl_plasma_diagnostic(
    "o_ii",
    line_fluxes={
        4089.29: (0.060, 0.008),
        4649.13: (0.220, 0.020),
        4661.63: (0.070, 0.010),
    },
    temperature_grid=(500.0, 20000.0, 45),
    density_grid=(1e2, 1e5, 35),
    min_error_fraction=0.05,
)
print(result.temperature, result.density, result.abundance)
```

A temperature-only C II fit can be run with the IC 1297 D21 C II 6151.43 and
6461.95 dereddened intensities, adopting Ne([S II]) = 2400 cm^-3. These
correspond to the Danehkar (2021) table value Te(C II) = 7500 K with asymmetric
uncertainties:

```python
result = rc.calc_orl_temperature_diagnostic(
    "c_ii",
    line_fluxes={6151.43: (0.036, 0.0089), 6461.95: (0.081, 0.0195)},
    density=2400.0,
    temperature_grid=(500.0, 15000.0, 50),
)
```

The result object reports the best-fitting Te, Ne, abundance, chi-square,
reduced chi-square, profile confidence intervals, the fitted line set, and
optionally the chi-square, abundance, and model-unit grids.

#### Abundance/chi-square modes

The ORL plasma diagnostic supports two abundance/chi-square modes:

- `abundance_mode="iterative"` (default) follows the IDL-style workflow used by
  `run_abund_v3.pro`: start from an initial Te/Ne, compute line-by-line ionic
  abundances, compute a weighted mean abundance, hold that abundance fixed while
  scanning the Te--Ne grid, choose the grid minimum, and iterate until Te/Ne
  stop changing.
- `abundance_mode="best_fit"` solves the best abundance scale analytically at
  every Te--Ne grid point, then minimizes the conventional weighted residuals.
  This is useful as a generic least-squares fit but does not reproduce the IDL
  abundance-loop prescription.

#### Uncertainty methods for RL diagnostics

For heavy-element ORL Te--Ne diagnostics, the recommended uncertainty method is
`chi2_profile`.  This follows the Storey--Sochi/Danehkar prescription used in
the published ORL diagnostics: form the least-squares surface, normalize it by
its minimum, and take the lower and upper limits where the normalized surface
reaches `min + 1`:

```text
chi2_norm = chi2 / chi2_min
accepted limits: chi2_norm <= 1 + chi2_delta
```

The optional `mc` method samples the input line intensities and repeats the
diagnostic calculation.  This can be useful as a stress test, but it is not the
published ORL Te--Ne uncertainty method used for Danehkar (2021) or the IC 4997
follow-up paper.

#### Examples

The compact example

```bash
python examples/orl_plasma_diagnostics.py
```

runs:

- IC 1297 C II 6151.43/6461.95 Te diagnostic,
- NGC 6578 C II 6151.43/6461.95 Te diagnostic,
- NGC 6578 O II Te--Ne diagnostic using the Table 8 O II line set,
- NGC 6578 N II Te--Ne diagnostic using the Table 8 N II line set.

It also writes:

```text
orl_diagnostic_ic1297_cii.png
orl_diagnostic_ngc6578_cii_oii_nii.png
```

with C II one-dimensional and O II/N II two-dimensional chi-square diagnostic
plots.  Solid gray/white reference lines mark the published Danehkar (2021)
Table 8 values, while dashed lines mark the current `chianti-tools` minima.

For the NGC 6578 table-based benchmark against the published Table 8 values, use:

```bash
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat \
    --uncertainty-method chi2_profile
```

This example reads the CDS/VizieR `table4.dat` and `table8.dat`, selects the
published C II, O II, and N II line sets for NGC 6578, solves the diagnostics
with the default `abundance_mode="iterative"`, and prints the nominal solution,
the chi-square-profile confidence limits, the published Table 8 values, and the
differences.

The same script can still be run in optional Monte Carlo mode:

```bash
python examples/ngc6578_mcmc_orl_plasma_diagnostics.py table4.dat table8.dat \
    --uncertainty-method mc --nsample 200 --sample-distribution uniform --ci 90
```

The MC mode precomputes the ORL emissivity grid once per ion and reuses it for
all samples, so it is much faster than recomputing the emissivity grid for every
sample.

### O II and N II optical recombination-line sources

``chianti-tools`` can use the larger AtomNeb/rc2atomneb recombination-line data families for O II and N II optical recombination-line work.  The base recombination archive already includes the optical Case-B O II cache. Download the optional full Storey, Sochi & Bastin (2017) Cases A/B/C source explicitly with:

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

By default, the SSB17 O II implementation reads the compact ``rc_o_iii_SSB17/OIIlines_ABC_ORL_b`` Case-B optical cache for speed.  This cache is included in ``download_rc()`` and can also be regenerated from the full table by ``build_o_ii_ssb17_orl_b_cache()``.  Use ``o_ii_source="SSB17_full"`` to force the full table.  The interpolation follows the AtomNeb/proEQUIB temperature/density-grid workflow.  The FSL13 N II implementation reads ``rc_n_iii_FSL13/table3.dat``--``table6.dat`` directly.

### AtomNeb-compatible N II/O II ORL readers

For direct comparisons with AtomNeb-py, `chianti-tools` provides AtomNeb-style reader wrappers for the FSL13 N II and SSB17 O II recombination datasets:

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

## 5. Ionic and Elemental Abundances

### 5.1 CEL ionic abundances

CEL ionic abundances compare an observed line intensity with the model emissivity
for a selected ion and transition.  The wavelength form is usually the simplest:
`wave="5007"` is matched to the closest available [O III] transition in the
selected CHIANTI database.

```python
o2_cel = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    wave="5007",
    level_num=5,
)
```

For advanced workflows, the explicit level-string form is still available:

```python
o2_cel = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    atomic_levels="3,4/",
    level_num=5,
)
```

Use `return_info=True` when you want to record exactly which wavelength was
matched for the abundance calculation.

```python
result = ct.calc_abundance(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    line_flux=1200.0,
    wave="5007",
    level_num=5,
    return_info=True,
)
print(result["value"])
print(result["matches"])
```

CEL abundances also support line-flux-level Monte Carlo propagation.  In MC mode,
``line_flux`` and ``hbeta_flux`` may be supplied as ``(value, err)`` or
``(value, err_minus, err_plus)``.  If the temperature or density is a
``DiagnosticResult``, its samples are propagated into the abundance calculation.
The default MC convention is ``sample_distribution="normal"`` and ``ci=68``;
use ``sample_distribution="uniform"`` and ``ci=90`` when reproducing workflows
that use a flat line-flux error range and 90 percent confidence intervals.

```python
abund_o3 = ct.calc_abundance(
    "o_iii",
    temperature=Te_o3_dist,
    density=Ne_s2_dist,
    wave=5007.0,
    line_flux=(1200.0, 30.0),
    hbeta_flux=(100.0, 2.0),
    error_method="mc",
    nsample=10000,
    sample_distribution="uniform",
    ci=90,
    level_num=5,
    pop_solver="cpp_fast",
)
```

For abundances, backend selection belongs to `pop_solver`, not `diag_solver`.  `diag_solver` is reserved for diagnostic inversions such as `calc_temperature`, `calc_density`, and `calc_cross_temden`.  The abundance solver names are:

```text
pop_solver="numpy"     Python/NumPy scalar abundance/emissivity path
pop_solver="cpp"       C++ scalar abundance backend
pop_solver="f90"       Fortran scalar abundance backend
pop_solver="cpp_fast"  C++ abundance MC loop backend
pop_solver="f90_fast"  Fortran abundance MC loop backend
pop_solver="auto"      choose the best available backend
```

For MC abundance calculations, the default is `pop_solver="cpp_fast"` unless another solver is explicitly selected.  Explicit compiled solver requests require a validated backend and do not silently fall back to NumPy.  When `keep_samples=False`, the C++ fast backend uses a summary-only compiled path so abundance samples do not need to be materialized in Python.

The compiled CEL abundance scalar backends are available through `pop_solver="cpp"` and `pop_solver="f90"`. Dedicated compiled abundance MC-loop backends are available through `pop_solver="cpp_fast"` and `pop_solver="f90_fast"`, matching the existing style used by the diagnostic MC solvers.

For observational tables, use ``chianti_tools.obs.calc_cel_ionic_abundance_from_table``
to select the line and convert lower/upper percent intensity errors into an MC
line-flux specification.

```python
from chianti_tools import obs

abund_o3 = obs.calc_cel_ionic_abundance_from_table(
    pb6,
    ion="o_iii",
    wavelength=5007.0,
    temperature=Te_o3_dist,
    density=Ne_s2_dist,
    error_method="mc",
    nsample=10000,
    sample_distribution="uniform",
    ci=90,
)
```

### 5.2 RL ionic abundances

RL ionic abundances invert the recombination emissivity calculation: an observed recombination-line intensity is compared with the H beta normalization to estimate the ionic abundance for the recombining ion. The generic dispatcher is convenient when a script loops over several recombination ions.

```
For several CEL lines from the same table, use the cached batch helper so repeated ions reuse H beta and CHIANTI atomic-data setup:

```python
batch = obs.calc_cel_ionic_abundances_from_table(
    pb6,
    [
        {"ion": "o_iii", "wavelength": 4958.91, "te_key": "te_o3", "ne_key": "ne_cl3"},
        {"ion": "o_iii", "wavelength": 5006.84, "te_key": "te_o3", "ne_key": "ne_cl3"},
    ],
    conditions={"te_o3": Te_o3_dist, "ne_cl3": Ne_cl3_dist},
    error_method="mc",
    nsample=10000,
    sample_distribution="uniform",
    ci=90,
    pop_solver="cpp_fast",
)
```python
o2_orl = rc.calc_abund_rl("o_ii", 10000.0, 5000.0, 4613.68, line_flux=0.009)
```

### 5.3 Ionization correction factors

`chianti_tools.icf` provides post-processing helpers for classical planetary-nebula ionization correction factors (ICFs).  These functions operate on ionic abundances that have already been derived relative to H+.  They do not replace the CEL/RL abundance solvers; they convert observed ionic abundances into approximate total elemental abundances.

The implemented default scheme is `"classic"`, based on the classical Kingsburgh & Barlow (1994, MNRAS, 271, 257) optical PN set, plus the Liu et al. (2000, MNRAS, 312, 585) chlorine prescription.  Modern model-grid ICFs such as Delgado-Inglada et al. (2014) are intentionally not included in this classical module.

Table: Classical ICF formulas implemented in `chianti_tools.icf`.

| Element | Lines | Observed ions | Total abundance / ICF formula | Source |
|---|---|---|---|---|
| He | RL | He+, He++ | `He/H = He+ + He++` | classical sum |
| C | ORL/CEL | C++ | `C/H = C++ × (O/O++)_CEL` | WL07 / D21 A1 |
| C | ORL/CEL | C++, C3+ | `C/H = (C++ + C3+) × ((O+ + O++)/O++)_CEL` | WL07 / D21 A2 |
| N | CEL | N+ | `N/H = N+ × (O/O+)_CEL` | KB94 / D21 A7 |
| N | ORL | N++ | `N/H = N++ × (O/O++)_CEL` | WL07 / D21 A3 |
| N | ORL | N++, N3+ | `N/H = (N++ + N3+) × [1 − (O+/O)_CEL]^-1` | WL07 / D21 A4 |
| O | CEL | O+, O++ | `O/H = (O+ + O++) × (He/He+)^(2/3)` | KB94 / D21 A6 |
| O | ORL | O++ | `O/H = O++_ORL × (He/He+)^(2/3) × [1 + (O+/O++)_CEL]` | Wesson+05 / WL07 / D21 A5 |
| Ne | CEL/ORL | Ne++ | `Ne/H = Ne++ × (O/O++)` | KB94 / D21 A8 |
| S | CEL | S+, S++ | `S/H = (S+ + S++) × [1 − (1 − O+/O)^3]^(-1/3)` | KB94 / D21 A9 |
| S | CEL | S+ only | `S++ = S+ × [4.677 + (O++/O+)^0.433]`, then S ICF | KB94 / D21 A10 |
| Ar | CEL | Ar++, Ar3+, Ar4+ | `Ar/H = (Ar++ + Ar3+ + Ar4+) × [1 − (N+/N)_CEL]^-1` | KB94 / D21 A11 |
| Ar | CEL | Ar++ | `Ar/H = 1.87 × Ar++` | KB94 |
| Cl | CEL | Cl++ | `Cl/H = Cl++ × (S/S++)_CEL` | Liu+00 / WL07 Table 13 |

The table follows the style of Wang & Liu (2007, their Table 13) and the
Danehkar (2021) Appendix A summary.  The CEL formulas are the classical
Kingsburgh & Barlow (1994) prescriptions, with the chlorine companion
prescription from Liu et al. (2000).  The explicit ORL C, N, and O helpers use
the Wang & Liu (2007) / Danehkar (2021) formulas and require the CEL oxygen or
helium ionization ratios that enter the correction.

```python
from chianti_tools import icf

c_orl = icf.calc_c_orl_abundance(
    c_plusplus=9.54e-5,
    c_3plus=1.18e-4,
    cel_ions={"O+": 1.0e-5, "O++": 3.0e-4},
)

n_orl = icf.calc_n_orl_abundance(
    n_plusplus=6.77e-5,
    n_3plus=1.28e-5,
    cel_ions={"O+": 1.0e-5, "O++": 3.0e-4},
)

o_orl = icf.calc_o_orl_abundance(
    o_plusplus=3.45e-4,
    cel_ions={"O+": 1.0e-5, "O++": 3.0e-4},
    he_plus=0.118,
    he_plusplus=3.8e-5,
)
```

The helper `icf.list_classical_icf_formulas()` returns the same formula metadata
as dictionaries, so scripts can print or export the implemented ICF list.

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
print(S_H.value, S_H.icf, S_H.note)
```

```{literalinclude} ../generated/icf_classic_abundance_examples.txt
:language: text
```

The returned `ICFResult` records the selected formula and note so the applied branch is transparent.

```python
result = icf.calc_element_abundance("S", ions)
print(result.value)     # total S/H
print(result.icf)       # applied ICF
print(result.observed)  # observed ionic sum before ICF
print(result.formula)   # formula summary
print(result.note)      # additional context

print(icf.calc_n_over_o(ions=ions).value)
print(icf.calc_ne_over_o(ions=ions).value)
print(icf.calc_c_over_o(ions=ions).value)
```

```{literalinclude} ../generated/icf_result_details.txt
:language: text
```

Top-level convenience aliases are available as `ct.calc_element_abundance(...)`, `ct.calc_total_abundances(...)`, `ct.calc_adf(...)`, and `ct.calc_log_adf(...)`.  See `examples/pn_icf_abundance_workflow.py`.

The high-level `icf.calc_icfs(...)` dispatcher returns ICFs directly for several elements using one of three schemes: `scheme="classic"`, `scheme="DMS14"`, or `scheme="pie"`. The algebraic `classic` and `DMS14` modes require only the O and He ionization constraints for the common O/N/Ne/S/Ar/C/Fe ICF factors and are very fast. Classical chlorine uses the Liu et al. (2000) companion prescription `ICF(Cl)=S/S++`, so pass `s_plus` and `s_plusplus` when you want `icf(Cl)` from `scheme="classic"`. The DMS14 Cl ICF is based on the oxygen ionization variable and does not need the sulfur inputs. `scheme="pie"` delegates to `pie.calc_icfs(...)`; it requires `ne`, uses `te=10000 K` when `te` is omitted, and can estimate `teff` automatically with `pie.calc_teff_hybrid(...)` when `teff` is not supplied. Monte Carlo propagation is available for all three schemes with `error_method="mc"`; the PIE branch uses the optimized `mc_mode="solution_resample"` workflow and the algebraic branches sample the O/He/S inputs directly.

```python
classic_icfs = icf.calc_icfs(
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    s_plus=3.86842e-7,
    s_plusplus=2.22875e-6,
    scheme="classic",
)

dms14_icfs = icf.calc_icfs(
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    scheme="DMS14",
)

pie_icfs = icf.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    scheme="pie",
    solver="cpp",
)

print(classic_icfs.icf["O"].value)
print(classic_icfs.icf["Cl"].value)
print(dms14_icfs.icf["O"].value)
print(pie_icfs.icf["O"].value)
```

If `teff` is omitted in the PIE scheme, `pie.calc_icfs(...)` estimates it once with `pie.calc_teff_hybrid(...)` using the abundance-to-line-ratio proxy from `O++/H+` and, when available, `He++/H+` at the supplied `Te` and `ne`. The full `O+`, `O++`, `He+`, and `He++` constraints are still used afterward by the two-zone PIE ICF solver. This keeps the automatic Teff estimate consistent with the all-object hybrid benchmark, while avoiding promotion of a two-zone fallback Teff before the ICF solve. A directly measured stellar-atmosphere `teff` should still be supplied when available. The density `ne` is required; the code intentionally does not assume a hidden default density.

A complete runnable automatic-Teff ICF example is available as `examples/pie_icfs_auto_teff.py`. It prints both automatic Teff modes: `auto_teff_mode="twozone_ionic"` for the O++/O+ and He++/He+ ionic-logU path, and `auto_teff_mode="emission_proxy"` for the abundance-to-line-ratio path based on O++/H+ and He++/H+. For each mode it prints the selected automatic Teff, hybrid diagnostic status/source field, two-zone `logU_low`, `logU_high`, `weight_high`, and resulting ICFs.

For PIE, the ICF solution is global: one call to `icf.calc_icfs(..., scheme="pie")` solves the O/He-constrained PIE model and returns ICFs for all requested elements.  Do not call the PIE solver separately for each element.  Instead, solve once and reuse the returned `icf_result` when applying ICFs to ionic abundances:

```python
pie_icfs = icf.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    scheme="pie",
    solver="cpp",
)

ions = {
    "O+": 4.92764e-5,
    "O++": 1.45255e-4,
    "N+": 4.37579e-5,
    "Ne++": 3.81562e-5,
    "S+": 3.86842e-7,
    "S++": 2.22875e-6,
}

totals = icf.calc_total_abundances(
    ions,
    scheme="pie",
    icf_result=pie_icfs,
)

oxygen = icf.calc_element_abundance(
    "O",
    ions,
    scheme="pie",
    icf_result=pie_icfs,
)
```

The same rule applies to Monte Carlo.  Run `icf.calc_icfs(..., scheme="pie", error_method="mc", return_samples=True)` once, then pass that result to `calc_total_abundances_mc(..., scheme="pie", icf_result=pie_mc)`.  The abundance functions reuse the precomputed PIE ICF samples and do not rerun the PIE solver internally.

```python
pie_mc = icf.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    o_plus_err=2.5e-6,
    o_plusplus_err=7.3e-6,
    he_plus_err=2.3e-3,
    he_plusplus_err=5.1e-3,
    scheme="pie",
    error_method="mc",
    return_samples=True,
    solver="cpp",
)

totals_mc = icf.calc_total_abundances_mc(
    ions,
    scheme="pie",
    icf_result=pie_mc,
)
```

A complete runnable example is available as `examples/pie_mcmc_icf_abundance.py`. It prints the input ionic abundances, the PIE ICFs, and the total elemental abundances with lower and upper confidence limits.

Delgado-Inglada, Morisset & Stasińska (2014) model-grid ICFs are available with `scheme="DMS14"`.  These optical planetary-nebula ICFs use the ionization variables `omega = O++/(O+ + O++)` and `upsilon = He++/(He+ + He++)` and cover He, O, N, Ne, S, Cl, Ar, and C, plus `N/O`, `Ne/O`, and `C/O` ratio helpers.  For example:

```python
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
    "Cl++": 1.0e-8,
    "C++": 2.2e-4,
}

O_H_dms14 = icf.calc_element_abundance("O", ions, scheme="DMS14")
N_H_dms14 = icf.calc_element_abundance("N", ions, scheme="DMS14")
Ne_O_dms14 = icf.calc_element_abundance("Ne/O", ions, scheme="DMS14")

print(O_H_dms14.value, O_H_dms14.icf, O_H_dms14.warning)
```

The DMS14 implementation follows the published formulae in Delgado-Inglada et al. (2014).  In the historical `run_abund_v3.pro` file, the DMS14 carbon branch uses `-2.27*omega^2`; the published equation uses `-2.77*omega^2`, which is the coefficient implemented here.  The single-ion chlorine branch also follows the published dependence on `omega`.

### 5.4 Total elemental abundances

When several ionic abundances are available, `calc_total_abundances` applies the supported ICF recipes element by element and returns structured results. Each result includes the corrected abundance, the observed ionic sum, the ICF value, and a note describing which branch was used.

```python
totals = icf.calc_total_abundances(ions)
for element, result in totals.items():
    print(element, result.value, result.icf, result.note)
```

```{literalinclude} ../generated/icf_total_abundances.txt
:language: text
```

### 5.5 Abundance discrepancy factors

The abundance-discrepancy helpers compare recombination-line and collisionally excited-line abundance estimates for the same ion or element. They return either the linear ADF or its base-10 logarithm, which is often more convenient for reporting.

Monte Carlo versions propagate already-derived ionic-abundance samples into ADFs, classical ICFs, abundance ratios, and total elemental abundances. These helpers are pure NumPy sample-array operations; C++/Fortran population solvers are not used because the CEL/RL ionic abundances have already been computed.

```python
from chianti_tools import icf

adf_o2 = icf.calc_adf_mc(
    o2_orl_result,
    o2_cel_result,
    ci=90,
    keep_samples=True,
)

totals = icf.calc_total_abundances_mc(
    {
        "He+": he1_result,
        "He++": he2_result,
        "O+": o1_cel_result,
        "O++": o2_cel_result,
        "N+": n1_cel_result,
    },
    elements=("He", "O", "N", "N/O"),
    ci=90,
    keep_samples=True,
)
```

Use `keep_samples=True` when the derived ADF/ICF/total-abundance samples are needed for later plotting or combined analyses such as `examples/pb6_mcmc_abundance_analysis.py`.

```python
adf = icf.calc_adf(orl_abundance=o2_orl, cel_abundance=o2_cel)
log_adf = icf.calc_log_adf(orl_abundance=o2_orl, cel_abundance=o2_cel)
```

Top-level aliases are also available as `ct.calc_adf(...)` and
`ct.calc_log_adf(...)`.

### 5.6 PIE ICFs and ion fractions

The `chianti_tools.pie` module provides the package API for photoionization-equilibrium (PIE) ion fractions and for the two-zone O/He-constrained PIE ionization-correction-factor (ICF) workflow.  The public entry points are `pie.calc_icfs(...)` for abundance work and `pie.calc_ion_fractions(...)` for one-zone PIE ion fractions:

```python
from chianti_tools import pie
```

`pie.calc_icfs(...)` uses the observed ionic abundances `O+/H+`, `O++/H+`, `He+/H+`, and `He++/H+` to constrain a low-ionization and a high-ionization zone.  A deterministic PB 6-style calculation is:

```python
result = pie.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    solver="cpp",
)

print(result.icf["O"].value)
print(result.two_zone.logu_low)
print(result.two_zone.logu_high)
print(result.two_zone.weight_high)
```

The `atomic_data_root` argument is optional in a source-tree or installed-package workflow.  If it is omitted, `pie.py` searches for the bundled/source-tree `atomic/` directory.  The optional C++ backend is `libctpie.so`, built from `ct_pie_backend.cpp`; with `solver="cpp"` and `pie_cpp_lib="auto"` or `None`, the package searches for the library beside `chianti_tools.pie` and then in the current working directory.  If the compiled backend is unavailable, the API falls back to the pure-Python implementation.

The PIE rate solver uses adjacent ion-stage balance.  Internally, ion arrays are indexed by bound-electron number `N`, where `N=Z` is neutral and `N=0` is fully stripped.  For adjacent stages the balance can be written schematically as

```text
q_N = f(N-1)/f(N)
    = [Gamma_N + n_e C_N + I_N^CX] / [n_e alpha_N + R_N^CX]
```

where `Gamma_N` is the photoionization rate, `C_N` is the electron-impact collisional ionization coefficient, `alpha_N` is the total recombination coefficient, and the `CX` terms are charge-exchange ionization and recombination.  Charge exchange is off by default for ionized-nebula ICF work (`charge_exchange=False`, neutral fractions zero).  Public dictionaries use spectroscopic labels such as `O+`, `O++`, `He+`, and `He++`.

The current production ICF method is the two-zone O/He solution-family method.  The observed constraints are

```text
R_O  = O++/O+
R_He = He++/He+
```

and the mixed ion fractions are

```text
f_mix(X_i) = (1 - w_high) f_low(X_i) + w_high f_high(X_i).
```

The solver scans a high-zone ionization parameter, solves the low-zone ionization parameter and the high-zone weight, and keeps family members that reproduce the O and He constraints.  The representative solution is stored in `result.two_zone.logu_low`, `result.two_zone.logu_high`, `result.two_zone.weight_high`, and `result.two_zone.n_valid`.  The standard high-zone scan is `logU_high=-4...-2`; if no valid family is found, the public API can use adaptive fallback ranges (`-5...-1`, then `-6...0`) so that high-excitation or difficult objects such as M 3-30 are not rejected only because the default bracket was too narrow.

The public ICF values are final validity-filtered ICFs, not raw unconstrained PIE values.  The default validity limits are inspired by the Delgado-Inglada et al. ICF domain and are applied in `R_O=O++/O+`; high `R_He` values above the adopted helium limit are also treated as outside the stable domain, while low-He objects are handled by the relaxed low-He branch.  The default ranges are:

| Element | Valid `R_O` range |
|---|---:|
| O  | `0.0204 <= R_O <= 19` |
| N  | `0.0526 <= R_O <= 19` |
| Ne | `0.1111 <= R_O <= 19` |
| S  | `0.0526 <= R_O <= 19` |
| Cl | `0.0204 <= R_O <= 19` |
| Ar | `0.0526 <= R_O <= 19` |
| C  | `0.0526 <= R_O <= 32.33` |

The default helium upper limit is `R_He <= 19`.  If an element is outside its validity range, `result.icf[element]` stores the configured fallback rather than the raw unstable value.  The standard classical fallbacks are `ICF(O)=1`, `ICF(N)=1+O++/O+`, and `ICF(Ne)=ICF(S)=ICF(Cl)=ICF(Ar)=1`.  Validity decisions and fallback reasons are stored in `result.validity`, and raw diagnostic values are available only in `result.diagnostics` when diagnostics are requested.

Monte Carlo uncertainty propagation uses the same `error_method="mc"` style as the other chianti-tools diagnostics.  The recommended mode is `mc_mode="solution_resample"`: the code first solves a calibration set of correlated two-zone solutions, then bootstraps those accepted solutions to create the requested MC sample.  This preserves correlations among `logu_low`, `logu_high`, `weight_high`, and the ICFs while avoiding a full two-zone solve for every final sample.  The older name `family_resample` is accepted as a compatibility alias, but new scripts should use `solution_resample`.

```python
mc = pie.calc_icfs(
    teff=103000.0,
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    o_plus_err=2.5e-6,
    o_plusplus_err=7.3e-6,
    he_plus_err=2.3e-3,
    he_plusplus_err=5.1e-3,
    teff_err=0.0,
    te_err=0.0,
    ne_err=0.0,
    error_method="mc",
    mc_mode="solution_resample",
    calib_nsample=200,
    nsample=5000,
    sample_distribution="normal",
    ci=68,
    solver="cpp",
)

print(mc.icf["O"].median, mc.icf["O"].lower, mc.icf["O"].upper)
```

`sample_distribution="normal"` and `ci=68` are the default MC convention.  Use `sample_distribution="uniform"` and `ci=90` for workflows that interpret input errors as flat ranges and quote 90 percent confidence intervals.  When `teff_err`, `te_err`, and `ne_err` are zero, the rate grids are identical for all MC calibration draws, so `mc_reuse_rate_grid_cache=True` reuses the expensive PIE backend/rate-grid construction.  This cache is enabled by default and can be disabled with `mc_reuse_rate_grid_cache=False` for cache/no-cache benchmarking.

Set `return_ion_fractions=True` if the two-zone ion fractions are needed for later diagnostics.  They are omitted by default because many abundance workflows need only ICFs:

```python
result = pie.calc_icfs(..., return_ion_fractions=True)
print(result.ion_fractions["low_zone"])
print(result.ion_fractions["high_zone"])
print(result.ion_fractions["mixed"])
```

The same module also computes one-zone PIE ion fractions.  Unlike CIE, PIE ion fractions require a radiation field in addition to electron temperature and density.  The simplest form supplies `logu` directly:

```python
fractions = pie.calc_ion_fractions(
    "O",
    te=11300.0,
    ne=1800.0,
    teff=103000.0,
    logu=-3.5,
    solver="cpp",
)
print(fractions["O III"])
```

A specific ion can be requested directly:

```python
f_oiii = pie.calc_ion_fractions(
    "O III",
    te=11300.0,
    ne=1800.0,
    teff=103000.0,
    logu=-3.5,
)
```

Ion labels are normalized before parsing.  For example, `"O III"`, `"o iii"`, `"o_iii"`, `"O-III"`, `"OIII"`, and `"o3"` all refer to the same spectroscopic stage, and the same conventions apply to other ion stages such as `"O I"`/`"o1"` through `"O IX"`/`"o9"`.

The line-ratio helper `pie.calc_teff_emis(...)` is the appropriate PIE inverse solver for Dopita--Meatheringham-like comparisons, because it fits the nebular observables directly: `[O III] 5007/Hbeta` and `He II 4686/Hbeta`.  It combines CHIANTI [O III] CEL emissivities, H I and He II recombination emissivities, assumed `O/H` and `He/H`, and one-zone blackbody PIE ion fractions.  This function is intentionally separate from the O/He ionic-fraction diagnostics below.  The ionic-fraction diagnostics fit `O++/(O+ + O++)` and `He++/(He+ + He++)`; they are useful physical consistency checks, but they are not calibrated to reproduce the DM90 EC--Teff scale.  The line-ratio solver now also reports abundance feasibility diagnostics: `f_o2_required`, `f_he2_required`, `o_h_min_required`, `he_h_min_required`, and `line_ratio_feasible_from_abundances`.  If a required fraction is larger than unity, the adopted abundance and emissivity set cannot reproduce that line/Hbeta ratio even if all of the element were in the emitting ion.  For example, a very large He II 4686/Hbeta ratio can require a larger `He/H`, a different SED/geometry, or a more complex nebular model before a physical PIE solution exists.  For high-excitation nebulae with very large He II 4686/Hbeta, the adopted He/H abundance strongly controls whether the line-ratio inverse problem is physically feasible.  The solver reports the minimum He/H required by the observed He II/Hbeta ratio before solving for Teff and logU.

```python
res_line = pie.calc_teff_emis(
    te=11300.0,
    ne=1800.0,
    hbeta=100.0,
    oiii_5007=1189.087,
    heii_4686=137.443,
    o_h=4.9e-4,
    he_h=0.10,
    sed="blackbody",
    teff_guess=200000.0,
    logu_guess=-2.5,
)

print(res_line.teff_bb)
print(res_line.logu)
print(res_line.oiii_hbeta_obs, res_line.oiii_hbeta_model)
print(res_line.heii4686_hbeta_obs, res_line.heii4686_hbeta_model)
print(res_line.f_o2_required, res_line.f_he2_required)
print(res_line.line_ratio_feasible_from_abundances)
print(res_line.o_h_min_required, res_line.he_h_min_required)
```

The inverse helper `pie.calc_teff_ions(...)` solves the one-zone problem in the opposite direction: given adjacent O and He ionic abundances, it returns the blackbody-equivalent `Teff` and `logU` that best reproduce `O++/(O+ + O++)` and `He++/(He+ + He++)`.  It uses the same blackbody PIE atomic-rate machinery as `calc_ion_fractions`, but fits `Teff` and `logU` simultaneously with a bounded two-variable least-squares solver rather than assuming `logU`.  The result should be interpreted as a one-zone blackbody-equivalent temperature; if `result.success` is false, no exact one-zone solution was found within the adopted bounds and the returned values are the best bounded least-squares compromise.

```python
res = pie.calc_teff_ions(
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    sed="blackbody",
    teff_guess=100000.0,
    logu_guess=-2.5,
)

print(res.teff_bb)
print(res.logu)
print(res.f_o2_obs, res.f_o2_model)
print(res.f_he2_obs, res.f_he2_model)
```

The companion diagnostic `pie.calc_teff_twozone_ions(...)` remains useful as an ionic-fraction consistency check, but it is not needed for the clean DM90-like line-ratio workflow.  It tests whether the same adjacent O/He ionic abundances can be represented by a two-zone blackbody PIE family.  For each sampled `Teff`, it scans `logU_high` and solves for `logU_low` plus `weight_high` so that the mixed two-zone model matches `O++/O+` and `He++/He+`.  Because this two-zone problem is underconstrained by O and He alone, the result is not a unique Teff.  Version 0.3.44 adds solver-derived representative choices: `representative="softest"`/`"minimum_teff"` reports the lowest-temperature valid two-zone solution, `representative="regularized"` reports the minimum-complexity solution, and `representative="nearest_guess"` preserves the earlier near-guess selection.  The result also reports the sampled Teff range that admits valid solutions.  In v0.3.46 the default Teff upper bound for these O/He PIE inverse diagnostics is 600,000 K, so PB 6-like Dopita--Meatheringham emission-line temperatures around 4e5 K are not artificially excluded by the solver interval.

```python
res2 = pie.calc_teff_twozone_ions(
    te=11300.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    sed="blackbody",
    teff_guess=100000.0,
    representative="softest",
)

print(res2.available)
print(res2.selection_method)
print(res2.teff_bb, res2.teff_min, res2.teff_max)
print(res2.teff_bb_softest, res2.teff_bb_regularized)
print(res2.logu_low, res2.logu_high, res2.weight_high)
print(res2.f_o2_obs, res2.f_o2_model)
print(res2.f_he2_obs, res2.f_he2_model)
```

A complete runnable example is available as `examples/pie_teff_logu_from_o_he.py`.

A plotting example is also included for oxygen one-zone PIE ion fractions. The script `examples/o_pie_ion_fractions_plot.py` writes both PNG and EPS output:

```bash
python examples/o_pie_ion_fractions_plot.py
python examples/o_pie_ion_fractions_plot.py --atomic-data-root /path/to/atomic
python examples/o_pie_ion_fractions_plot.py \
    --out-png oxygen_pie_ion_fractions.png \
    --out-eps oxygen_pie_ion_fractions.eps
```

```{figure} ../generated/oxygen_pie_ion_fractions.png
:alt: Oxygen PIE ion fractions versus log U and effective temperature
:width: 95%

Oxygen one-zone photoionization-equilibrium fractions for O I--O IX from `examples/o_pie_ion_fractions_plot.py`. The top panel shows the ion fractions versus $\log U$ for $T_{\rm e}=10000$ K, $n_{\rm e}=1000$ cm$^{-3}$, and $T_{\rm eff}=100000$ K. The bottom panel shows the same ion fractions versus $T_{\rm eff}$ for $T_{\rm e}=10000$ K, $n_{\rm e}=1000$ cm$^{-3}$, and $\log U=-3$.
```

Alternatively, supply `q_h`, `radius`, and `n_h`; the code computes `U = Q(H)/(4*pi*r**2*n_H*c)`.  The main atomic data used by `pie.py` are Voronov-style collisional ionization fits, Badnell radiative recombination fits, high- and low-temperature dielectronic recombination fits from the Verner atomic-data pages, Verner & Yakovlev partial/subshell photoionization cross sections, and Verner et al. total ground-state photoionization cross sections.  The expected Verner data paths are `atomic/photo/verner96/` and `atomic/photo/verner95/`; older `atomic/heating/` paths are retained as backward-compatible fallbacks.

### 5.7 CIE ion fractions

The `chianti_tools.cie` module reads the CHIANTI ionization-equilibrium file

```text
ioneq/chianti.ioneq
```

from a CHIANTI 6, 7, 8, 9, 10, or 11 data tree.  The file is preserved by
`io.clean_chianti_folder(...)`, so CIE ion-fraction workflows also work with a
cleaned/minimal CHIANTI database.

```python
from chianti_tools import cie

fraction = cie.calc_ion_fraction("O III", 1.0e5, root="/path/to/chianti")
print(fraction)
```

Ion names are flexible:

```python
cie.calc_ion_fraction("O III", 1.0e5)
cie.calc_ion_fraction("o_iii", 1.0e5)
cie.calc_ion_fraction("OIII", 1.0e5)
cie.calc_ion_fraction(("o", 3), 1.0e5)
```

The ion stage is the CHIANTI stage number: stage 1 is neutral, stage 2 is
singly ionized, stage 3 is doubly ionized, and so on.  Therefore `O III`
corresponds to `Z=8`, `stage=3`.

The interpolation is linear in log10 electron temperature and linear in the
tabulated ion fraction:

```python
info = cie.calc_ion_fraction(
    "Fe XVII",
    6.5,
    log_temperature=True,
    return_info=True,
)

print(info["fraction"])
print(info["temperature_range"])
print(info["path"])
```

To inspect the tabulated grid directly:

```python
temperature, fraction = cie.get_ion_fraction_grid("O III")
table = cie.read_ioneq()
```

By default, `calc_ion_fraction(..., method="chianti")` interpolates the
tabulated CHIANTI ion-equilibrium file.  An optional fit-based method is also
available:

```python
f_chianti = cie.calc_ion_fraction("O III", 1.0e5, method="chianti")
f_fit = cie.calc_ion_fraction("O III", 1.0e5, method="fit")
```

The `method="fit"` solver computes an approximate adjacent-stage CIE balance
from the project-root `atomic/` folder:

```text
Voronov (1997) electron-impact collisional ionization
Badnell (2006) radiative recombination
high-temperature dielectronic recombination fits
low-temperature Nussbaumer--Storey dielectronic recombination fits
```

The fit method is useful for generated/analytic CIE experiments and for
benchmarking against the CHIANTI tabulated equilibrium.  It is not the default;
`method="chianti"` remains the recommended production choice when
`ioneq/chianti.ioneq` is available.

A comparison script is included:

```bash
python examples/benchmark_cie_methods.py "O III"
python examples/benchmark_cie_methods.py "Fe XVII" --logT-min 5 --logT-max 8
python examples/benchmark_cie_methods.py --root /path/to/chianti "O III"
```

A plotting example is also included to compare all oxygen ion fractions for the
two CIE methods in a two-panel figure (top: `method="chianti"`, bottom:
`method="fit"`).  The script saves both PNG and EPS output:

```bash
python examples/o_cie_ion_fractions_plot.py
python examples/o_cie_ion_fractions_plot.py --root /path/to/chianti
python examples/o_cie_ion_fractions_plot.py \
    --out-png oxygen_cie_ion_fractions.png \
    --out-eps oxygen_cie_ion_fractions.eps
```

The `--root` option is only needed when the default CHIANTI data root is not
configured, or when you want to override it.

```{figure} ../generated/oxygen_cie_ion_fractions.png
:alt: Oxygen CIE ion fractions from CHIANTI and fit-based methods
:width: 95%

Oxygen collisional-ionization-equilibrium fractions for O I--O IX. The top
panel uses the tabulated CHIANTI `chianti.ioneq` fractions and the bottom panel
uses the fit-based rate-balance method.
```

A command-line example is also included:

```bash
python examples/cie_ion_fraction.py "O III" 1e5
python examples/cie_ion_fraction.py "Fe XVII" 6.5 --log-temperature
python examples/cie_ion_fraction.py --root /path/to/chianti "O III" 1e5
python examples/cie_ion_fraction.py --method fit "O III" 1e5
```

### ORL abundance Monte Carlo

```bash
python examples/orl_abundance_monte_carlo.py
```

This synthetic example is the recombination-line counterpart of `cel_abundance_monte_carlo.py`. It samples Te, ne, Hβ, and recombination-line intensity uncertainties, then propagates them through the generic `rc.calc_abund_rl(...)` dispatcher for He+, He++, C++, C3+, N2+, N3+, and O++.  The example is intended as a compact API demonstration before the larger PB 6 ORL abundance benchmark.  O++ uses O II recombination lines and defaults to SSB17; N2+ uses N II recombination lines and defaults to FSL13. Alternative O II/N II sources can be selected with `--o-ii-source` and `--n-ii-source`.

```bash
python examples/orl_abundance_monte_carlo.py --sample-distribution uniform --ci 90 --list-sources
```

### PB 6 ORL ionic-abundance benchmark

`examples/pb6_mcmc_orl_ionic_abundances.py` is the real-data ORL counterpart of `pb6_mcmc_cel_ionic_abundances.py`. It reads the PB 6 dereddened line intensities from Danehkar (2021) `table4.dat` and compares line-by-line ORL ionic abundances with `table12.dat`. By default, `--condition-mode table10` uses the paper-style PB 6 ORL assumptions, Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3, for both He and heavy-element recombination lines. Use `--condition-mode table7-table8` to test the table7/table8 ORL diagnostic Te/ne values.

```bash
python examples/pb6_mcmc_orl_ionic_abundances.py table4.dat table12.dat table6.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90 \
    --condition-mode table10
```

The ORL and CEL benchmarks are intentionally kept separate. The combined `pb6_mcmc_abundance_analysis.py` example combines their retained samples to compute ADFs, ICFs, and total elemental abundances.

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

### AtomNeb/proEQUIB O II/N II ORL abundance benchmark

For abundance-level validation, `examples/benchmark_atomneb_oii_nii_orl_abundances.py` compares the chianti-tools O II SSB17 and N II FSL13 ORL abundance helpers against AtomNeb-py FITS data evaluated with the embedded proEQUIB-compatible Python helper.  The default benchmark uses O II 4649.13 Å with `I(λ)=1.20` and N II 5679.56 Å with `I(λ)=0.35`, both on the usual `Hβ=100` intensity scale, at `T_e=10000 K` and `n_e=5000 cm^-3`.

Run it with the AtomNeb-py directory that contains `atomic-data-rc`, or set one of the supported environment variables:

```bash
python examples/benchmark_atomneb_oii_nii_orl_abundances.py --base-dir /path/to/AtomNeb-py/atomneb
# or
ATOMNEB_BASE_DIR=/path/to/AtomNeb-py/atomneb python examples/benchmark_atomneb_oii_nii_orl_abundances.py
```

The reference side reads `rc_o_iii_SSB17_orl_case_b.fits` and `rc_n_iii_FSL13.fits` with AtomNeb-py, then evaluates the attached proEQUIB-style `recomb_o_ii_new` and `recomb_n_ii_new` equations.  The chianti-tools side calls:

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

Use `--rtol`, `--atol`, or `--no-check` to control the comparison check.  This benchmark complements `benchmark_atomneb_oii_nii.py`: the older example validates reader wavelength/count compatibility, while the abundance benchmark validates the full emissivity-to-abundance calculation.

### Scalar CEL abundance-solver benchmark

`examples/benchmark_abundance_solvers.py` compares the reference NumPy scalar CEL abundance path with the optional C++ and Fortran scalar abundance backends using `pop_solver="cpp"` and `pop_solver="f90"`. Build the optional libraries first with `make` in `src/chianti_tools/cpp` and `src/chianti_tools/f90`. The Fortran backend now builds with `-ffree-line-length-none` by default.

A second timing example exercises the same abundance calculation in Monte Carlo mode:

```bash
python examples/benchmark_abundance_monte_carlo_solvers.py --nsample 1000
```

This example calls `ct.calc_abundance(..., error_method="mc")` with `pop_solver="numpy"`, `"cpp"`, `"f90"`, `"cpp_fast"`, and `"f90_fast"`.  The abundance API does not use `diag_solver`; `diag_solver` is reserved for diagnostic inversions such as `calc_temperature`, `calc_density`, and `calc_cross_temden`.  For abundance work, `pop_solver="cpp"` and `pop_solver="f90"` select the scalar compiled abundance backends, while `pop_solver="cpp_fast"` and `pop_solver="f90_fast"` select dedicated compiled abundance-Monte-Carlo loop backends.  The C++ fast path also provides `ct_solve_abundance_mc_summary`, a summary-only backend used when `keep_samples=False`.

### Abundance Monte Carlo solver benchmark update

`examples/benchmark_abundance_monte_carlo_solvers.py` keeps samples by default so `numpy`, `cpp`, `f90`, `cpp_fast`, and `f90_fast` can be compared by both summary values and sample arrays. Use `--summary-only` to test the optimized production path where samples are not returned. In v0.2.25/v0.2.26, the compiled fast abundance MC loops precompute collision-transition metadata and line-emissivity coefficients outside the sample loop. The `--summary-only` mode tests the no-sample-return path; timings can remain similar to the default keep-samples mode because the per-sample level-population solve dominates.

The ORL Monte Carlo examples preload H I and source-specific ORL recombination data once before the sample loops, and use vectorized NumPy interpolation for supported cached ORL sources. This avoids repeated `rc_data` file reads for every Monte Carlo draw.

The combined PB 6 post-processing example keeps the ionic-abundance benchmarks separate but combines their retained MC samples for ADFs, ICFs, and total abundances:

```bash
python examples/pb6_mcmc_abundance_analysis.py \
    table4.dat table6.dat table11.dat table12.dat table13.dat table6.dat table8.dat \
    --nsample 10000 --sample-distribution uniform --ci 90
```

The combined script also infers CEL N2+ from N+ with N2+/N+ = O2+/O+ for the PB 6 adf(N2+) comparison, and reports KB94-style adf(O) and adf(N) when `table13.dat` is supplied.

Note for the ApJS 257, 58 PIE benchmark: objects with He II 4686/Hbeta = 0 are included by default, but the default benchmark does not report a single `PIE_Teff`/`logU` for those rows. [O III] 5007/Hbeta alone provides only one detected constraint for the two PIE unknowns Teff and logU, so their default status is `zero_HeII_degenerate`. The `--zero-heii-mode upper-limit` and `--zero-heii-mode fixed-logu` options are available only as conditional diagnostics.

### PIE Teff/logU estimators from [O III]/Hbeta and He II/Hbeta

The benchmark script `examples/benchmark_pie_line_ratio_dm90_apjs257.py` keeps the flux-ratio Teff estimator separate from the abundance-dependent PIE diagnostic. The default benchmark reports a one-zone, flux-proxy PIE estimate using only `[O III] 5007/Hbeta` and `He II 4686/Hbeta` as estimator inputs. Table13 ionic abundances and ionic fractions are not used in the default `PIE_Teff` estimate.

For rows with usable He II, the table reports three temperature constraints:

- `PIE_Teff`: the joint one-zone proxy solution using both [O III] and He II.
- `Teff_O3`: the one-zone solution using [O III] alone.
- `Teff_HeII`: the one-zone solution using He II alone.

A single `logU` column is printed because `Teff_O3` and `Teff_HeII` use the same flux-closure ionization parameter as the joint one-zone proxy. Two-zone diagnostic columns, such as `logU_high` and `weight_high`, are no longer printed by default. Use `--show-twozone-details` when explicitly inspecting optional two-zone fallback rows.

A detailed derivation and method description is available in `docs/teff_pie_methods.md` and `docs/latex/teff_pie_methods.tex`.

### PIE Teff benchmark cache and timing

The ApJS 257, 58 Teff benchmark supports a lightweight Python cache for repeated one-zone PIE proxy evaluations of the O++ and He++ proxy fractions. The cache is local to one script execution and does not change the estimator equations.

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --timing
```

The timing report lists elapsed wall time, scalar cache statistics, grid-cache statistics, the requested and effective backend, C++ fallback counts, and phase-level timers when profiling is enabled. Use `--no-pie-eval-cache` to disable the scalar cache for validation, and use `--pie-cache-digits` to control the log-space rounding used in the cache key.

### PIE Teff solver backend selection

The ApJS 257, 58 Teff benchmark accepts `--solver python`, `--solver cpp`, or `--solver auto` for the flux-proxy PIE Teff/logU evaluations. The default `auto` option tries the optional C++ Teff-grid backend first and falls back to the reference Python/NumPy path if the library is unavailable. Use `--solver python` to force the reference implementation, or `--solver cpp` to require the optional `libctpie.so` backend built from `src/chianti_tools/cpp/ct_pie_backend.cpp`. Use `--pie-cpp-lib /path/to/libctpie.so` to select a specific shared library.

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --solver auto --timing
```

The timing report prints `solver requested`, `solver effective`, and the C++ fallback count. Python still owns branch selection, weak-HeII handling, split-line diagnostics, and status labels; the optional backend accelerates the compiled kernels used where available.

### PIE Teff benchmark profiling and local refinement

The PIE Teff benchmark disables local scalar refinement by default for faster benchmark and single-object API runs. The default solver uses a coarse Teff grid with interpolation. Enable local polishing only when needed:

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

Local refinement is skipped automatically when the coarse-grid minimum is on a Teff bound, since these are usually capped or no-physical-solution cases.

### PIE Teff benchmark grid handling and logU profiling

The benchmark builds Teff grids lazily by default. This matches the API/single-object workflow: only the grid needed for the current `(Te, ne, logU)` is constructed, and split-line diagnostics reuse that same grid. Use `--prebuild-pie-grids` only for whole-benchmark profiling.

Use `--profile-by-logu` to print the rounded grid keys and see which `logU` values are responsible for cache misses:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --solver auto --timing --profile-timing --profile-by-logu
```

### PIE Teff C++ Teff-grid kernel

The flux-proxy Teff benchmark and the public API can use an optional C++ backend for the O/He Teff-grid adjacent-chain kernel when `solver="cpp"` or `solver="auto"` is selected. Python still reads atomic data and evaluates the blackbody photoionization rate arrays, but the full Teff grid of O++ and He++ PIE fractions is normalized in one batched call to `ctpie_eval_ohe_teff_grid_many`. The pure-Python path remains available with `solver="python"` and is the fallback used when the optional `libctpie.so` is unavailable.

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat --solver auto --timing --profile-timing
```

### Faster interpolated PIE Teff grid

The PIE flux-proxy Teff solver uses a coarse default Teff grid of 40 log-spaced points. Accuracy is maintained by sub-grid interpolation: [O III]-only and He II-only diagnostics find residual sign changes and interpolate the crossing in `log10(Teff)`, while the joint [O III] + He II proxy fit uses a three-point parabolic interpolation around the coarse-grid residual minimum. Local scalar refinement remains available with `--proxy-local-refine`, but is disabled by default.

Use a denser grid only when needed:

```bash
python examples/benchmark_pie_line_ratio_dm90_apjs257.py \
    table4.dat table6.dat table13.dat \
    --proxy-grid-size 120 --proxy-local-refine
```

### PIE Teff row timing and strong-HeII early split shortcut

The ApJS PIE Teff benchmark includes `--profile-row-timing`, which prints per-object wall times after the main timing report. This is useful when one difficult object appears to pause row-by-row output.

For strong-HeII/modest-[O III] rows, such as M 3-30, the default benchmark first computes the split-line diagnostics `Teff_O3` and `Teff_HeII`. If the He II-only diagnostic reaches the configured Teff cap while the [O III]-only diagnostic is much cooler, the joint one-zone proxy fit is skipped because the two lines do not admit a common one-zone Teff below the cap. The controls are:

```bash
--profile-row-timing
--proxy-early-split-shortcut
--no-proxy-early-split-shortcut
--proxy-early-split-dex 0.50
```

This shortcut does not change ordinary OIII-only rows or HeII rows with compatible split-line diagnostics.

### Hybrid PIE Teff from ionic abundances

For objects with measured `O+`, `O++`, `He+`, and `He++`, use either the direct helper `pie.calc_teff_hybrid(...)` or the unified dispatcher `pie.calc_teff(..., method="hybrid")`. The helper can work without observed [O III], He II, or Hbeta fluxes: it predicts [O III] 5007/Hbeta and, when `he_plusplus` is supplied, He II 4686/Hbeta from the ionic abundances and emissivities, then calls `calc_teff_emis`. If the one-zone emission-line proxy fails and the full O/He ionic constraints are available, it uses the O/He two-zone machinery also used by `calc_icfs` to estimate `logU_low` and `logU_high` and returns a constrained hybrid Teff diagnostic.

The minimal emission-only call requires `o_plusplus`, `te`, and `ne`. In that mode the routine predicts [O III] 5007/Hbeta and calls `calc_teff_emis` in its OIII-only branch. If `he_plusplus` is also supplied, the routine predicts both [O III] 5007/Hbeta and He II 4686/Hbeta. The two-zone ionic fallback is attempted only when `o_plus`, `o_plusplus`, `he_plus`, and `he_plusplus` are all available.

The final hybrid Teff uses the complete ionic two-zone constraint only when both low- and high-ionization constraints are available. In that case, it summarizes the `Teff_O3_low` and `Teff_HeII_high` estimates. If the ionic fallback is incomplete, the final Teff instead uses the initial split-line summary from `Teff_O3` and `Teff_HeII`, and the status is labeled `hybrid_twozone_ionic_logu_incomplete_split_summary`. This avoids promoting a one-sided value such as `Teff_O3_low` when only one zone is constrained.

```python
from chianti_tools import pie

res = pie.calc_teff(
    method="hybrid",
    te=14220.0,
    ne=1800.0,
    o_plus=4.92764e-5,
    o_plusplus=1.45255e-4,
    he_plus=4.571410e-2,
    he_plusplus=1.028380e-1,
    solver="auto",
)
print(res.teff, res.logu_low, res.logu_high)
```

For an emission-only estimate from O++ alone, omit `o_plus`, `he_plus`, and `he_plusplus`:

```python
res_o3 = pie.calc_teff_hybrid(
    te=11300.0,
    ne=1800.0,
    o_plusplus=1.45255e-4,
    solver="auto",
)
print(res_o3.teff, res_o3.status)
```

If He++ is also available, the helper predicts both [O III] and He II fluxes but still skips the two-zone fallback unless `o_plus` and `he_plus` are supplied:

```python
res_o3_he2 = pie.calc_teff_hybrid(
    te=11300.0,
    ne=1800.0,
    o_plusplus=1.45255e-4,
    he_plusplus=1.028380e-1,
    solver="auto",
)
print(res_o3_he2.teff, res_o3_he2.status)
```

### Hybrid PIE Teff examples

The single-object example `examples/pie_hybrid_teff_pb6.py` calls `pie.calc_teff_hybrid()` for PB 6 using O+/H+, O++/H+, He+/H+, and He++/H+. The routine predicts [O III] 5007/Hbeta and He II 4686/Hbeta from ionic abundances and emissivities at the adopted Te and Ne, then falls back to ionic two-zone logU constraints when the one-zone flux-proxy estimate fails.

```bash
python examples/pie_hybrid_teff_pb6.py
```

For a sample run, `examples/benchmark_pie_hybrid_teff_apjs257.py` reads Danehkar (2021, ApJS, 257, 58) `table4.dat`, `table6.dat`, and `table13.dat`. It uses table4 only to print the empirical DM90 comparison Teff, table6 for CEL physical conditions, and table13 for CEL O+/O++ plus ORL He+/He++ abundances. It selects objects with He++ detections and the required O/He ionic abundances, and prints `DM90_Teff`, `Teff`, `logU_low`, `logU_high`, `weight_high`, `Teff_O3`, `Teff_HeII`, `Teff_O3_low`, and `Teff_HeII_high`.

```bash
python examples/benchmark_pie_hybrid_teff_apjs257.py \
    table4.dat table6.dat table13.dat
```

The companion all-object example `examples/benchmark_pie_hybrid_teff_all_apjs257.py` runs the same hybrid diagnostic for every object/component with a usable CEL O++ abundance. If He++ is unavailable, it predicts only [O III] 5007/Hbeta from O++/H+, Te, and Ne and uses the OIII-only branch of `pie.calc_teff_hybrid()`. If He++ is available, it also predicts He II 4686/Hbeta; if O+, He+, and He++ are all available, the optional two-zone ionic fallback may be used after a failed one-zone emission estimate.

```bash
python examples/benchmark_pie_hybrid_teff_all_apjs257.py \
    table4.dat table6.dat table13.dat
python examples/benchmark_pie_hybrid_teff_all_apjs257.py \
    table4.dat table6.dat table13.dat --require-hepp
```

The companion two-zone-column all-object example `examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py` prints CEL O+/H, CEL O++/H, ORL He+/H, and ORL He++/H explicitly for all objects/components with a usable CEL O++ abundance. Rows with missing He++ follow the OIII-only branch, while rows with the full O+/O++/He+/He++ set can additionally attempt the two-zone ionic logU fallback and report any available `logU_low`, `logU_high`, and `weight_high` diagnostics.

```bash
python examples/benchmark_pie_hybrid_teff_all_two_zone_apjs257.py \
    table4.dat table6.dat table13.dat
```

## 6. Reddening and Extinction

### 6.1 Extinction laws

The `ext` module provides a lightweight reddening/extinction unit with compact public law names.  Wavelengths are in Angstrom unless otherwise noted.  The supported public laws are `GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, and `LMC`.  The Galactic, `GAL2`, `CCM`, `JBK`, and `FM` names follow the pyEQUIB-style interface.  The public `SMC` and `LMC` names intentionally use smooth CCM/O'Donnell-like SMC/LMC-style curves, because the pyEQUIB/IRAF tabulated SMC and LMC curves are not useful for the default comparison plot.

The main entry point is `ext.redlaw(...)`.  It accepts either `ext_law=` or the shorter alias `law=`.  Both keywords mean the same thing, so users can write whichever style they prefer.

```python
from chianti_tools import ext

ext.redlaw(wavelength)                # default: law="GAL"
ext.redlaw(wavelength, ext_law="GAL")
ext.redlaw(wavelength, law="GAL")
ext.redlaw_ccm(wavelength, rv=3.1)
ext.redlaw_gal(wavelength, rv=3.1)
ext.redlaw_gal2(wavelength)
ext.redlaw_jbk(wavelength)
ext.redlaw_fm(wavelength, rv=3.1, fmlaw="GAL")
ext.redlaw_smc(wavelength)
ext.redlaw_lmc(wavelength)

# List all supported public names.
ext.list_ext_laws()
```

For curve plotting it is often more convenient to work with `X(lambda) = A(lambda) / E(B-V) = R_V A(lambda) / A(V)`.  The helper `ext.redlaw_x(...)` returns this quantity directly for the supported public laws.

```python
x_lambda = ext.redlaw_x(wavelength, law="GAL2")
x_fm = ext.redlaw_x(wavelength, law="FM", fmlaw="AVGLMC")
```

A practical choice of law depends on the goal.  Use `GAL` for the standard Galactic Seaton (1979) + Howarth (1983) nebular law used by pyEQUIB/IRAF-style workflows.  Use `CCM` when you explicitly want the Cardelli, Clayton & Mathis law.  Use `GAL2` for Savage & Mathis (1979), `JBK` for Whitford/Seaton/Kaler, and `FM` for Fitzpatrick--Massa/Fitzpatrick curves.  Use `SMC` or `LMC` for smooth SMC/LMC-style curves in plotting and simple dereddening workflows.  The `FM` law supports `fmlaw="GAL"`, `fmlaw="LMC2"`, and `fmlaw="AVGLMC"`.

```bash
python examples/extinction_law_plot.py
```

The script creates {numref}`Figure %s <fig-extinction-law-plot>`.

```{figure} ../generated/extinction_law_plot.png
:name: fig-extinction-law-plot
:width: 75%

Selected extinction laws plotted as $X(\lambda) = A(\lambda) / E(B-V)$ by `examples/extinction_law_plot.py`.
```

### 6.2 c(Hβ) from Balmer decrement

The Balmer-decrement estimator derives `c(Hbeta)` by comparing an observed hydrogen-line ratio with an assumed intrinsic ratio. The example uses the common H alpha/H beta ratio, but the numerator and denominator wavelengths can be changed for other hydrogen-line pairs.

```python
c_balmer = ext.c_hbeta_from_balmer(
    observed_ratio=4.0,
    intrinsic_ratio=2.86,
    wavelength_num=6563.0,
    wavelength_den=4861.0,
)
```

The intrinsic Balmer decrement can also be computed from SH95 H I Case-B emissivities instead of assuming a fixed value:

```python
from chianti_tools import ext, rc

T_e = 10000.0
n_e = 1000.0
observed_ha_hb = 4.0

h_i = rc.read_h_i_aeff(case="b", atomneb_compatible=True)
intrinsic_ha_hb = ext.h_i_balmer_intrinsic_ratio(
    3, T_e, n_e, h_i_aeff_data=h_i
)

c_hbeta = ext.c_hbeta_from_balmer(
    observed_ratio=observed_ha_hb,
    intrinsic_ratio=intrinsic_ha_hb,
    wavelength_num=6562.77,
    wavelength_den=4861.33,
)
```

For high-quality spectra it is better to estimate `c(Hbeta)` from several Balmer lines. The multi-line helper uses Storey & Hummer (1995) H I Case-B predictions, the selected reddening law, weights proportional to the predicted intrinsic line strengths, and optional MC propagation of flux errors:

```python
from chianti_tools import ext, rc

h_i = rc.read_h_i_aeff(case="b", atomneb_compatible=True)
lines = [
    {"label": "B5", "wavelength": 4340.47, "observed": 39.02, "err": 1.5, "err_is_percent": True},
    {"label": "B6", "wavelength": 4101.74, "observed": 20.35, "err": 1.0, "err_is_percent": True},
    {"label": "B7", "wavelength": 3970.07, "observed": 12.54, "err": 0.7, "err_is_percent": True},
]

chb = ext.c_hbeta_from_balmer_multi(
    lines,
    temperature=17990.0,
    density=30400.0,
    h_i_aeff_data=h_i,
    law="GAL",
    error_method="mc",
    nsample=10000,
    ci=90,
)
print(chb.value, chb.err_minus, chb.err_plus)
```

The standard Balmer line metadata can be selected from a built-in list adapted from the pyEQUIB `ext_list.dat` hydrogen entries.  Use `set_name="full"` for B25--B3, `set_name="short"`/`"ic4997"` for the IC 4997 Table 3 subset, or pass explicit wavelengths to `filter_balmer_lines`:

```python
from chianti_tools import ext

all_balmer = ext.balmer_line_list("full", include_halpha=True)
short_balmer = ext.balmer_line_list("short")
selected = ext.filter_balmer_lines(
    observed_lines,
    wavelengths=[3697.15, 3711.97, 4340.47],
    tolerance=1.0,
)
```

The IC 4997 benchmark exposes these choices with `--balmer-set full`, `--balmer-set short`, or `--balmer-set selected --balmer-wavelengths ...`.

The example `examples/ic4997_mcmc_balmer_extinction.py` benchmarks this workflow against the IC 4997 Table 3 extinction values of Danehkar & Parthasarathy (2022, MNRAS, 514, 1217). The example data are available from `https://doi.org/10.26093/cds/vizier.75141217` and `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/MNRAS/514/1217`.

### 6.3 c(Hβ) from radio–Hβ

Estimate the radio Hβ extinction from a 5 GHz radio free-free continuum flux density and observed Hβ flux using the Milne & Aller relation:

```python
c_radio = ext.c_hbeta_from_radio_hbeta(
    s_5ghz_jy=0.10,
    hbeta_flux=1.0e-11,
    temperature=10000.0,
    he_abund=0.11,
    he2_fraction=0.0,
)
```

Here `s_5ghz_jy` is in Jy, `hbeta_flux` is in erg cm^-2 s^-1, `temperature` is in K, `he_abund = N(He)/N(H)`, and `he2_fraction = N(He++)/N(He)`. The shorter name `ext.c_hbeta_from_radio(...)` is an alias for the same estimator:

```python
c_radio = ext.c_hbeta_from_radio(
    s_5ghz_jy=0.10,
    hbeta_flux=1.0e-11,
    temperature=10000.0,
)
```

### 6.4 Dereddening relative line intensities

For Hβ-normalized relative intensities, use:

```text
I(λ) = F(λ) 10^{c(Hβ) f(λ)}
```

In code:

```python
rel_dered = ext.deredden_relflux(
    wavelength=6563.0,
    relflux=286.0,
    m_ext=1.0,
    ext_law="GAL",
)

I_rel = ext.deredden_intensity(
    wavelength=6563.0,
    flux=286.0,
    c_hbeta=0.3,
    relative=True,
)

# Alias with a more explicit name:
I_rel = ext.apply_extinction_correction(
    wavelength=6563.0,
    flux=286.0,
    c_hbeta=0.3,
    relative=True,
)
```

### 6.5 Dereddening absolute fluxes

For absolute observed fluxes, use:

```text
I(λ) = F(λ) 10^{c(Hβ) [1 + f(λ)]}
```

In code:

```python
flux_dered = ext.deredden_flux(
    wavelength=6563.0,
    flux=1.0,
    m_ext=1.0,
    ext_law="GAL",
)

I_abs = ext.deredden_intensity(
    wavelength=6563.0,
    flux=1.0e-13,
    c_hbeta=0.3,
    relative=False,
)
```

Convert between `c(Hbeta)` and `E(B-V)`:

```python
ebv = ext.ebv_from_c_hbeta(c_hbeta)
c_hbeta = ext.c_hbeta_from_ebv(ebv)
```

## 7. X-ray Helpers

The `chianti_tools.xray` module is a lightweight helper layer for X-ray line and band post-processing. It does not require AtomDB/PyAtomDB. The functions are intended for CHIANTI line-only products, optional comparison examples, and post-processing pipelines that need consistent wavelength/energy conversion, line-window selection, band integration, and conversion from emissivity coefficients to local volume emissivities.

### 7.1 Wavelength, energy, and line-window helpers

Use these helpers whenever an X-ray workflow needs to move between Angstrom wavelengths and keV photon energies:

```python
from chianti_tools import xray

energy = xray.wavelength_to_energy_keV(18.967)       # O VIII Ly-alpha, keV
wave = xray.energy_keV_to_wavelength_A(0.654)        # Angstrom
label = xray.xray_band_label(0.5, 2.0)               # "XRAY_0p5_2p0"
```

Backward-compatible aliases are also available:

```python
energy = xray.wavelength_to_keV(18.967)
wave = xray.keV_to_wavelength(0.654)
```

For line/complex extraction on an energy grid, define a wavelength-centered window and convert it to an increasing energy interval:

```python
window = xray.XrayLineWindow("O VIII Ly-alpha", wavelength_A=18.967, half_width_A=0.05)
e_min, e_max = window.energy_range_keV
mask = xray.line_window_mask(energy_grid_keV, wavelength_A=18.967, half_width_A=0.05)
```

### 7.2 X-ray band parsing, masks, and line-only sums

Band strings may be supplied as named internal keys such as `"XRAY_0p5_2p0"`, numeric strings such as `"0.5-2.0"`, or `(emin, emax)` tuples in keV:

```python
band = xray.parse_band("0.5-2.0")
bands = xray.parse_xray_band_list("XRAY_0p5_2p0,0.6-1.0")
soft_bands = xray.xray_band_preset_list("erosita")
all_bands = xray.merge_xray_band_strings(soft_bands, "2.0-10.0")
```

Use masks or sums to select line wavelengths or energy-bin centers inside a band:

```python
mask_wave = xray.in_energy_band(wavelengths_A, "0.5-2.0")
mask_energy = xray.energy_mask(energy_grid_keV, "XRAY_0p5_2p0")
line_band_coeff = xray.band_sum(wavelengths_A, line_coefficients, "0.5-2.0")
```

For named line dictionaries, `sum_lines_by_band(...)` accumulates line-only emissivities into requested bands:

```python
line_coeffs = {"O VIII Ly-alpha": 1.2e-23, "Ne X Ly-alpha": 3.0e-24}
line_waves = {"O VIII Ly-alpha": 18.967, "Ne X Ly-alpha": 12.134}
soft_totals = xray.sum_lines_by_band(line_coeffs, line_waves, ["XRAY_0p5_2p0"])
```

### 7.3 Spectrum integration and photon-to-energy conversion

For binned spectra, the helpers assume `spectral_values` are already integrated per bin. This matches the raw binned arrays used by the optional AtomDB/APEC benchmark example. If a spectrum is differential, multiply by the bin widths before using `integrate_energy_spectrum(...)`.

```python
energy_coeff = xray.photon_spectrum_to_energy_spectrum(
    photon_spectrum,
    energy_grid_keV,
)
soft_coeff = xray.integrate_energy_spectrum(
    energy_grid_keV,
    energy_coeff,
    band="0.5-2.0",
)
coeffs_by_band = xray.spectrum_band_coefficients(
    energy_grid_keV,
    photon_spectrum,
    bands=["0.5-2.0", "2.0-10.0"],
)
```

`photon_spectrum_to_energy_spectrum(...)` multiplies photon-bin values by the bin-center photon energy and by 1 keV in erg, returning energy coefficients in the corresponding energy-bin convention.

### 7.4 CHIANTI line coefficients and local volume emissivity

`ct.calc_emissivity(...)` returns a CHIANTI line coefficient approximately in `erg cm^3 s^-1` per ion per electron. For optically thin local emissivity, multiply by electron density, hydrogen density, elemental abundance, and ion fraction:

```python
j_coeff = ct.calc_emissivity(
    "o_viii",
    temperature=3.0e6,
    density=1.0,
    wave="18.967",
    level_num=80,
)

j_vol = xray.line_volume_emissivity(
    emissivity_coeff=j_coeff,
    electron_density=1.0,
    hydrogen_density=1.0,
    abundance=4.9e-4,
    ion_fraction=0.36,
)
```

For AtomDB/APEC-like energy coefficients, which are already per `n_e n_H`, use:

```python
j_atomdb = xray.atomdb_volume_emissivity(
    energy_coeff=soft_coeff,
    electron_density=1.0,
    hydrogen_density=1.0,
)
```

### 7.5 Wavelength-based CHIANTI transition matching

For X-ray complexes, several radiative components can fall inside one wavelength window. The matching helpers identify CHIANTI level pairs and can prefer transitions that also have collision data:

```python
from chianti_tools import io

aij = io.read_aij("o_viii", level_num=80)
omij = io.read_omij("o_viii", level_num=80)

pairs = xray.match_transition_by_wavelength(
    aij,
    wavelength_A=18.967,
    tolerance_A=0.05,
    omij_data=omij,
)
level_string = xray.levels_string_from_pairs(pairs)
```

The resulting level string can be used with the lower-level emissivity API when explicit level control is needed.

### 7.6 Coronal direct-excitation fallback for high-A resonance lines

For high-A H-like X-ray resonance lines, the n-level population solver may return a zero or tiny upper-level population at low density. The direct-excitation fallback computes a coronal-limit coefficient for the same transition group and selects the larger of the population-solver and direct-excitation values.

```python
coeff, pairs, pop_coeff, direct_coeff = xray.chianti_line_coeff_with_coronal_fallback(
    "o_viii",
    temperature=3.0e6,
    density=1.0,
    wavelength_A=18.967,
    tolerance_A=0.05,
    level_num=80,
)
```

If the transition pairs are already known, call the lower-level pair-based helper:

```python
selected, pop_coeff, direct_coeff = xray.chianti_coeff_for_pairs_with_coronal_fallback(
    "o_viii",
    temperature=3.0e6,
    density=1.0,
    pairs=[(1, 3, 18.973), (1, 4, 18.967)],
    level_num=80,
)
```

`direct_excitation_line_coeff(...)` is available for explicit single-transition checks when the caller already has the relevant `elj` and `omij` data.

### 7.7 AtomDB/APEC benchmark helper functions

AtomDB itself is optional and is not imported by the core package. The helpers below operate on structured arrays and spectra returned by PyAtomDB examples:

```python
mask = xray.atomdb_linelist_mask(
    linelist,
    element=8,
    ion=8,
    wavelength_min_A=18.9,
    wavelength_max_A=19.1,
)
energy_coeff = xray.atomdb_linelist_energy_coeff(linelist, mask=mask)
rows = xray.summarize_atomdb_linelist(linelist, mask=mask)
```

These helpers are used by `examples/benchmark_atomdb.py` to compare CHIANTI line-only coefficients and APEC/CIE line or band coefficients without making AtomDB a dependency of `chianti-tools`.

## 8. Synthetic Emission from 3D Simulations

### BlackHoleWeather multiresolution export

The schema-v2 HDF5 `members` export (including files with a `.rhdf`
extension) is distinct from native Parthenon restart output. The reader
requires `h5py`, uses the original active-cell centers, widths and volumes,
and preserves the exported temperature, density and pressure in physical
units. Only velocity is converted from km/s to cm/s. No voxel averaging
or dense grid is constructed.

```python
from chianti_tools import synth

path = "snapshot_high_turb_02080.rhdf"
meta = synth.blackholeweather_metadata(path)
for cells in synth.iter_blackholeweather(path, chunk_size=65536):
    native_levels = cells.refinement_level
    nH_export = cells.hydrogen_density_exported
    gas_mass = (cells.mass_density * cells.cell_volume).sum()
    # Process this chunk before advancing the iterator.

# Eager access only when sufficient RAM is available:
# cells = synth.read_snapshot(path, format="blackholeweather")
```

The original structured rows are available as `cells.members`, including
source IDs, reference voxel IDs, relative radial velocity, metallicity and
optional subgrid dispersion (NaN means unavailable). These are preserved
as input metadata, not silently substituted for the explicit
`Composition` used by the plasma state. In particular, the exported
hydrogen mass fraction 0.62 is not an abundance mixture. The full table
for snapshot 02080 is about 3.84 GB uncompressed, plus 0.49 GB for
converted velocities; iteration avoids loading the full table.

Use the bundled examples to inspect and visualize the snapshot without
interpolation. A plane coincident with a shared face selects the cell
on its positive-coordinate side using a roundoff-aware half-open rule:

```bash
export PYTHONPATH="$PWD/src"
python examples/inspect_bhw.py snapshot_high_turb_02080.rhdf
python examples/plot_bhw.py snapshot_high_turb_02080.rhdf --axis y \
    --fov 100 20 2 0.2 --out bhw_xz.png
python qualification/synth/qualify_blackholeweather.py \
    snapshot_high_turb_02080.rhdf --reference-snapshot \
    --out blackholeweather_qualification.json
```

M11.1 qualifies schema, physical field alignment, mass, volume and local
geometry; all 18 real snapshot gates passed (481 regression tests passed,
8 skipped). Global active-cell
non-overlap, conservative multiresolution projection
and high-temperature CIE/relativistic spectral treatment are later M11
milestones. The accepted M10 uniform-grid science baseline is unchanged.
The existing M10 projection algorithms are not qualified for this
multiresolution dataset.

### Unified SMR/AMR cells

Every simulation reader now exposes a shared `HydroCells.mesh`
(`synth.MeshInfo`). It retains per-cell refinement levels, grid IDs and
local cell IDs, physical domain bounds, root dimensions when available,
and the provenance and selection convention. The arrays align with the
original physical fields, not with a resampled grid. A cell's volume is
$V_i=\Delta x_i\Delta y_i\Delta z_i$ and its mass is $\rho_iV_i$.
For a uniform Cartesian dyadic hierarchy, each successive level halves
each width and reduces cell volume by a factor of eight.

| Input | Geometry / identity |
|---|---|
| Athena++ `.athdf` | yt active-cell selection; native level and block index |
| AthenaPK `.phdf` | yt active-cell selection; native level and block index |
| AthenaPK `.rhdf` | only yt-compatible primitive-bearing files with full headers; not general restart decoding |
| AthenaK `.bin` | full active Cartesian binary v1.1 meshblocks; native level, file block ordinal |
| AthenaK `.vtk` | exported structured or rectilinear grid; level 0 describes the export only |
| BlackHoleWeather `.rhdf` | original source level and IDs; reference voxels are not mesh IDs |

```python
import numpy as np
from chianti_tools import synth

cells = synth.read_snapshot("superwind.out1.00020.athdf")
levels, counts = np.unique(cells.refinement_level, return_counts=True)
print(dict(zip(levels, counts)))
print(cells.mesh.provenance, cells.mesh.root_dimensions)
print(cells.grid_id[:5], cells.local_cell_id[:5])
print(np.sum(cells.mass_density * cells.cell_volume))
```

IDs identify a cell within one snapshot, not across timesteps. For Athena
native output, the local index convention is
$i_{\rm local}=i+n_x(j+n_y k)$ (zero-based, x fastest); BlackHoleWeather
retains the export's own local ID convention. The original source
refinement cannot be reconstructed from legacy VTK alone. For new
AthenaK runs, choose `file_type = bin` in the output block and output the
Newtonian primitive fields (density, three velocities, pressure or internal
energy density), for full active 3D meshblocks. The binary reader supports
single-file native-endian v1.1 snapshots, not rank fragments, slices,
coarsened or ghost-inclusive output, or relativistic hydrodynamics.

```bash
export PYTHONPATH="$PWD/src"
python examples/inspect_mesh.py snapshot_high_turb_02080.rhdf
python examples/inspect_mesh.py superwind.out1.00020.athdf
```

BlackHoleWeather iteration remains bounded by the input chunk length;
the mesh identity arrays are views of the original member records. Native
Athena readers remain eager in this release. M11.2 validates retained
geometry, alignment and aggregate volume; it does not establish global
leaf non-overlap or gap-free coverage. M11.3 (below) qualifies that geometry;
M11.4 will qualify conservative projection. Do not use the uniform-grid
M10 projection/PPV algorithms as qualified multiresolution synthesis.

See `qualification/synth/M11_2_STATUS.md` for
real uniform superwind and synthetic mixed-level evidence, limits and
workstation instructions.

### Global AMR leaf-cell geometry and conservation

Use `synth.validate_leaf_geometry(cells)` for a full Cartesian,
dyadically refined snapshot or an iterator of chunks. It checks the
native widths and center alignment, per-cell volume, global uniqueness
of source IDs, duplicate physical cells, ancestor/descendant overlap,
full domain coverage and integrated mass/volume. Unknown root dimensions
are inferred from the native widths and levels, not reference voxels.

For maximum level $L$, one level-$\ell$ cell occupies $8^{L-\ell}$ finest
cell equivalents. An exact, disjoint leaf partition satisfies

$$
\sum_i 8^{L-\ell_i}=N_xN_yN_z8^L.
$$

The equality alone is insufficient: overlaps can cancel gaps. The
validator represents the integer lattice positions as 63-bit Morton
keys; a finer key shifted right by $3(\ell_f-\ell_c)$ bits is its
coarse-level ancestor. Sorted keys identify duplicates and overlaps,
and the union of all leaves is counted exactly with integer arithmetic.
The aggregate physical checks are $V=\sum_iV_i$ and
$M=\sum_i\rho_iV_i$.

```python
from chianti_tools import synth
path = "snapshot_high_turb_02080.rhdf"
meta = synth.blackholeweather_metadata(path)
report = synth.validate_leaf_geometry(
    synth.iter_blackholeweather(path),
    expected_mass_g=meta["source_mass_g"],
    expected_cell_count=meta["source_cell_count"],
)
print(report["status"], report["uncovered_finest_cells"])
print(report["duplicate_id_rows"], report["descendant_overlap_cells"])
```

No finest-level dense array is allocated. Field arrays are streamed;
the audit retains sparse O(N) geometry and identity keys. The supported
lattice has at most 21 bits per finest coordinate. Displaced centers,
non-dyadic or stretched coordinates and invalid metadata are rejected.
Coverage is exact on the validated integer lattice, with floating-point
tolerances for physical coordinates and widths. The API returns PASS/FAIL
for topological/conservation checks and raises ValueError for invalid
lattice or metadata. This is a full-domain audit, not a region-selection
operation. M11.3 itself changes no CIE or projection algorithm; see M11.4 for
conservative multiresolution projection.

See `qualification/synth/M11_3_STATUS.md` for the workstation command
and the full-size synthetic 11-level benchmark.

### Simulation readers and physical plasma state

The synthesis interface reads Athena++ ATHDF, AthenaK VTK and AthenaPK PHDF
snapshots. Athena++/AthenaPK require the optional synthesis dependencies
`yt` and `h5py` (install with `pip install 'chianti-tools[synth]'`); AthenaK
uses NumPy. The qualified geometry is a uniform Cartesian lattice.
The default code units are pc, Myr and solar mass; specify other units
with `synth.readers.CodeUnits` when required. The hydrodynamic temperature
is preserved using the specified hydro molecular weight (default 0.61).

```python
from chianti_tools import synth

cells = synth.read_snapshot("simulation.athdf")
composition = synth.Composition({"H": 1.0, "He": 0.1, "O": 4.9e-4})
# Or use an explicitly selected CHIANTI abundance file:
# composition = synth.Composition.from_chianti("path/to/mixture.abund")
plasma = synth.plasma_state(cells, composition, ionization="cie")

Te = plasma.temperature                      # K
ne = plasma.electron_density                 # cm^-3
nH = plasma.hydrogen_density                 # cm^-3
mu = plasma.mean_molecular_weight
n_OVI = plasma.ion_density("O VI")            # cm^-3
```

The illustrative H/He/O mixture is not a full solar abundance table.
Abundances are number ratios relative to H=1; omitted elements have zero
abundance. CIE electron density is obtained from temperature-dependent ionic
fractions. Use `ionization="fully_ionized"` or `ionization="fixed"` with an
explicit `electron_per_hydrogen` for other electron-density conventions
(only the CIE state supports the current emission model). The CIE table
is selected with `root` or `ioneq_path`; out-of-range temperatures raise
unless `bounds="clip"` is explicitly requested. The composition-derived
molecular weight need not equal `plasma.hydro_mu`; the original pressure
and temperature are not overwritten.

### CIE volumetric line emissivity

```python
model = synth.cie_model(plasma)
line = model.line_emissivity("O III", 5008.24, nlevels=5)
epsilon = line.emissivity                    # erg cm^-3 s^-1
```

The optically thin collisionally excited line emissivity is
$\epsilon_{ul}=n_e n_{Z,q}\Lambda_{ul}(T,n_e)$, integrated over all solid angles.
The default method interpolates the atomic coefficient on a log temperature
and log density grid (0.0125 and 0.125 dex); refine as necessary and use
`method="direct"` for small reference samples. The local densities and
ionic fractions are not interpolated. The supplied level count is a cap,
not a convergence guarantee. Use atomic-file wavelengths in Angstrom:
[O III] 5007 in air is approximately 5008.24 in vacuum. The matched
wavelength and transition are returned; `max_delta` controls the tolerance.
No continuum or recombination cascades are included in this synthesis.

### Emission maps and luminosities

```python
L = synth.luminosity(line)                  # erg s^-1
m = synth.project(line, axis="z")           # LOS along z
I = m.surface_brightness                  # erg cm^-2 s^-1 sr^-1
I_arcsec = m.surface_brightness_arcsec2      # erg cm^-2 s^-1 arcsec^-2
pixel_L = m.luminosity_map                  # erg s^-1 per pixel
column = m.column_emissivity                # erg cm^-2 s^-1
F = m.flux(distance_pc=1000.0)              # erg cm^-2 s^-1
```

The intrinsic line luminosity and isotropic intensity are

$$
L=\sum_i\epsilon_i\Delta V_i,\qquad
 I=\frac{1}{4\pi}\int\epsilon\,ds.
$$

The projected luminosity map conserves the same total $L$ along every
Cartesian axis. The column emissivity has no $4\pi$ division; surface
brightness does. The total observed flux in the unobscured Euclidean
far-field approximation is $F=L/(4\pi D^2)$ for distance $D$.
The surface brightness per square arcsecond is the per-steradian intensity
divided by $(180\times3600/\pi)^2$.

For LOS x, the horizontal and vertical axes are y and z; for LOS y, x and
z; for LOS z, x and y. Output arrays have shape (vertical, horizontal),
with increasing physical axes. Edges in cm and pc are available through
`horizontal_edges_cm`, `vertical_edges_cm`, `horizontal_edges_pc` and
`vertical_edges_pc`. Maps require a complete uniform Cartesian lattice,
including potentially unequal spacing between axes; shuffled cells are
supported. Missing or duplicate cells and nonuniform AMR are rejected.
There is no inclination rotation, attenuation, instrumental PSF, FITS WCS
or velocity broadening in this milestone.

```python
import numpy as np
import matplotlib.pyplot as plt

sb = m.surface_brightness_arcsec2
logsb = np.full(sb.shape, np.nan)
logsb[sb > 0] = np.log10(sb[sb > 0])
plt.pcolormesh(m.horizontal_edges_pc, m.vertical_edges_pc, logsb,
               shading="flat", cmap="magma")
plt.gca().set_aspect("equal")
plt.xlabel(m.horizontal_axis + " (pc)")
plt.ylabel(m.vertical_axis + " (pc)")
plt.colorbar(label="log10 surface brightness (erg cm^-2 s^-1 arcsec^-2)")
plt.show()
```

The optional Matplotlib example is `examples/synth_emission_map.py`.
Qualification scripts and their evidence are in `qualification/synth/`.
### Velocity-resolved synthetic observations

```python
velocity_edges = np.linspace(-1000, 1000, 101)  # km/s
q = synth.ppv(line, velocity_edges, axis="z", thermal=True,
              instrumental_fwhm_kms=20)
profile = q.profile()
slit = q.pv(along="x", slit_center_pc=0, slit_width_pc=2)
```

PPV arrays are ordered (velocity, vertical, horizontal); the PV array is
(velocity, position). Channel luminosities are integrated over the bin
(erg s^-1), not per km/s; divide by bin width for spectral density.
`q.surface_brightness` is the channel-integrated intensity per steradian,
and `q.surface_brightness_density` is per km/s. Positive velocity is
recession for an observer on the negative LOS axis; use `los_sign=-1` to
reverse the convention. The matched wavelength remains in Angstrom.

By default cell power is deposited in the channel containing its velocity
(half-open bins, inclusive final edge). Optional thermal Gaussian dispersion
is $\sigma_T=\sqrt{k_BT/m_{ion}}$; instrumental FWHM is converted to sigma
by division by $\sqrt{8\ln 2}$ and added in quadrature. Gaussian weights
are bin-integrated CDF differences. Broadening requires SciPy (included
in the synth extra). Tails outside the chosen velocity window are not
renormalized; inspect `q.input_luminosity`, `q.total_luminosity` and
`q.lost_luminosity` and enlarge the window if necessary. The cube output
is bounded by `max_cube_bytes` (default 512 MiB); working memory is extra.

A full-width slit sums the perpendicular sky dimension. A finite slit
uses the physical center and width in pc on the perpendicular axis, with
fractional boundary-pixel overlap under the uniform intensity assumption.
The qualified grid remains uniform Cartesian; no rotated slits, angular
WCS, PSF, attenuation, continuum, or FITS export is included.

The example `examples/synth_velocity.py` writes a PPV NPZ and a profile/PV
PNG. To regenerate the M10.4 comparison figure directly from retained maps:

```bash
PYTHONPATH="$PWD/src" python examples/synth_superwind_maps.py \
  qualification/synth/evidence_m10_4/projection_maps --out superwind_maps.png
```

For clearer PV diagrams, the plotting examples default to the inferno
colormap and a three-decade log range relative to the displayed PV peak.
Fainter values are masked only for display. The velocity axis automatically
zooms to significant emission; set `--plot-vmax` to a fixed symmetric
display range without changing the simulated velocity bins (`--vmax`).
Use `--cmap gray_r --decades 2` for a grayscale presentation, or
`--absolute` for an absolute luminosity colorbar. Replot an existing cube
without rerunning the simulation or CHIANTI:

```bash
PYTHONPATH="$PWD/src" python examples/plot_synth_velocity.py OIII.npz \
  --plot-vmax 150 --decades 3 --out OIII-pv.png
```

### Advanced viewing geometry and IFU diagnostics

```python
view = synth.ViewingGeometry(inclination_deg=45, azimuth_deg=30,
                             roll_deg=0, origin_pc=(0, 0, 0))
q = synth.view_ppv(line, np.linspace(-1000, 1000, 201), viewing=view,
                   thermal=True, instrumental_fwhm_kms=20)
pv = synth.slit_pv(q, np.linspace(-20, 20, 101), pa_deg=37,
                   center_pc=(0, 0), width_pc=2)
moments = synth.moment_maps(q, min_luminosity=0)
blue = synth.channel_map(q, -100, 0)
```

Inclination is from +z, azimuth is from +x toward +y, roll rotates the
sky basis about the LOS. At all-zero angles the sky axes are x,y and
LOS is z; positive recession is the dot product with the LOS unit vector
(observer on its negative side), or reversed by los_sign=-1.
Coordinates u,v are physical pc relative to origin_pc, not celestial
coordinates. The basis rows are the u,v,LOS unit vectors.

The oblique projection conservatively assigns cell luminosity to the
sky pixel containing the projected cell center. It is not an exact
rotated voxel-footprint or ray integral. Choose a pixel pitch comparable
to cell size and test spatial convergence (overly fine pixels can create
sampling artifacts). Default sky edges enclose the projected domain;
specify pixel_size_pc or explicit uniform sky_edges_pc=(u_edges,v_edges)
for custom sampling or cropping. Spatial and spectral losses are tracked
separately; no renormalization. Axis-aligned synth.ppv is unchanged.

Slit PA is measured from +v toward +u (or the vertical toward horizontal
axis of an axis-aligned cube); slit position zero is center_pc, and
position edges specify length and sampling. Rectangular pixel/slit
overlap is computed geometrically, assuming uniform intensity within
each pixel. Slit luminosities are bin-integrated erg/s.

Channel maps are sums over velocity intervals (fractional bins assume
constant spectral density). Moment 0 is integrated luminosity per pixel;
moment 1 is luminosity-weighted bin-center velocity; moment 2 is its
weighted standard deviation, both km/s. Empty/below-threshold pixels
have NaN kinematics. No instrumental deconvolution or sub-bin correction.

The example examples/synth_view.py exports PPV, moments, a channel map,
rotated slit and six-panel PNG. Color and grayscale PV styles remain
available via --cmap inferno or --cmap gray_r and --decades. This milestone
does not implement AMR, exact ray tracing, spatial PSF or FITS/WCS.

The full IFU line profile and the spectrum integrated over a finite slit
are different spatial apertures. Compare their shapes using separately
peak-normalized profiles in synth_view.py; actual slit luminosity
fraction is annotated. Integrating the PV array over position gives the
slit spectrum, not the full IFU spectrum.

To make a velocity-channel mosaic directly from a saved PPV NPZ:

```bash
PYTHONPATH="$PWD/src" python examples/plot_synth_channels.py OIII_view45.npz \
  --vmin -120 --vmax 120 --dv 20 --sky-limit 18 \
  --cmap inferno --decades 3 --out OIII_channels.png \
  --profile-out OIII_profiles.png --maps-out OIII_channels.npz
```

Each panel integrates an interval of velocity channels, with a common
logarithmic intensity scale across panels. The optional contour is 10%
of the full integrated-map peak, not an observed reference image.
Use --cmap gray_r --decades 2 for grayscale, or --no-contour to
omit the reference. The sky crop and contrast only affect display.
No smoothing/interpolation of the sky data is performed.

### Instrumental response and detector sampling

Generate a thermal-only PPV cube before applying a new instrumental LSF.
Do not include the same LSF twice.

```python
q = synth.view_ppv(line, np.linspace(-1000, 1000, 201),
                   viewing=view, thermal=True)
obs = synth.observe(q, distance_pc=1e6, psf_fwhm_arcsec=0.6,
                    pixel_scale_arcsec=0.2, resolving_power=15000,
                    velocity_edges_kms=np.linspace(-150, 150, 31))
observed_cube = obs.cube
counts = synth.detector_counts(obs, exposure_s=100,
                              collecting_area_cm2=1000, throughput=0.3,
                              background_e=1, read_noise_e=2,
                              sample=True, seed=42)
```

The PSF is an axis-aligned separable Gaussian; specify FWHM in physical pc
or arcsec (scalar or horizontal/vertical pair). The LSF is Gaussian
with FWHM in km/s or c/R under the narrow-line approximation. The response
integrates Gaussian transfer probabilities over both input and output
bins, assuming constant luminosity density within each input voxel.
Without broadening, transfer is exact geometric bin overlap. The
default window matches input; set uniform physical sky edges or angular
sampling, and arbitrary increasing velocity edges, for rebinning.
Angular offsets use the small-angle Euclidean approximation.
The exterior is zero-filled; never renormalize clipped PSF/LSF tails.
`source_luminosity`, `spatial_lost_luminosity` and
`spectral_lost_luminosity` refer to the supplied PPV window, not
unobserved simulation cells. The response preserves intrinsic inputs.
`obs.cube` is a PPVCube suitable for profiles, moments, slits and channels.
`obs.viewing` retains an input oblique view if available.
The output instrumental FWHM records nominal quadrature combination,
not an exact fit to the post-binning profile.

If the input has nonzero instrumental FWHM, a further LSF raises unless
allow_additional_lsf=True explicitly requests a second convolution.
The memory guard covers individual intermediate arrays, not total RSS.
Flux is L/(4*pi*D^2), in erg cm^-2 s^-1 per voxel. Detector expectations
use rest-wavelength photon energy, constant throughput, and one electron
per detected photon. Background is expected electrons per voxel.
Optional Poisson draws and Gaussian read noise use a seeded NumPy RNG.
Negative read-noise samples are allowed; counts are never substituted for
luminosities. No wavelength-dependent throughput, real instrument
calibration, saturation or cosmological distances; FITS/WCS export is described in M10.8 below.

Apply a spatial response to a previously broadened example without a new LSF:

```bash
PYTHONPATH="$PWD/src" python examples/synth_instrument.py OIII_view45.npz \
  --distance-pc 1000000 --psf-arcsec 0.6 --pixel-arcsec 0.2 \
  --vmax 150 --channels 15 --exposure 100 --area-cm2 1000 \
  --out OIII_instrument
```

### FITS/WCS synthetic observations

Install the optional synthesis dependencies (including Astropy), or install
Astropy in the existing source-testing environment. Export an intrinsic
PPV or instrument-response product:

```python
from chianti_tools import synth
synth.write_fits(obs, "OIII_IFU.fits", spectral_axis="wavelength",
                 quantity="flux_density", sky_center_deg=(180., 30.),
                 sky_pa_deg=27., detector=counts, chianti_version="11.0.2")
```

The same cube supports `velocity` (optical recession, km/s), `wavelength`
(vacuum Angstrom), and `energy` (keV), using the matched rest wavelength:
lambda = lambda0(1 + v/c), E = hc/lambda. These coordinates represent
the same line and luminosity; energy channels reverse order. Native energy
bins are nonuniform and use ENER-TAB; explicit ascending `spectral_edges`
can instead conservatively rebin onto a desired grid, assuming uniform
density in native velocity bins. Rebinning noisy detector data is rejected.
Exact channel boundaries are in AXES; tabular WCS interpolates centers.
The exported NumPy shape is (spectral, vertical, horizontal); FITS axes
are horizontal, vertical, spectral. The physical sky axes use pc; distance
plus sky center enables ICRS TAN WCS. At PA zero +u is west and +v north;
PA is measured north through east for +v. Pointing is chosen by the user,
not inferred from the simulation. No observer-frame correction or redshift
is applied.

SCI stores the selected quantity (default integrated luminosity per voxel;
also luminosity_density, flux, flux_density or surface_brightness).
Flux = L/(4 pi D^2); density divides by the exact output channel width.
LUMINOSITY always retains integrated power, AXES contains exact bin edges
and native velocity bounds, SPECTRUM contains integrated and differential
luminosity, and MOMENT0/1/2 store luminosity, velocity centroid and velocity
dispersion. EXPECT, BACKGROUND, VAR and COUNTS are optional detector
extensions, with VAR the model Poisson plus read-noise variance in electron
squared, not calibration uncertainty. Checksums are written in all HDUs.
For tabular WCS use the full HDUList:
```python
from astropy.io import fits
from astropy.wcs import WCS
with fits.open("OIII_IFU.fits", checksum=True) as f:
    wcs = WCS(f["SCI"].header, fobj=f)
    cube = f["SCI"].data
```

Use synth.write_fits for LineEmission (Cartesian 3D emissivity), EmissionMap,
PV and LineProfile; synth.write_channel_fits for a selected velocity range.
For existing saved intrinsic or instrument NPZ:
```bash
PYTHONPATH="$PWD/src" python examples/synth_fits.py OIII_instrument.npz \
  --spectral-axis wavelength --quantity flux_density \
  --ra 180 --dec 30 --pa 27 --out OIII_IFU.fits
```

No calibration-specific instrument format, real observation metadata,
cosmological redshift, noise covariance, or AMR rasterization is implied.
Astropy validation covers WCS including -TAB; external viewers may have
limited tabular-axis support and are not yet qualified.

### Spatial region selection

Select a region of a Cartesian MHD snapshot without changing the parent grid,
its temperature, density, velocity, or volume. Use physical pc (default) or cm.
All primitive boundaries are closed; complement is relative to the parent
domain. The following example selects a shell intersected with an oblique slab:

```python
from chianti_tools import synth
import numpy as np

cells = synth.read_snapshot("superwind.out1.00020.athdf")
shell = synth.shell(center=(0, 0, 0), inner_radius=10, outer_radius=15)
slab = synth.slab(center=(0, 0, 0), axis=(1, 0, 1), thickness=8)
selection = synth.select_region(cells, shell & slab, method="fractional",
                                subdivisions=4)
print(selection.effective_volume_pc3, selection.selected_cells,
      selection.partial_cells)
state = synth.plasma_state(selection, synth.Composition(
    {"H": 1, "He": .1, "O": 4.9e-4}))
line = synth.cie_model(state).line_emissivity("O III", 5008.24, nlevels=5)
m = synth.project(line, axis="z")
q = synth.ppv(line, np.linspace(-150, 150, 61), axis="z", thermal=True)
```

Alternatively compute an unselected intrinsic line once, then use
`selection.apply(full_line)` for each independent region. The intrinsic
emissivity is unchanged, including outside the region; the CIE solver still
operates on the full parent state so the interpolation grid is identical.
The selected luminosity is

```text
L_region = sum(epsilon_i * DeltaV_i * w_i)
V_region = sum(DeltaV_i * w_i)
```

where a center selection has weights 0 or 1, and a fractional selection
has weights from 0 to 1. A single box or a Boolean expression made entirely
of axis-aligned boxes uses exact rectangular overlap. Other fractional
expressions use a uniform midpoint grid of `subdivisions**3` subcells;
conservative interior/exterior tests avoid sampling cells away from boundaries.
Increase subdivisions and check convergence. Thin structures can be missed
at coarse resolution; subdivision is not a bound on integration error.
For mixed shapes, all Boolean operations are evaluated at identical sample
points; a separately evaluated exact box need not match its sampled
contribution in a mixed expression.

Geometry factories:

```python
box = synth.box(xlim=(-10,10), ylim=(-8,8), zlim=(-15,15))
sphere = synth.sphere(center=(0,0,0), radius=12)
shell = synth.shell(inner_radius=10, outer_radius=15)
cylinder = synth.cylinder(axis=(1,0,1), radius=5, height=20)
cone = synth.cone(axis=(0,0,1), half_opening_angle=35, outer_radius=20)
bicone = synth.bicone(axis=(0,0,1), half_opening_angle=35,
                      inner_radius=2, outer_radius=20)
slab = synth.slab(axis=(0,0,1), thickness=4)
region = ((shell | bicone) & box) - sphere
```

Cylinder height is total axial length. Cones have spherical radial bounds
(not axial truncation), half-opening angle in degrees. Slab thickness is total
normal width. Operators `&`, `|`, `-`, `~` mean intersection, union,
difference and complement; use parentheses for clarity. Empty selections
are valid, with zero selected luminosity. Apply a selection only once;
combine regions before sampling rather than multiply independently sampled
weights. Preserve the original lattice, including cells with zero weight.
Oblique views still deposit selected cell luminosity at the parent cell center;
fractional selection is not geometric subcell image deposition.

Maps, PPV, PV, profiles, instrumental response and derived FITS products
inherit selected luminosity. Intrinsic emissivity FITS retains SCI (unweighted)
and, for selected lines, adds REGWEIGHT (dimensionless) and EFFEMIS
(weighted volume emissivity). Region metadata in the primary header includes
REGMETH, REGSUB and REGVOL (cm^3). Other FITS products contain selected
luminosity, not the full region expression; keep the selection/NPZ for
provenance. Read and plotting example:

```bash
PYTHONPATH="$PWD/src" python examples/synth_regions.py \
  ../athena/athenapp/superwind.out1.00020.athdf \
  --region shell --inner-radius 10 --radius 15 --method fractional \
  --subdivisions 4 --thermal --fits --out OIII_shell
```

Physical plasma filtering and exhaustive region-aware scientific validation
are separate M10.10 and M10.11 milestones. The current projection restrictions
(complete nonoverlapping uniform Cartesian parent lattice) remain unchanged.

### Physical plasma filtering

A physical filter selects original cell-averaged fields, without changing
temperature, density, velocity, composition, ion fraction, pressure, intrinsic
emissivity, or the parent lattice. Range boundaries are inclusive; omit either
bound with `None`. Boolean operators `&`, `|`, `-`, `~` mean intersection,
union, difference and complement, with parentheses recommended. For a
geometric volume fraction $w_i$ and physical membership $m_i$ (0 or 1),
the effective volume weight is $w_i m_i$; no subcell physical reconstruction
is assumed.

```python
from chianti_tools import synth
import numpy as np

cells = synth.read_snapshot("superwind.out1.00020.athdf")
composition = synth.Composition({"H": 1, "He": .1, "O": 4.9e-4})
plasma = synth.plasma_state(cells, composition)
cool = synth.field_range("temperature", 1e4, 1e5)
dense = synth.field_range("electron_density", lower=1)
oxygen = synth.field_range("ion_fraction", .01, ion="O III")
outflow = synth.field_range("radial_velocity_kms", 50,
                            center_pc=(0, 0, 0))
geometry = synth.select_region(cells, synth.shell(
    inner_radius=10, outer_radius=15), method="fractional")
selection = synth.filter_plasma(plasma, cool & oxygen & dense,
                               geometry=geometry)
full = synth.cie_model(plasma).line_emissivity("O III", 5008.24, nlevels=5)
line = selection.apply(full)
image = synth.project(line)
cube = synth.ppv(line, np.linspace(-150,150,61), thermal=True)
```

Alternatively construct a selected model using `synth.cie_model(selection.state())`.
The selected state retains the same full-domain CIE interpolation grid.
For hydro-only predicates use `synth.filter_cells(cells, cool & outflow)`,
then pass that selection to `synth.plasma_state(selection, composition)`.
For plasma-dependent predicates use `filter_plasma` after constructing the
state; do not rebuild that state with a different composition after
selection. If a plasma already has an ordinary geometric selection,
`filter_plasma` inherits it. Combine multiple physical predicates before
making a selection instead of applying filters sequentially.

| Field string | Unit or interpretation |
| --- | --- |
| temperature | K |
| mass_density | g cm^-3 |
| pressure | dyn cm^-2 |
| hydrogen_density, electron_density, nuclei_density | cm^-3 |
| electron_per_hydrogen, mean_molecular_weight | dimensionless |
| vx_kms, vy_kms, vz_kms | signed Cartesian km/s |
| speed_kms | magnitude in km/s |
| los_velocity_kms | dot product with supplied unit-normalized axis, km/s; positive along axis |
| radial_velocity_kms | signed outward velocity from center_pc, km/s; zero at exact origin |
| ion_fraction, ion_density | explicit ion string; dimensionless or cm^-3; requires CIE state |
| passive_scalar | explicitly loaded native scalar values; no assumed physical units |

Example of loading a scalar from a snapshot in which the native field
is called `tracer` (substitute the actual field name in your file):

```python
cells = synth.read_snapshot("snapshot.athdf", scalars={"wind": "tracer"})
wind = synth.field_range("passive_scalar", .5, scalar="wind")
selected = synth.filter_cells(cells, wind)
```

All three readers accept the same optional alias-to-native-name mapping.
Missing or ambiguous fields raise errors. Scalars are aligned, finite,
read-only arrays in `cells.passive_scalars`; no guessed conversion from
conserved scalar density to mass fraction is performed. Inspect the native
definition before choosing a threshold. A user-supplied aligned mapping may
also be attached with `dataclasses.replace(cells, passive_scalars=...)`.
The supplied superwind qualification does not assume a tracer exists.

The combined selection exposes `mask`, `weights`, `matching_cells`
(before geometry), `selected_cells` (after geometry) and effective volume.
An empty physical selection is valid, giving zero luminosity. A selected
emissivity FITS retains intrinsic SCI, combined REGWEIGHT, EFFEMIS,
FILTMASK, and GEOWEIGHT if geometry was supplied. Physical predicate
provenance is recorded in the primary header HISTORY. Keep the original
selection or NPZ for derived observation provenance. There is no change to
the accepted intrinsic atomic calculations, and filtering does not yet
reduce the computational cost of these calculations.

```bash
MPLBACKEND=Agg PYTHONPATH="$PWD/src" python examples/synth_filters.py \
  ../athena/athenapp/superwind.out1.00020.athdf \
  --temperature 10000 100000 --ion-fraction-min .01 --shell 10 15 \
  --thermal --fits --out OIII_filtered
```

Use `examples/synth_filter_phases.py` for a geometry and temperature phase
slice without CHIANTI data.

### Region-aware scientific validation

For intrinsic emissivity $\epsilon_i$ and cell volume $V_i$, geometric
weight $w_i$ and physical mask $m_i\in\{0,1\}$, the selected luminosity is

$$
L_{R,m}=\sum_i\epsilon_i V_i w_i m_i.
$$

The discrete identities $w_i+(1-w_i)=1$ and $w_im_i+w_i(1-m_i)=w_i$
require corresponding luminosity, map and PPV partitions to sum to their
parent products. Linear noise-free instrumental response preserves these
partitions. Spatial and spectral window losses must be accounted for
separately; detector noise does not satisfy deterministic additivity.

For box regions the independent reference is the product of the three
overlap lengths divided by the cell volume. For a sphere the analytical
volume is $4\pi R^3/3$; curved-boundary weights use midpoint quadrature.
Evaluate convergence at 1, 2, 4, 8 subcells per axis (not necessarily
monotonic). Only the diagnostic partial-cell count treats fractions
within $10^{-12}$ of endpoints as full/empty; actual weights are unchanged.

See qualification/synth/M10_11_STATUS.md for the three-reader, three-line
qualification command, conservation thresholds, independent FITS checks
and local evidence. The plotting example is
examples/plot_region_validation.py. Full real-data acceptance requires
the complete CHIANTI database.

### Conservative multiresolution projection

For a qualified Cartesian leaf partition, let cell i have intrinsic
volume emissivity $\epsilon_i$, widths $\Delta x_i,\Delta y_i,\Delta z_i$,
and physical volume $V_i$. For an axis-aligned pixel p and optional
line-of-sight depth window, intersect the cell's physical intervals with
the pixel prism. Let $d_{i,p,a}$ be the corresponding overlap length
along coordinate a. The luminosity and isotropic intensity are

$$
L_p=\sum_i\epsilon_i V_i\prod_{a=x,y,z}\frac{d_{i,p,a}}{\Delta a_i},
\qquad I_p=\frac{L_p}{4\pi A_p}.
$$

The volume map uses the same overlap weights without emissivity.
The effective path length is $V_p/A_p$. Full coverage conserves
$\sum_p L_p=\sum_i\epsilon_i V_i$; cropped maps report the luminosity
outside the prism separately. Arbitrary increasing pixel edges are
supported, including unequal pixel areas. All arrays have shape
(vertical, horizontal), and edges are in cm. This is piecewise-constant
native-cell reconstruction, not interpolation to a finest-level grid.

```python
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
edges = np.linspace(-10, 10, 513) * 1000 * PC
# Geometry/mass-column test: unit specific power, 1 erg/s/g (not CIE).
m = synth.project_amr(
    synth.iter_blackholeweather("snapshot_high_turb_02080.rhdf"),
    lambda c: c.mass_density, axis="y",
    horizontal_edges_cm=edges, vertical_edges_cm=edges,
)
print(m.total_luminosity, m.lost_luminosity)
# For this proxy only, column_emissivity is numerically in g/cm^2.
```

For actual emissivity on an already loaded native mesh, pass the aligned
`LineEmission` from `synth.cie_model(plasma).line_emissivity(...)`:
`synth.project_amr(cells, line, axis="y", horizontal_edges_cm=edges,
vertical_edges_cm=edges)`. CIE validity and atomic grid convergence
must be checked independently. A streaming callable may return an
emissivity vector or a matching intrinsic LineEmission per chunk.
Pre-selected LineEmission objects are rejected: scalar fractional
region weights cannot reconstruct exact spatial footprints. Use
pixel bounds and `depth_cm=(lower, upper)` for exact box clipping.
Only axis-aligned projections are implemented here; arbitrary viewing
angles, AMR PPV, and efficient shared atomic grids for large runs are
separate developments. The existing uniform-grid `synth.project` is unchanged.

See `qualification/synth/M11_4_STATUS.md` and
`examples/synth_amr_projection.py`. 

### Chunk-based and out-of-core processing

`synth.iter_snapshot` yields aligned chunks of native active cells.
BHW uses HDF5 row reads; Athena++ and AthenaPK use one yt native
I/O meshblock at a time; AthenaK native binary uses one block at a time.
The legacy VTK parser remains eager: explicitly supply
`allow_eager=True` for VTK. The caller-facing row bound does not
eliminate the underlying native meshblock or grid index memory.
No uniform covering grid is made.

```python
from chianti_tools import synth
chunks = synth.iter_snapshot("snapshot_high_turb_02080.rhdf",
                             chunk_size=65536)
# Test field only: numerical mass proxy for unit specific power, not CIE.
summary = synth.write_emission_store(
    "snapshot_emission.h5", chunks, lambda c: c.mass_density,
    label="mass proxy (1 erg/s/g)", compression="lzf")
```

A completed HDF5 emission store contains aligned cgs cell geometry,
hydrodynamic fields, native IDs and auxiliary BHW member fields, plus
one intrinsic emissivity vector, label, metadata and integrated totals.
It is self-contained, with chunk-level checksums, explicit completeness
and atomic no-overwrite publication. All arrays may be replayed in a
different chunk size without the input simulation or atomic database:

```python
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
edges = np.linspace(-10, 10, 513)*1000*PC
m = synth.project_amr(
    synth.iter_emission_store("snapshot_emission.h5", chunk_size=32768),
    axis="y", horizontal_edges_cm=edges, vertical_edges_cm=edges)
```

The total luminosity is $L=\sum_b\sum_{i\in b}\epsilon_i V_i$.
An evaluator is called once for each input batch; the returned vector
(or intrinsic matching LineEmission) is consumed immediately. For
geometry already validated in M11.3, replay and direct projection
must agree to numerical precision. A small caller-owned map remains
in memory. The stored per-cell fields are on disk, not in RAM. The
store is a single-line replay product, not a shared multi-line atomic
cache; large PPV output buffers, extreme-temperature policies, atomic
table caching and C++ acceleration are later milestones.

Use `examples/synth_stream.py` for mass proxy or explicit CIE input
with a CHIANTI abundance file. CIE uses strict temperature bounds (the
BHW snapshot extends outside those bounds; use the M11.7 selected evaluator below).
No implicit extrapolation is performed. Per-chunk CIE grids are not yet
shared, so different chunk sizes can lead to different interpolation
errors. See `qualification/synth/M11_5_STATUS.md`.

### Multiresolution PV, PPV and IFU synthesis

The axis-aligned native-leaf PPV projector reuses the M11.4 exact
rectangular overlap. For pixel p and velocity channel k, with LOS
bulk velocity $u_i$, cell emissivity $\epsilon_i$, overlap volume
$\Delta V_{i,p}$ and Gaussian dispersion $\sigma_i$,

$$
L_{k,p}=\sum_i\epsilon_i\Delta V_{i,p}
\left[\Phi\left(\frac{v_{k+1}-u_i}{\sigma_i}\right)
-\Phi\left(\frac{v_k-u_i}{\sigma_i}\right)\right],
$$

where $\Phi$ is the standard normal CDF and
$\sigma_i^2=k_BT_i/m_{\rm ion}+\sigma_{\rm inst}^2$ (convert to
km/s and omit unrequested broadening). For zero dispersion use a
half-open velocity bin, including the final right edge. Gaussian wings
outside the velocity window are not renormalized. Spatial and spectral
losses are accumulated independently:

$$
L_{\rm input}=\sum_{k,p}L_{k,p}+L_{\rm spatial\,loss}
+L_{\rm spectral\,loss}.
$$

The spatial loss includes FOV/depth clipping; the spectral loss is
computed only for the retained spatial volume. The projected PPV
luminosity is integrated over each velocity bin and pixel. Intensity is
$L_{k,p}/(4\pi A_p)$. Bin-center moments, finite slit PV, rotated
sky-aperture PV, spectra and fractional velocity-channel maps reuse
M10 observation functions. Slit extraction assumes constant intensity
within each output sky pixel, as before.

```python
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC

# Replay a qualified intrinsic single-line M11.5 store.
edges = np.linspace(-10, 10, 257)*1000*PC
q = synth.ppv_amr(
    synth.iter_emission_store("OIII_emissivity.h5"),
    np.linspace(-1000, 1000, 201),
    ion="O III", wavelength=5008.24,
    axis="y", horizontal_edges_cm=edges, vertical_edges_cm=edges,
    thermal=True, instrumental_fwhm_kms=20,
    output_dir="OIII_ppv")
pv = q.pv(slit_center_pc=0, slit_width_pc=1000)
moments = synth.moment_maps(q)
channel = synth.channel_map(q, -100, 0)
synth.write_fits(q, "OIII_IFU.fits", spectral_axis="wavelength")
```

Supply the actual matched rest wavelength from the store's emissivity
calculation. Use a native intrinsic LineEmission directly as the first
argument instead of a store if already loaded. Streamed callbacks and
paired intrinsic arrays also work; their ion/wavelength are explicitly
declared by the caller. With output_dir a new NPY memmap and JSON
metadata are published in a directory; reopen with
`synth.load_amr_ppv("OIII_ppv")`. Without it, max_cube_bytes guards the
resident cube. Scratch allocations are bounded by cell and intersection
batches plus output sky planes; OS page cache may use additional memory.
Existing FITS export and instrument convolution may allocate larger
arrays (FITS requires uniform spatial edges; velocity edges may be
nonuniform). FITS records original source luminosity, retained sky
luminosity and spatial and spectral losses. Arbitrary oblique AMR
viewing is not certified here; the LOS is x, y or z. Rotated slit
extraction operates on the resulting sky plane. The existing M10
view_ppv algorithm is unchanged. The nonrelativistic velocity model
and optically thin CIE assumptions require physical validation for
fast/hot jet material.

The BHW example uses a mass-weighted kinematic proxy, not an emission
line; extreme-temperature CIE policies are introduced in M11.7 below;
large-scale atomic-grid optimization remains M11.8. See
`examples/synth_amr_ppv.py` and `qualification/synth/M11_6_STATUS.md`.
### Multiphase plasma filtering and temperature support

`MultiphaseCIE` is an opt-in evaluator for native leaf chunks. The legacy
`plasma_state` and `cie_model` numerical algorithms and defaults are unchanged.
Select the composition explicitly; the original hydro temperature and pressure
are never overwritten. Numerical temperature support is the intersection of
the actual CIE equilibrium table, the collision solver's interpolation grid,
and optional narrower user limits. The collision grid is not a guarantee of
physical validity of every raw Burgess–Tully fit, nor does numerical support
establish low-density CIE or a relativistic plasma model.

- `bounds="raise"` (default): fail on selected unsupported cells.
- `bounds="mask"`: calculate only supported selected cells. Unsupported or
  excluded emissivity and model temperature are NaN (unknown or not evaluated).
- `bounds="clip"`: approximate both equilibrium and excitation at the nearest
  numerical support boundary; count clipped cells separately. This is not
  extrapolation or a validated treatment of extreme-temperature gas.

For the original temperature $T_i$ and user phase edges $b_j$, a phase is
$[b_j,b_{j+1})$; the first and last phases are open-ended. Inclusive range
predicates from M10.10 are unchanged. `phase_filter` constructs half-open
predicates. `audit_phases` computes independent whole-domain and selected
counts, mass $\sum_i\rho_i V_i$, volume $\sum_i V_i$, field extrema, support
partitions, and overlapping hot/rapid diagnostics. Invalid nonfinite or
nonpositive thermodynamic fields raise rather than being silently dropped.
Default phase edges are illustrative (1e4, 1e5, 1e6, 1e8 K); the user can
replace them. Neither rapid (default speed >= 0.01c) nor hot (default T >=
1e9 K) flags imply automatic exclusion. Use explicit filters when required.

```python
from chianti_tools import synth

comp = synth.Composition.from_chianti("chosen.abund")
pred = synth.phase_filter(1) & synth.field_range("speed_kms", upper=3000)
ev = synth.MultiphaseCIE(comp, "O III", 5008.24, root="chianti",
    ioneq_path="chianti/ioneq/chianti.ioneq", nlevels=5,
    bounds="mask", predicate=pred, sink_radius_pc=3.052,
    composition_metallicity_solar=1.0, pop_solver="numpy")
source = "snapshot_high_turb_02080.rhdf"
report = synth.audit_phases(synth.iter_snapshot(source),
    temperature_bounds=ev.temperature_bounds, predicate=pred,
    sink_radius_pc=3.052)
# Supply allow_composition_mismatch=True only if the chosen abundance
# convention intentionally differs from the BHW export assumptions.
meta = synth.write_emission_store("OIII_selected.h5",
    synth.iter_snapshot(source), ev, label="O III selected CIE contribution")
for result in synth.iter_selected_emission_store("OIII_selected.h5"):
    print(result.summary())
```

BHW exported hydrogen mass fraction is checked against the chosen mixture
(default absolute tolerance 0.01); an explicitly declared solar metallicity
scale is compared against the export assumption when both are available.
Solar scale is not inferred from arbitrary abundance files. Exported nH and
metallicity are not silently used to change the mixture. Any allowed mismatch
is recorded. Provenance records the root, version if available, equilibrium
and collision file checksums, matched transition, abundance ratios, policies
and selection. Whole-cell center geometry (including optional sink exclusion)
is not an exact curved subcell intersection: use AMR pixel/depth clipping for
exact rectangular observation windows.

`SelectedEmission.status`: 0 excluded, 1 supported/calculated, 2 below
support, 3 above support, 4 clipped below, 5 clipped above. The calculated
contribution is $\epsilon_i$ for status 1/4/5 and a bookkeeping zero otherwise;
NaN in `emissivity` means no atomic prediction was made. A calculated zero
with status 1/4/5 is different. The summed contribution is not total physical
emission of the source if any cells were omitted. The HDF5 selected-store v2
schema keeps the full original geometry, status and model temperature per
cell, plus selection totals and provenance. Legacy v1 intrinsic stores
remain unchanged; older readers reject v2. To explicitly project selected
contributions, use `iter_emission_store(path, allow_selected=True)`; the
normal replay default rejects selected stores. Preserve the selection JSON
with all derived products; do not label them full-source CIE predictions.

`examples/synth_multiphase.py` audits phases and optionally creates a selected
store and map. `examples/synth_amr_ppv.py --selected-emission-store` produces
selected-contribution PPV, PV, moments and channels plus provenance JSON.
Selected-store FITS provenance propagation is not qualified in M11.7; the
example rejects that export. Thermal PPV from clipped atomic temperatures is
also rejected by the example (the underlying M10/M11 PPV uses original hydro
temperature). Direct Python callers must respect those limits. Nonrelativistic
LOS kinematics, single-temperature optically thin CEL physics, and axis-aligned
AMR views remain unchanged. PIE, NEI, relativistic transfer, spatially varying
abundance models and full scientific BHW validation remain future work. The
legacy single-line grid has chunk-local interpolation nodes; the opt-in M11.8
fixed lattice below provides reusable, chunk-independent atomic grids.

See `qualification/synth/M11_7_STATUS.md` and `qualify_multiphase.py` for the
independent raw-data audit and sampled direct-emissivity qualification.

### Multi-line CIE caching and optimization

`MultiLineCIE` is an opt-in streaming evaluator. It does not change the
accepted `plasma_state`, `cie_model` or `MultiphaseCIE` algorithms. Each
`LineSpec(ion, wavelength, nlevels, max_delta)` describes a vacuum transition.
The result is an ordered tuple of `SelectedEmission` objects sharing the
original `HydroCells`. Each line retains its own numerical temperature support,
model temperature, selection status and matched-transition provenance. All
M11.7 mask/clip/raise, composition, sink, rapid/hot and physical-filter rules
are preserved. Unknown emissivity is NaN; calculated contribution uses zero
only for deposition bookkeeping.

The evaluator loads the equilibrium table once and normalizes its element
fractions once. It forms the common charge grid
$\eta_e(T)=\sum_Z A_Z\sum_q qf_{Z,q}(T)$ at the native equilibrium nodes and
interpolates it in log temperature. For lines with the same numerical support,
$n_H=\rho/m_{H,\rm mix}$ and $n_e=n_H\eta_e$ are evaluated once per chunk.
Atomic data are loaded once per compatible ion/requested level count. Same-ion
transitions with identical level and support settings reuse the same solved
population vector; $\epsilon_{ul}=n_e n_{Z,q}C_{ul}(T,n_e)$, with
$C_{ul}=p_u A_{ul}hc/(\lambda_{ul}n_e)$. Densities are never interpolated
in place of the cell's actual densities.

For `method="grid"`, define a fixed log-temperature axis between each line's
numerical support endpoints with no interval wider than `logt_step` (default
0.0125 dex). The log-density axis has integer nodes $k\Delta_n$ (cm^-3,
`logne_step` default 0.125 dex), anchored at log10(ne)=0. Each active cell
requires four surrounding lattice nodes. Only occupied nodes are solved;
for compatible transitions each population solve produces a vector of line
coefficients. Reuse these nodes for subsequent chunks and snapshots with the
same model. Interpolate logarithmic coefficients when all four are positive,
otherwise interpolate linear coefficients, as in M10. The lattice does not
move with chunk extrema. `max_grid_points` (default 100000) limits occupied
nodes per ion/level/support group and guards the temperature axis allocation;
exceeding the limit raises, rather than silently coarsening or extrapolating.
`method="direct"` shares exact population solves without a coefficient lattice.

The cache belongs to one evaluator instance, not a persistent disk or global
cache. Its data, resolved population backend, composition, support, transition
set and grid settings are fixed at construction. Construct a new evaluator if
any of these change, including atomic files. `cache_info()` reports atomic
loads, shared plasma evaluations, population solves, occupied nodes and
unique-node cache hits per batch. It is not a strict process-RAM cap or a
thread-safe parallel cache. The legacy solver and its existing fallbacks are
unchanged. Grid accuracy remains transition-dependent: compare against direct
samples and refine grid steps as required, especially for new ions and
level counts.

```python
from chianti_tools import synth

comp = synth.Composition.from_chianti(
    "chianti/abundance/sun_photospheric_2021_asplund.abund")
lines = [synth.LineSpec("O III", 5008.24, 5),
         synth.LineSpec("O III", 4960.29, 5),
         synth.LineSpec("N II", 6585.27, 5),
         synth.LineSpec("O VI", 1031.93, 5, 0.5),
         synth.LineSpec("O VII", 21.602, 10, 0.05)]
ev = synth.MultiLineCIE(comp, lines, root="chianti",
    ioneq_path="chianti/ioneq/chianti.ioneq", bounds="mask",
    sink_radius_pc=3.052, composition_metallicity_solar=1.0,
    allow_composition_mismatch=True, pop_solver="numpy")
# For this BHW example the Asplund mixture intentionally differs from
# the export X_H=0.62. The metallicity parameter is a declaration, not scaling.
snap = "../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
# Source must already have passed validate_leaf_geometry.
synth.write_multiline_store("bhw_lines.h5", synth.iter_snapshot(snap), ev)
print(ev.cache_info())
```

The HDF5 multi-line schema v3 stores one original native geometry/ID table
(including BHW source records and scalars), and cell-major `(cells, lines)`
arrays for raw emissivity, status and model temperature. It retains line
provenance, equilibrium/collision/level/radiative SHA-256 values and separate
selected-power budgets. Atomic no-overwrite publication and chunk checksums
are retained. `iter_multiline_store` yields tuples of `SelectedEmission`;
`line_index=0` reads only the first line. Existing v1/v2 readers explicitly
reject v3. `iter_multiline_contribution(path, line_index)` provides explicit
calculated-contribution replay for existing projection/PPV APIs. Unknown power
is never reinterpreted as a physical zero. No all-line PPV acceleration or
selected FITS provenance qualification is claimed; one line is replayed into
PPV at a time. Thermal PPV for clipped cells is still rejected by the example.

```python
import numpy as np
from chianti_tools.synth.readers._common import PC
edges = np.linspace(-10, 10, 513) * 1000 * PC
product = synth.project_multiline(synth.iter_multiline_store("bhw_lines.h5"),
    axis="y", horizontal_edges_cm=edges, vertical_edges_cm=edges)
synth.write_multiline_maps_npz("bhw_lines_xz.npz", product)
with np.load("bhw_lines_xz.npz", allow_pickle=False) as f:
    print(f["ions"], f["wavelengths_A"], f["surface_brightness_arcsec2"].shape)
```

`project_multiline` shares the exact rectangular M11.4 cell-pixel footprints
across lines; it accepts `(ev(c) for c in synth.iter_snapshot(snap))` directly
if no HDF5 store is needed. It accumulates per-line pixel powers and separate
input, retained and spatially lost luminosities without renormalizing.
No dense finest-resolution hydro grid is constructed. Memory depends on
chunk size, number of lines, cache nodes, output pixels and footprint-pair
budget. Phase statistics refer to the original source domain, not just
cells projected into the image. Whole-cell selection and numerical support
status are accounted for by phase and line.

Scientific NPZ map products use `(line, vertical, horizontal)` order for
`luminosity_map` (erg/s), `surface_brightness` (erg cm^-2 s^-1 sr^-1), and
`surface_brightness_arcsec2`. Pixel edges are cm; axes and exact vacuum
wavelengths are saved. `total_luminosity` refers to the retained image,
`input_luminosity` to selected calculated source power. The common
`volume_map_cm3` describes geometric volume, not just emitting volume.
`phase_cell_counts`, `phase_mass_g`, `phase_volume_cm3` are whole-source
partitions. `phase_status_*` has shape `(line, phase, status)` in M11.7 status
order 0..5, and `phase_calculated_luminosity_erg_s` has `(line, phase)` shape.
The separate `supported_cell_counts` and `unsupported_cell_counts` describe
selected statuses; the latter includes explicit clips. Metadata is encoded
as a Unicode JSON scalar `metadata_json`; no pickle is needed. The default
`examples/synth_multiphase.py --out` is now `multiphase_audit.npz` (explicit
`.json` still supported). Qualification JSON/logs remain unchanged.

```bash
export PYTHONPATH="$PWD/src"
SNAP=../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf
CHI=./chianti
IONEQ="$CHI/ioneq/chianti.ioneq"
ABUND="$CHI/abundance/sun_photospheric_2021_asplund.abund"
python examples/synth_multiline.py "$SNAP" \
  --root "$CHI" --ioneq "$IONEQ" --abund-file "$ABUND" \
  --composition-metallicity-solar 1 --allow-composition-mismatch \
  --bounds mask --sink-radius-pc 3.052 --axis y --fov-kpc 20 --bins 512 \
  --store bhw_lines.h5 --out bhw_lines_xz.npz
MPLBACKEND=Agg python examples/plot_synth_multiline.py bhw_lines_xz.npz \
  --out bhw_lines_xz --cmap inferno --decades 5
MPLBACKEND=Agg python examples/synth_amr_ppv.py bhw_lines.h5 \
  --multiline-emission-store --line-index 0 --axis y --fov-kpc 20 \
  --bins 256 --vmax 1000 --channels 100 --slit-width-kpc 1 \
  --plot-vmax 500 --out bhw_OIII_kinematics
```

The example defaults to the five listed transitions; `--line` may be repeated
with `ion,wavelength_A,nlevels,max_delta_A`. The plot example reads NPZ only
and writes PNG/EPS. `synth_amr_ppv.py` saves the NPZ numerical moments,
channel maps, PV and full/slit profiles with units and selection provenance.
The full PPV remains disk-backed NPY by default; `--npz-cube` explicitly also
embeds the full cube in compressed NPZ. A mass proxy is labeled in grams, not
line luminosity. FITS remains available for previously qualified unselected
products; selected-store FITS provenance was not yet qualified at M11.7 (M11.11 subsequently qualifies explicit provenance for selected products). Use distinct
output paths; existing stores/NPZ are not overwritten.

**CHIANTI database cleaning:** starting with v0.5.7, `download_chianti` and
`clean_chianti_folder` preserve the complete top-level `abundance/` tree,
including `archive/`, `version_3/`, original `.abund` contents and references,
when present. The existing `.elvlc`, `.wgfa`, `.scups`, `.splups`, VERSION,
README, `masterlist/` and `ioneq/chianti.ioneq` rules are otherwise unchanged.
Already-deleted abundance files are not restored automatically; use an
existing original database or restore its abundance directory. Choose an
explicit scientifically appropriate composition. Asplund et al. (2021,
A&A 653, A141) is the adopted solar reference for the BHW example, not a
universal AGN abundance prescription.

See `qualification/synth/M11_8_STATUS.md`, `qualify_multiline.py` and
`benchmark_multiline.py`. Full qualification checks sampled direct CIE
parity (volume-weighted normalized L1 <= 1%), direct shared-solver parity,
chunk invariance, population reuse, independent raw HDF5 phase statistics,
full streamed selected emission/store replay, map conservation and alternate
chunk sizes. `--samples-only` is only preliminary validation. Full physical
CIE validity, new atomic level-count convergence, calibrated instruments,
relativistic emission, PIE/NEI and oblique AMR footprints remain out of scope.

### Native AMR synthesis acceleration and publication figures

The existing CIE and multi-line cache physics is unchanged. The optional C++
backend accelerates exact rectangular leaf/pixel footprint enumeration and
accumulation, not the atomic population solver. Build from the source tree
with GNU Make (no package installation required):

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp synth OPENMP=1
python -c 'from chianti_tools import synth; print(synth.native_synth_status())'
```

`make synth OPENMP=0` builds a serial version; on other toolchains provide
compatible `OMP_FLAGS`. These builds are independent of the established
CEL/PIE and Fortran libraries. Python is the default for `project_amr`,
`project_multiline` and `ppv_amr`; select `backend="cpp", threads=4` explicitly
for OpenMP. A requested native backend is not silently replaced by Python;
if the library is unavailable, use `backend="python", threads=1` or build it.
Serial C++ supports `threads=1`. The reported status includes ABI, compiler,
OpenMP version and SHA-256 of the shared library. Native wheel/Conda builds
have not been qualified for this new optional library.

```python
import numpy as np
from chianti_tools import synth
from chianti_tools.synth.readers._common import PC
edges = np.linspace(-10, 10, 513) * 1000 * PC
store = "bhw_multiline_emission.h5"
product = synth.project_multiline(synth.iter_multiline_store(store),
    axis="y", horizontal_edges_cm=edges, vertical_edges_cm=edges,
    backend="cpp", threads=4)
synth.write_multiline_maps_npz("bhw_native_maps.npz", product)
```

For the same native cell/pixel intersection volume, the map sums
`epsilon_i * dV_ip` and PPV sums `epsilon_i * dV_ip * G_k`, where `G_k` is the
accepted Gaussian channel probability (or exact delta-bin membership).
Python checks geometry, clipping and loss budgets; C++ computes bounded
multi-pixel pairs, preserving order. OpenMP workers own independent pair
ranges, map rows (line or volume), and Gaussian spectral channel rows.
Delta scatter is serial; no duplicate thread-private PPV cubes. Native thread
counts preserve accumulation order within each row. Native `erfc` and SciPy
`ndtr` may differ at roundoff, so compare normalized L1 and conservation.
The native backend and requested thread count are recorded in new products.
There is no new native atomic-physics algorithm, relativistic treatment or
oblique AMR projection. Linux serial and OpenMP builds are tested locally;
real BHW performance and other-platform parity must be measured.

**Publication graphics.** Replot existing NPZ maps, with vector text and axes
and 300 dpi rasterized science/colorbar layers. Default formats for map replot
are PNG, tight PDF and EPS. EPS is converted from the tight PDF with optional
Poppler `pdftops -eps -level3`; the numeric bounding box is checked. If
`pdftops` is unavailable, a warning precedes larger rasterized EPS export;
use `--formats png pdf` if desired. No new required Python dependency.

```bash
MPLBACKEND=Agg python examples/plot_synth_multiline.py \
  bhw_multiline_xz.npz --out bhw_publication --dpi 300 \
  --formats png pdf eps --ion-labels pretty --cmap inferno --decades 5
MPLBACKEND=Agg python examples/plot_synth_ppv.py \
  bhw_OIII_kinematics.npz --out bhw_OIII_publication \
  --moment-min-fraction 1e-3 --moment-min-power 0 \
  --zero-color black --invalid-color lightgray \
  --formats png pdf eps --dpi 300
```

Use `--dpi 600` for higher raster resolution; `--ion-labels internal` keeps
CHIANTI identifiers. Familiar optical forbidden lines use brackets, while UV
and X-ray lines use spectroscopic stage labels. Moment 1 and 2 are masked in
the **display only** below the larger of the absolute Moment 0 threshold and
`--moment-min-fraction` times its peak (default 0.001; zero disables the
relative cut). Absolute units are erg/s per pixel, or g for a mass proxy.
Zero selected contribution (default black) differs from invalid/nonfinite
pixels (default lightgray); it does not imply vacuum or known zero unsupported
power. The numerical NPZ, cube, line profiles and science budgets remain
unchanged. Older PPV NPZ without the exact blue channel shows its central
saved channel; new products store the exact blue channel and its bounds.
The `synth_amr_ppv.py` CLI has the same display controls and `--backend cpp
--threads 4`; PNG remains the default for that computation CLI, with
additional PDF/EPS selectable. The separate replotter needs only the NPZ.

**Qualification.** See `qualification/synth/M11_9_STATUS.md` for the full
workstation commands. `qualify_native_synth.py` compares stored CIE maps with
the accepted M11.8 NPZ and Python/native maps, delta/thermal PPV, moments,
phase partitions and loss budgets, then records hashes and timings for each
thread count. `profile_synth_pipeline.py` separately times raw snapshot
read/validation, existing atomic-cache evaluation, and projection/summary.
Synthetic and small HDF5 fixture results are not a real-BHW speed claim.

### emissivity-weighted phase diagrams and kinematics

Replay the accepted M11.8 multi-line HDF5 store without recomputing atomic populations. `synth.phase_kinematics` accumulates source and rectangular-aperture phase budgets, temperature–density, temperature–pressure and radius–radial-velocity histograms, and projected shell/phase moments. Volume, mass and each calculated line contribution are separate weights. `synth.write_kinematics_npz` saves full-precision arrays, edges, weight names and provenance without pickle; the standalone plotter needs only this NPZ.

For cell–pixel intersection volume $V_{ip}$, weights are $V_{ip}$, $\rho_i V_{ip}$ or $\epsilon_i V_{ip}$. With $W=\sum_i w_i$, the centroid is $\bar v=\sum_i w_i v_i/W$ and bulk variance is $\sum_i w_i(v_i-\bar v)^2/W$. Stable centered batch moments are merged rather than subtracting large raw second moments. For emission weights the optional line dispersion adds $\sum_i w_i k_B T_i/(m_{ion}W)$ and $\mathrm{FWHM}^2/(8\ln2)$ to the bulk variance (consistent velocity units). Mass/volume line dispersions are undefined. These are infinite-velocity-window moments, not finite PPV moments or PSF-convolved measurements.

Default M11 temperature edges are 1e4, 1e5, 1e6, 1e8 K; `--phase-preset bhw` selects 200, 1.6e4, 1.16e6, 5.8e6 K following the supplied BlackHoleWeather kinematic papers (Barbani et al. 2026, A&A 711 A154, section 5.2; Piana et al. 2026, A&A 715 A171, section 3.5.3). Radial edges default to 100, 1000, 10000, 50000 pc plus overflow. Shell and phase membership uses half-open native cell-center bins, not exact fractional spheres. Rectangular pixel/depth overlap is exact. The default mass/volume reference is all cells; `--reference-scope common-selected` intersects line selection masks, including unsupported cells. Unsupported emission remains unknown; only calculated contributions enter the line weights. Source/aperture histograms separately account for out-of-range weights and status. Histogram values are integrated per bin, not densities per dex.

K-plots use absolute LOS centroid offset from systemic velocity versus dispersion per projected pixel and shell/phase. Pixel counts or physical-weight distributions are selectable; approximate binned highest-density 85/92/97 percent contours are not confidence intervals. Zero and out-of-range points are accounted separately. Integrated shell/phase crosses are not the mean of pixel dispersions. Display thresholds, normalization and color choices do not change saved arrays. The BHW preset is a convention, not a reproduction of all authors' selections.

```bash
export PYTHONPATH="$PWD/src"
STORE=../chianti-tools-v0.5.8/bhw_multiline_emission.h5
make -C src/chianti_tools/cpp synth OPENMP=1
python qualification/synth/qualify_kinematics.py \
  --store "$STORE" \
  --reference-npz qualification/synth/evidence_m11_8/workstation/bhw_multiline_xz.npz \
  --axis y --fov-kpc 20 --bins 128 --phase-preset m11 \
  --replay-backend cpp --threads 8 \
  --npz-out bhw_phase_kinematics.npz --out kinematics_qualification.json
MPLBACKEND=Agg python examples/plot_synth_kinematics.py \
  bhw_phase_kinematics.npz --out bhw_kinematics_publication \
  --weight-indices 1 2 5 6 --scope aperture --dispersion bulk \
  --min-pixel-fraction 1e-3 --common-scale --ratio 0 1 \
  --formats png pdf eps --dpi 300
python examples/synth_phase_kinematics.py "$STORE" \
  --axis z --fov-kpc 100 --bins 128 --phase-preset bhw \
  --out bhw_kplot_z.npz
```

Weight indices 0/1 denote volume/mass, 2+ denote stored lines. Ratio indices refer to zero-based stored lines, and ratios are ratios of bin-integrated powers, not means of local ratios. K-plots always refer to the aperture; `--scope` controls phase diagrams. Choose a separate fine-field run for micro-scale structure. Memory scales with weights × shells × phases × sky pixels; the configurable output estimate guard is not an RSS limit. No new CIE solver or C++ kernel is introduced; `--backend cpp` accelerates footprints only. Thermal line moments reject positive clipped-temperature contributions. Nonrelativistic single-temperature CIE, Cartesian LOS, and no PSF/LSF beyond an optional constant Gaussian dispersion are the scientific scope. The qualifier runs independent raw HDF5 checks and differently chunked replay; actual BHW acceptance passed all 56 gates (605 tests, 8 skips).

M11.9 is accepted: all 61 native and 3 pipeline gates passed on the workstation, with 593 passed/8 skipped regressions. Real thermal PPV (128² × 50) was 65.88 s Python, 127.33 s native one thread, 33.56 s eight threads. Warm full CIE pipeline was 39.29 s Python and 36.16 s native eight threads. Do not extrapolate synthetic speedups. The GNU Make synth target is phony and rebuilds when invoked; explicitly select OPENMP=1 for a thread sweep. Live stage/chunk progress is available in the native qualifier and pipeline profiler. Matplotlib colormap updates use `with_extremes` when available.

### BlackHoleWeather scientific closure

The accepted M11.10 actual workstation qualification has 56/56 gates and 605 passed/8 skipped. The new closure pipeline keeps the accepted atomic, cache, and native deposition algorithms unchanged. The accepted closure does **not** qualify new atomic physics, all possible AMR grids, or all BHW snapshots. It tests the supplied 88.82 Myr snapshot, CHIANTI 11.0.2 and the five accepted transitions under the original Asplund 2021 abundance choice, explicit export composition mismatch and masked temperature support. Fresh replay tests per-cell calculated powers and selection against the original shared store, including source native identities and atomic-file hashes.

For exact nested spatial bins, the fine-pixel luminosities sum to the coarse pixel: $L_P=\sum_{p\subset P}L_p$. The same relation holds for nested spectral channels. The new qualifier uses normalized L1 relative error at most $10^{-10}$, and independently computes fractional rectangular aperture volumes. It compares full 100 kpc and 20 kpc views along x, y and z at matched apertures, plus centered finite-depth 2 kpc and 200 pc volumes. These are observation-grid checks, not convergence of the underlying hydrodynamics.

For a Gaussian with mean $v_i$ and dispersion $s_i$, write $a_i=(v_{\min}-v_i)/s_i$, $b_i=(v_{\max}-v_i)/s_i$, and $P_i=\Phi(b_i)-\Phi(a_i)$. The unnormalized first and second finite-window moments are

$$
M_{1,i}=v_iP_i+s_i[\phi(a_i)-\phi(b_i)],
$$

$$
M_{2,i}=(v_i^2+s_i^2)P_i+2v_i s_i[\phi(a_i)-\phi(b_i)]+s_i^2[a_i\phi(a_i)-b_i\phi(b_i)].
$$

Weight these by selected line luminosity inside the aperture. The retained fraction is $\sum_i W_iP_i/\sum_i W_i$; divide weighted first/second moments by the retained luminosity to calculate continuous-window centroid and dispersion. For uniform channels, replacing each velocity by its channel center changes both the conditional centroid and standard deviation by at most half the channel width (up to numerical tolerance). Finite-window and infinite-window moments need not match; do not renormalize lost power. For the common-upper-level [O III] pair, $L_{5008}/L_{4960}=(A_{5008}/\lambda_{5008})/(A_{4960}/\lambda_{4960})$ in optically thin emission. Use actual matched CHIANTI radiative records, not an assumed empirical ratio.

The qualifier checks the idealized Gaussian instrument response and rejects unintended repeated LSF. FITS export accepts an optional explicit JSON-compatible dictionary for PPV or `InstrumentObservation`:

```python
synth.write_fits(cube, "selected.fits", spectral_axis="energy",
                 provenance={"power_semantics": "selected contribution; unsupported power unknown",
                             "line": line_provenance})
metadata = synth.read_fits_provenance("selected.fits")
```

Here `line_provenance` is the actual per-line metadata from the shared store. The `PROVENANCE` FITS byte-image extension uses UTF-8 JSON and has a SHA-256 hash and standard FITS checksums. The caller is responsible for complete, correct provenance; hashes are integrity checks, not authentication. The closure qualifier includes model/atomic hashes, original source, selection, geometry, deposition, velocity edges, losses and explicit idealized instrument settings; FITS/WCS are checked in velocity, wavelength and energy. The output uses a synthetic sky placement, not a measured source position.

See `qualification/synth/M11_11_STATUS.md` for exact real-data commands and `qualification/synth/M11_SCIENCE_FREEZE.md` for the accepted scientific scope. The final real closure requires the original snapshot, shared store, abundance and atomic data, accepted NPZ references, and Astropy. `PASS_FIXTURE` and `PASS_REPLAY_ONLY` do not establish the full freeze. The closure NPZ can be replotted without simulation I/O:

```bash
MPLBACKEND=Agg python examples/plot_synth_science_validation.py \
  bhw_science_products/science_diagnostics.npz --out bhw_science_publication \
  --formats png pdf eps --dpi 300
```

The local synthetic closure passes 101 non-FITS gates and the local regression passes 586 tests (36 skipped, no failures). The actual workstation result is 614 passed and 8 skipped (19.11 s); all 121 real-data and FITS gates passed. M12 PIE/RT development begins at v0.6.0; M13 NEI remains a future series.

## 9. Radiation Fields and Fixed-temperature Ionization Equilibrium

The chianti_tools.rt interfaces use explicit energy groups, atomic providers and ionic layouts. Numerical convergence is not independent physical validation.

### Atomic data and native RT foundation

The native radiation foundation defines atomic-data coverage, charge-state layouts, supplied plasma and radiation interfaces and an optional C++17/OpenMP ABI. Ionization, thermal and transfer methods use these explicit interfaces.

```python
from chianti_tools import rt

layout = rt.IonLayout((1, 2))
state = rt.PlasmaState(
    layout=layout,
    temperature_K=[1e4],
    hydrogen_density_cm3=[10.0],
    abundance_per_H=[1.0, 0.1],
    fractions=[[0.0, 1.0, 0.0, 0.0, 1.0]],
)
field = rt.RadiationField([13.6, 54.4, 100.0], [[1e8, 1e6]])
print(rt.native_rt_status())
print(rt.electron_density(state))  # [12.] cm^-3, supplied fractions only
```

Ionic charge is $q=Z-N$, with bound-electron count $N$; all stages
$q=0,\ldots,Z$ are packed consecutively for each element. The field holds
local angle-integrated photon intensity integrated over each energy group,
not a net vector flux or a luminosity. All densities are in CGS, with $n_H$
representing H nuclei. Fractions must be finite and normalized per element;
unknown states must be handled explicitly, not converted to zero. Native
charge summation does not infer missing species, ionization equilibrium or T.

$$
n_e=n_H\sum_Z A_Z\sum_{q=0}^{Z}qf_{Z,q}.
$$

The opt-in library is not yet bundled as a qualified runtime binary in
portable wheels. To link it from standalone C++ (no Athena or Python):

```bash
make -C src/chianti_tools/cpp rt-static OPENMP=0
c++ -std=c++17 -I src/chianti_tools/cpp examples/rt_native_example.cpp \
    src/chianti_tools/cpp/libctrt.a -o /tmp/ct_rt_example
/tmp/ct_rt_example
```

### SEDs and radiation sources

`rt.SED` stores strictly increasing photon energy (eV) and absolute differential
luminosity (erg/s/eV). It reads Starburst99 `spectrum1` (stellar by default;
`total` and `nebular` optional) and two-column tables with explicit formats:
`energy_LE` (eV, erg/s/eV), `energy_photon` (eV, photons/s/eV), `nu_Lnu`
(Hz, erg/s/Hz), `lambda_Llambda` (Angstrom, erg/s/Angstrom), and
`log_nu_log_nuLnu` (log Hz, log erg/s, as in the PG 1211+143 rest-frame SED).
No redshift correction or automatic luminosity rescaling is applied.
`SED.blackbody`, `SED.powerlaw` and `SED.broken_powerlaw` create finite-band
analytical shapes (blackbody sampled). Power-law indices refer to differential
energy luminosity. Default interpolation is log-log between positive samples;
intervals touching zero are linear in energy. Linear interpolation is optional.
Outside tabulated support luminosity is zero, not extrapolated. Integrated
"bolometric" luminosity refers only to the represented band.

```python
from chianti_tools import rt
sed = rt.SED.from_table("sed/pg1211_sed.dat", format="log_nu_log_nuLnu")
history = rt.SEDHistory.from_starburst99("sed/evolving/standard.spectrum1")
stellar = history.at_age(4.5)
sed = sed.normalized("ionizing_luminosity", 1e44, emin_eV=13.6)
grid = rt.EnergyGrid.logarithmic(13.6, 1e5, 128, thresholds_eV=[24.6, 54.4])
groups = grid.bin(sed)
source = rt.PointSource(sed, position_pc=(0, 0, 0))
field = source.thin_field([[1, 0, 0], [10, 0, 0]], grid)
u, xi = source.ionization_parameters([[1, 0, 0]], 100.)
```

Age interpolation is linear in luminosity samples by default, optional log
interpolation for positive values; common energy grids are required and ages
outside support raise. Normalization returns a new spectrum: `scale`,
`bolometric`, `ionizing_luminosity`, or `photon_rate`; zero normalization bands
cannot be rescaled. Group boundaries may be supplied directly or generated
logarithmically, with explicitly inserted thresholds.

For a relative spectrum with a leading sample count, use the explicit shape
reader. The `nu_nuFnu` format means Hz and frequency times flux density
(up to a constant factor); `nu_Fnu` means Hz and differential flux density.
`energy_FE` and `energy_photon` accept eV and differential energy or photon
flux shapes, respectively. The input amplitude is arbitrary, not an absolute
luminosity. Normalize the whole curve to a specified ionizing luminosity,
by default over 1–1000 Ryd (13.605693122994–13605.693122994 eV).

```python
sed = rt.SED.from_shape("examples/sed/pg1211_spectrum.dat", format="nu_nuFnu",
                        ionizing_luminosity_erg_s=1.567e45)
# Also works on an existing absolute SED:
sed = sed.with_ionizing_luminosity(1.567e45)
```

Use `count_header=False` for headerless shapes. Custom normalization bands
are specified with `emin_eV` and `emax_eV`; missing spectral support is not
extrapolated. The existing `normalized` method retains its original defaults.
The example CLI accepts `--relative-shape --format nu_nuFnu
--ionizing-luminosity 1.567e45` and optional `--ionizing-emin-eV` and
`--ionizing-emax-eV`. Without `--relative-shape`, the luminosity option
also rescales absolute and analytical spectra. The frequency-based file is
not the standard XSTAR energy-based spectrum format.

For photon energy $E$ in eV and $c_{\rm eV}=1.602176634\times10^{-12}$ erg/eV,
energy and photon luminosity are integrated independently:

$$
L_g=\int_g L_E\,dE,\qquad Q_g=\int_g\frac{L_E}{c_{\rm eV}E}\,dE.
$$

Integrals are analytical for the selected piecewise interpolant. Groups
conserve both quantities over the requested band, not necessarily the entire
SED. Empty groups have zero rates and undefined (NaN) mean photon energy.
Group mean energy does not determine exact ion-specific rates. Threshold-aware
atomic quadrature and native cross-section kernels are described below.
The point source returns the `RadiationField` convention using
$Q_g/(4\pi r^2)$; singular source positions raise rather than silently soften.
Thin $U=Q_{\rm H}/(4\pi r^2n_{\rm H}c)$ and $\xi=L_{1-1000\,\rm Ryd}/(n_{\rm H}r^2)$
use explicit hydrogen density; thresholds and xi band are configurable.
These are not attenuated radiation, equilibrium solutions, or native transport.
Python handles source preparation once per source; per-cell spectral RT and
atomic rates and spherical radial transport use the explicit group interface. For large snapshots use bounded
chunks rather than constructing an all-cell radiation array.

#### Exact SED interval integration and moment bounds

The energy, frequency and wavelength representations obey the absolute Jacobian identity
$E L_E=\nu L_\nu=\lambda L_\lambda$, with $E=h\nu/u_{\rm eV}$ and
$u_{\rm eV}=1.602176634\times10^{-12}$ erg/eV. For positive neighboring
samples $(E_i,L_i)$ and $(E_{i+1},L_{i+1})$, the default interpolation is
$L_E=L_i(E/E_i)^{p_i}$, where

$$
p_i=\frac{\ln(L_{i+1}/L_i)}{\ln(E_{i+1}/E_i)}.
$$

On any subinterval $[a,b]$ inside the segment, the exact energy and photon
integrals of this interpolant are

$$
\begin{aligned}
L_{ab}&=\frac{L_i E_i}{p_i+1}
\left[(b/E_i)^{p_i+1}-(a/E_i)^{p_i+1}\right],\\
Q_{ab}&=\frac{L_i}{u_{\rm eV}p_i}
\left[(b/E_i)^{p_i}-(a/E_i)^{p_i}\right].
\end{aligned}
$$

At $p_i=-1$ the first expression becomes $L_i E_i\ln(b/a)$;
at $p_i=0$ the second becomes $(L_i/u_{\rm eV})\ln(b/a)$.
Segments touching zero use linear interpolation. For a relative shape $S_E$
normalized to luminosity $L_B$ in band $B$, use
$L_E=S_E L_B/\int_B S_E\,dE$. Neither normalization nor interpolation
extrapolates outside the SED support.

For every photon group, a nonnegative spectrum must satisfy

$$
u_{\rm eV} E_g Q_g \le L_g \le u_{\rm eV} E_{g+1}Q_g .
$$

The same inequality holds for local photon and energy moments
$(\Phi_g,F_g)$ in a direct radiation field. The photon and energy sums
must recover the requested-band integrals independently. These tests
detect inconsistent units and spectral binning even if one integral
appears correct. The M12.2 qualification in the Technical Development
Record establishes conservation for the *selected interpolant*, not
certainty about the continuous input spectrum.

### Native opacity and spectral rates

The optional `libctrt` C++17/OpenMP backend now evaluates the ground-state
photoabsorption fits of Verner & Yakovlev (1995, A&AS, 109, 125) and Verner et al.
(1996, ApJ, 465, 487). `rt.PhotoCrossSections(atomic_root)` reads the existing
Verner tables, checks duplicate/missing bound-ion entries, and records SHA-256
identities. H through Zn are supported; bare nuclei have exactly zero bound-free
cross section. No unknown bound-ion stage is treated as a zero. The upper energy
limit for these kernels is 100 keV, the published comparison range of the V95
fits. The SED reader itself has no such imposed limit. Choose the represented
transport band explicitly and report discarded luminosity; in particular the
PG 1211+143 SED extends beyond 100 keV.

`model="hybrid"` selects V96 below its Emax and the sum of the V95 subshell
fits at and above Emax (or whenever V96 has no record). `model="subshell"`
uses V95 throughout. This is a ground-state, nonresonant approximation. A
V96-to-V95 switch is not automatically smoothed: at the Si IV 2p threshold
146.6 eV the physical inner-shell contribution opens abruptly. The individual
shell thresholds are included in the excess-energy kernel above the switch.
Below the switch the V96 outer threshold is used. The primary kinetic energy
of the photoelectron is not the total heat: Auger branching, secondary electron
energy partition, Compton exchange and detailed thermal balance are not yet
included.

```python
from chianti_tools import rt
import numpy as np

layout = rt.IonLayout((1, 2, 8))
data = rt.PhotoCrossSections("atomic")
grid = rt.EnergyGrid.logarithmic(1.0, 1e5, 512,
                                thresholds_eV=data.thresholds(layout))
kernels = data.kernels(layout, grid)
sed = rt.SED.from_shape("examples/sed/pg1211_spectrum.dat", format="nu_nuFnu",
                        ionizing_luminosity_erg_s=1.567e45)
source = rt.PointSource(sed)
field = source.thin_field([[1, 0, 0], [10, 0, 0]], grid,
                          include_energy=True)
f = np.zeros((2, layout.nstages))
f[:, layout.stage_index(1, 0)] = 1
f[:, layout.stage_index(2, 0)] = 1
f[:, layout.stage_index(8, 2)] = 1
state = rt.PlasmaState(layout, [1e4, 1e4], [100, 100],
                       [1., .1, 5e-4], f)
kappa = kernels.opacity(state, threads=8)  # cm^-1, cell/group
rate, excess = kernels.rates(field, threads=8)  # per ion, cell/stage
absorption, primary = kernels.volume_rates(state, field, threads=8)
```

The example fractions are prescribed, not calculated PIE fractions. The kernel
matrix contains no source spectrum, luminosity or reference radius. Use a common
energy grid for multiple SEDs; add all thresholds and fit switches using
`data.thresholds(layout)` before grouping. Use `grid.with_thresholds(...)` to
insert SED breakpoints for convergence studies. The cross sections are sampled
at the geometric group midpoint. If $\Phi_g$ is the local angle-integrated
photon intensity per group and $n_{Z,q}=n_{\rm H}A_Z f_{Z,q}$, then

$$
\kappa_g=\sum_{Z,q}n_{Z,q}\sigma_{Z,q,g},\qquad \Gamma_{Z,q}=\sum_g\Phi_g\sigma_{Z,q,g}.
$$

With photon intensity alone, the primary excess rate is the sum of $\Phi_g K_g$,
where $K_g$ is the cross-section-weighted primary kinetic energy at the group
midpoint. A field may additionally carry `energy_intensity_erg_cm2_s`, the
angle-integrated energy intensity per group $F_g$. The optional `include_energy`
flag preserves backward compatibility and avoids an extra cell-by-group array
unless requested. The first-moment method holds cross sections fixed at the
midpoint and uses the true group energy moment:

$$
H_{Z,q}=\sum_g\left[\Phi_g K_{Z,q,g}^{\rm lower}+\sigma_{Z,q,g}(F_g-\Phi_g E_{g,-}c_{\rm eV})\right].
$$

Here $K^{\rm lower}$ is the sum of the midpoint cross sections times the
primary electron excess at the lower edge. Threshold-aligned groups ensure
nonnegative excess for active channels; only tiny roundoff violations are
bounded. The energy moment removes the approximation of replacing the actual
mean photon energy by the geometric midpoint, not the cross-section sampling
approximation. Verify group convergence for the actual attenuated spectrum.
This is a supplied-field rate calculation, not transport. The native routines
operate on bounded cell chunks without allocating a cell/stage/group tensor.
Use the volumetric path when stage-resolved rates are not needed.

The CHIANTI cleanup routine now keeps total and level-resolved ionization and
recombination files and the `ip/` directory. Existing cleaned databases are not
restored by this change alone. To inventory or restore from an externally
extracted, complete database of exactly the same VERSION:

#### Analytic photoionization cross sections and shell power

The Verner fits used by the RT kernels have the common form

$$
\sigma(E)=10^{-18}\sigma_0[(x-1)^2+y_w^2]
y^{P/2-5.5-\ell}\left(1+\sqrt{y/y_a}\right)^{-P}
\quad\text{cm}^2.
$$

For V95 partial/subshell fits, $x=y=E/E_0$ and the physical orbital
angular momentum $\ell$ is retained. For V96 total fits,
$x=E/E_0-y_0$, $y=\sqrt{x^2+y_1^2}$, and $\ell=0$ in the exponent.
The cross section is zero below the appropriate threshold. Hybrid
selection and the fitted upper boundary are as described above;
the expression does not justify extrapolation beyond the supported band.

With local differential photon intensity $\phi_E$ and vacancy threshold
$I_s$ in eV for shell $s$, the continuous single-ion rate and kinetic
power are

$$
\Gamma_{i,s}=\int_{I_s}^{\infty}\phi_E\sigma_{i,s}(E)\,dE,
\qquad
p_{i,s}=u_{\rm eV}\int_{I_s}^{\infty}
\phi_E\sigma_{i,s}(E)(E-I_s)\,dE .
$$

Use only the represented energy interval. For threshold-aligned groups
with fixed midpoint cross section,
$p_{i,s}\simeq\sum_g\sigma_{i,s}(\bar E_g)
(F_g-u_{\rm eV}I_s\Phi_g)$ on active groups. This is primary kinetic
power, not net heat; multiplying by $n_i$ gives volumetric power.
The implementation uses the equivalent lower-edge expression above
for numerical conditioning. The energy moment removes the fixed mean
photon-energy approximation, not midpoint cross-section error.

```{figure} ../generated/rt_reference/spectral-moments.png
:width: 90%

M12.3 fixed Starburst99 reference: comparison of grouped absorption and primary kinetic-power errors with and without the energy moment. Reproduced from the complete Technical Development Record. This is a thin-field spectral quadrature qualification, not an AMR transport convergence test.
```

### CHIANTI Zenodo download migration

CHIANTI downloads now use version-specific Zenodo records (concept DOI [10.5281/zenodo.25104155](https://doi.org/10.5281/zenodo.25104155)). The `latest` alias queries Zenodo concept record 25104155 dynamically; explicit versions and major aliases remain pinned. The default is qualified CHIANTI `11.0.2`; request `latest` explicitly to discover newer, unqualified releases. Archive size and checksum are verified against the REST API before extraction. The complete database is preserved by default (`clean=False`); `clean=True` explicitly opts into reduction. Older version aliases such as `10.1` and `6.01` remain supported.

### Fixed-temperature combined equilibrium

The additive native equilibrium interface solves supplied low-density rates at fixed hydrodynamic temperature and density, including charge neutrality. Electron-impact ionization and adjacent photoionization move charge q to q+1, recombination moves q to q-1, and explicitly supplied upward jumps can cross several boundaries. Charged-stage recombination must be positive. Vacuum is masked externally. The dark branch selects conventional CIE or its neutral limit. No implicit temperature solve is performed.

```python
from chianti_tools import rt
rates = rt.ElectronRateTable.from_comparison("chianti_rate_comparison.json")
C, RR, DR = rates.evaluate([1e4])
result = rt.solve_equilibrium(
    rates.layout, [1e4], [100.], [1., .085] + [1e-4] * 8,
    C, RR + DR, photoionization_s=[0.] * rates.layout.nstages,
    threads=1,
)
print(result.electron_density_cm3, result.state.fractions)
```

The comparison reader uses explicitly evaluated CHIANTI 11.0.2 reference rates, with no runtime ChiantiPy dependency. Tables use bounded log-temperature/log-rate interpolation, with linear rate interpolation when either endpoint is zero. `ChiantiElectronRates(root).prepare_table(layout, temperatures)` independently reads ground-state DI/EA/RR/DR fits, but remains provisional until the external raw-fit parity qualifier passes. Advanced/density-dependent models and total-recombination prescriptions are not included. The local reference is bounded to 1e4–1e7 K, not the full BlackHoleWeather temperature range.

`AugerProbabilities(...).kernels(data, layout, grid)` uses consistent Verner 1995 subshell absorption and sparse charge branching. Unknown active multi-electron shell probabilities raise by default; `missing="single"` explicitly assigns them to adjacent transitions and records all such shells. Do not add total absorption to these branch rates. `solve_equilibrium` accepts explicit charge-exchange reactions `(Z_recombining, q_recombining, Z_ionizing, q_ionizing)` and two-body coefficients in cm3/s, with damped native iteration and explicit failure on nonconvergence. `ChargeExchangeFits` reads an external CHXDAT v5.2.0 file and reports temperature validity. No out-of-range zero is implicit. `secondary_energy_partition` is an opt-in high-energy H/He diagnostic, not an energy-resolved coupled secondary solver. Supplied per-ion secondary frequencies can be passed explicitly. Primary photoelectron energy must not be counted as net heat.

#### Stationary matrix, branched ionization and adjacent-chain solution

Use a column-generator convention: for $q\ne k$, $R_{qk}$ is the
transition frequency from charge $k$ to $q$ and
$R_{kk}=-\sum_{q\ne k}R_{qk}$. The normalized stationary problem is

$$
R_Z(n_e,\boldsymbol f,T,\Phi)\boldsymbol f_Z=0,
\qquad \sum_q f_{Z,q}=1,
\qquad n_e=n_{\rm H}\sum_Z A_Z\sum_q q f_{Z,q}.
$$

For the no-jump, low-density adjacent chain in CIE, let $C_q$ and
$\alpha_{q+1}$ be independently supported positive forward and reverse
coefficients. Then

$$
f_q C_q=f_{q+1}\alpha_{q+1},\qquad
\ln w_q=\sum_{k=0}^{q-1}\ln(C_k/\alpha_{k+1}),\qquad
f_q=\frac{w_q}{\sum_k w_k}.
$$

The empty sum gives $w_0=1$. Evaluate the normalization in log space.
For adjacent PIE replace the coefficients by the corresponding total
transition frequencies (including photoionization); branching and charge
exchange instead require the stationary network. The Kaastra--Mewe
probability $P_{i,s,j}$ is for $j$ ejected electrons including the
primary, not just the Auger electrons:

$$
\Gamma_{i\to q+j}=\sum_s\Gamma_{i,s}P_{i,s,j},
\qquad
\sum_j\Gamma_{i\to q+j}=\sum_s\Gamma_{i,s}.
$$

This identity prevents counting the same absorbed photon as both a total
adjacent event and an additional Auger jump. Branch kernels consistently
use partial V95 cross sections. Normalization of the published branching
probabilities and an explicit missing-shell policy do not establish
complete physical energy relaxation.

A complete chain requires all relevant total rate links. When a link is
unknown, component-normalized weights only constrain charge within the
connected components; the relative population masses of those components
are undetermined. For component mean charges $\mu_j$ and unknown masses
$m_j\geq0$, $\sum_jm_j=1$, one can bound

$$
\min_j\mu_j\leq\sum_jm_j\mu_j\leq\max_j\mu_j.
$$

The corresponding electron-density interval follows by weighting
elemental bounds by $n_{\rm H}A_Z$. These are conditional bounds, not
global point fractions. A missing rate must not be treated as zero or
inferred from a finite partial channel. Explicit approximate recovery
policies are separate from this strict calculation (TDR D.5e.6c--6e).

### Electron-rate provider comparison

Prepare a source-independent `ElectronRateTable` once per temperature grid and reuse it for all cells. Both `LegacyElectronRates` and `ChiantiElectronRates` use the same bounded interpolation and native equilibrium solver. CHIANTI 11.0.2 is the intended production default after raw-fit parity qualification; no implicit provider selection or unqualified raw-rate acceptance is added here.

```python
legacy = rt.LegacyElectronRates("atomic")
print(legacy.coverage(layout))
# Complete legacy RR coverage is required unless an explicit supplement is supplied.
legacy_table = legacy.prepare_table(layout, temperatures, rr_supplement=rates)
```

The optional `rr_supplement` fills only missing exact RR stages from a named evaluated `ElectronRateTable` (not the already available legacy fits). The resulting provenance records the four source hashes, missing fits and supplement identity. This hybrid is not a fully independent legacy database. Historical missing DR fits raise by default; `missing_dr="historical_zero"` explicitly reproduces their omission. The old fit-based CIE solver is unchanged; these fits are not newly validated over an extended temperature range.

The table interpolation rule for $T_i\le T\le T_{i+1}$ is

$$
w=\frac{\ln T-\ln T_i}{\ln T_{i+1}-\ln T_i},\qquad
r(T)=\exp[(1-w)\ln r_i+w\ln r_{i+1}]
$$

for positive rate endpoints, with $r(T)=(1-w)r_i+wr_{i+1}$
when at least one endpoint is zero. Nodes recover the original values.
The prepared table does not implicitly extrapolate. This is independent of
the raw atomic fit interpolation or any explicitly labeled approximate
hot-gas extension.

### Actual CHIANTI 11.0.2 rate-file validation

The ten-element subset contains 373 rate files (plus VERSION and chianti.ioneq). Every supplied rate-file digest and all 332 consumed-file digests match the full workstation reference inventory. This is a subset check, not an assertion that the database trees are identical. The reader handles DR bibliography before the numeric terminator and detects DI record/header differences. DI scaled-energy cubic extrapolation is explicitly recorded; no extrapolation from a prepared temperature table is allowed.

```python
raw = rt.ChiantiElectronRates("chianti")
# Candidate physical evaluation: all knots and nonnegative DI cross sections.
full = raw.prepare_table(layout, temperatures, fit_policy="full", di_negative="clip")
# Diagnostic compatibility with the ChiantiPy 0.16.1 workstation export.
compat = raw.prepare_table(layout, temperatures, fit_policy="chiantipy",
                           di_negative="signed_reference")
# Complete only missing legacy RR from independently evaluated CHIANTI RR.
legacy_table = legacy.prepare_table(layout, temperatures, rr_supplement=full,
                                    missing_dr="historical_zero")
```

`fit_policy="chiantipy"` honors the header-defined DI knot count and uses the reference five-knot EA convention, even where nine EA knots are supplied. `fit_policy="full"` uses all actual knots. The signed cross-section convention is diagnostic only. Inspect `fit_diagnostics`, `di_diagnostics` and `extrapolation_diagnostics` on the provider. The reference-compatible model passes the unchanged 1% gate on the supplied temperature range 1e4–1e7 K (maximum ionization relative error 1.6622e-4; RR and DR agree to floating-point precision). The full-knot clipped model does not pass that ionization parity gate. Its maximum absolute summed ionic-fraction differences in the particular CIE, stellar and AGN cases are 0.011535, 0.004468 and 0.004390, respectively. Neither model has been established as the production physical default. The low-charge Fe difference from chianti.ioneq also occurs with the original reference; investigate total recombination (.trparams), density-dependent and other advanced prescriptions rather than adjusting the equilibrium solver to fit a table. Actual rates are prepared once and reused in cell batches; no runtime ChiantiPy is required. Broader temperature, quadrature, Auger, charge exchange and secondary coupling qualification remain open.

### Total recombination and nonnegative DI interpolation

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

### Extended temperatures and electron-rate convergence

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


The extreme cold dark-CIE states exposed a native relative-charge representability limit. The qualifier uses independent log-domain recurrence for all 2401 CIE nodes and checks the native result where the reference and candidate electron fractions per H are at least 1e-280. 57 reference cells are excluded from the native relative check (35 computed zero electron fractions, maximum excluded electron fraction 3.56e-281); this cutoff is conservative and applies only to qualification, never to the rates, densities or solver. No artificial seed/floor is introduced. Native charge neutrality below that numerical limit remains unresolved. Native irradiated equilibrium is checked on all 240 selected points for each of the two SEDs. The maximum relative charge error on the selected 0.005 dex case is below 3.69e-12.

The published `chianti.ioneq` table is a separate physical diagnostic over 1e4–1e8 K. The maximum L1 discrepancy is 0.12917 (Ne); Fe is 0.02356. Numerical quadrature and interpolation accuracy do not imply agreement with advanced/density-dependent ionization models or certify all fit validity ranges. These comparisons do not change the native solver or the production default. Reference comparisons are not independent validation of all atomic rates.

### Coupled charge exchange and primary-electron feedback

Use the recommended explicit electron-rate configuration. The modern CHIANTI and historical electron-rate providers share the same effective-recombination interface. The new fixed-temperature driver `rt.solve_coupled_equilibrium` adds a self-consistent outer feedback iteration around the existing native solver; no native kernel or M11 CIE algorithm has changed. Its result includes the equilibrium state, recomputed network stationarity and feedback-rate residuals, per-reaction CX event rates, validity masks, and an explicit primary-electron energy ledger. No temperature evolution or attenuation is solved here.

The external historical `CHXDAT.txt` reader implements the Athena++ superwind fit conventions for 204 fit segments and 171 distinct reactions. The four-section segment counts are 86/96/14/8. Fits are evaluated only in their declared log-temperature intervals; shared boundaries choose the later interval. `cx_outside='raise'` and `cx_invalid='raise'` are the strict defaults. The explicit diagnostic choices `'zero'` disable out-of-range or invalid fits separately and return masks, not assertions of physical zero. Two actual fits become negative inside their declared ranges: Mg II ionization by H II below 1569.522 K and Fe IV recombination by H I below 803.900 K. Missing reactions are not inferred. The dataset remains external pending redistribution review.

Every CX event consumes the donor and recipient charge states and creates their adjacent partners, conserving elemental nuclei and total charge.

For the specific recombining/ionizing pair
$(X,q)+(Y,p)\rightarrow(X,q-1)+(Y,p+1)$, the two-body event rate is

$$
\mathcal R_{\rm CX}=k_{\rm CX}(T)n_{X,q}n_{Y,p}.
$$

Its four contributions to the rate equations are

$$
\begin{aligned}
\dot n_{X,q}&=-\mathcal R_{\rm CX},&
\dot n_{X,q-1}&=+\mathcal R_{\rm CX},\\
\dot n_{Y,p}&=-\mathcal R_{\rm CX},&
\dot n_{Y,p+1}&=+\mathcal R_{\rm CX}.
\end{aligned}
$$

Thus the two elemental sums and total ionic charge are conserved by each
event; the reaction transfers an electron between ions rather than
creating a free electron (TDR M12.4g). At each equilibrium iteration the effective upward/downward rates use the current partner densities. The native damped CX iteration can fail on stiff cases. Explicit `cx_method='reduced'` selects a SciPy log-ratio root solver for distinct-element networks in which every CX reaction has an H or He partner. It eliminates metal fractions using cut-flux balance with upward Auger jumps, solving at most four nonlinear variables per cell (H/He adjacent log ratios and log electron density). This is a slower diagnostic alternative, not an automatic fallback. Exact neutral/disconnected light-element states are not supported; no artificial ionization or density floor is added. Both paths check independent recomputed stationarity.

Primary electron bands use the same Verner (1995) subshell cross sections as the Auger branching kernels. For shell threshold $I_s$ and electron kinetic band boundaries $K_b$, insert photon boundaries $I_s+K_b$ before grouping the field. The primary kinetic energy is $E-I_s$; each group uses the existing midpoint cross-section approximation and independent photon/energy moments. `PrimaryElectronBands` stores source-independent band/stage/group kernels, and returns per-cell band/stage kinetic power without forming a cell/stage/group tensor. The optional kernel storage guard bounds the two stored arrays, not peak process memory. Use bounded cell batches.

The explicit `HighEnergySecondary` diagnostic uses the existing Shull & van Steenberg (1985, ApJ, 298, 268) high-energy H/He partition only above a selected primary-electron kinetic energy (default 300 eV). This cutoff is a model choice, not a qualified physical threshold. Below it the entire primary power is unresolved. The reference ionization variable is the hydrogen ion fraction; He I yield is suppressed when available neutral helium is below the reference abundance times neutral H density. This availability correction is an approximation, not a published independent cascade solution. No He II or metal secondary channels are inferred. `SecondaryDepositionTable` accepts caller-supplied band-constant H I, He I and heat fractions on an ionization-fraction grid, with provenance, threshold checks and energy conservation. It is not a published-table parser or a validated low-energy cascade model. Furlanetto & Stoever (2010, MNRAS, 404, 1869) provide energy-dependent deposition data; their original archive was not accessible during this implementation. Do not extend the asymptotic fit to all primary power.

Secondary ionization frequencies are derived from the available ionization energy budget divided by target density and ionization energy, and updated with the solved ionic fractions. The independent reaction residual includes both CX partners and all supplied Auger jumps. Convergence requires both stationarity with recomputed secondary frequencies and feedback-rate convergence, not only small changes in iterates. The ledger partitions primary kinetic power into H/He ionization, modeled high-energy heat and unresolved power. Photon absorption power minus primary kinetic power is a separate unresolved binding/relaxation reservoir. No Auger-electron kinetic energy, fluorescence energy, CX thermal energy, net cooling or thermal balance is inferred. `audit_auger_coverage` reports the fraction of absorption affected by the explicit missing-channel single-ionization assumption, single/multiple events and additional electrons; an affected shell is not necessarily a true Auger channel.

```python
from chianti_tools import rt
# table: prepared electron-rate table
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

### Energy-dependent secondary-electron deposition

`rt.FS10Deposition` reads the original Furlanetto & Stoever (2010, MNRAS, 404, 1869) data from `atomic/sec/` (no FS10 subdirectory). Use `FS10PrimaryKernels` with the same subshell Auger branches and photon/energy moments. The six channels are H I, He I, He II ionization, heat, excitation and Ly-alpha (a subset of excitation). The physical prescription uses actual header-derived ionized fractions, linear interpolation on printed energy nodes, ionization thresholds and a conservative energy ledger. The original C interpolation conventions remain a separate diagnostic. Low-energy local thermalization below 10.2 eV is assumed; above 9937.21 eV energy is unresolved by default or continued with constant terminal fractions on explicit request. Nearest-boundary ionization-fraction clipping is explicit; strict rejection is available. Target suppression for non-IGM composition is approximate. No Auger kinetic energy, metal secondaries, electron transport or net thermal balance is inferred.

```python
model = rt.FS10Deposition('atomic/sec')
grid = rt.EnergyGrid.logarithmic(1., 1e5, 2048,
    thresholds_eV=rt.primary_electron_thresholds(data, table.layout,
                                                model.electron_edges_eV))
branches = auger.kernels(data, table.layout, grid, missing='single')
kernels = rt.FS10PrimaryKernels.prepare(data, branches, model)
field = rt.PointSource(sed).thin_field(positions_pc, grid, include_energy=True)
result = rt.solve_coupled_equilibrium(table, temperature_K, hydrogen_density_cm3,
    abundance_per_H, branches, field, primary_bands=kernels, deposition=model,
    charge_exchange=cx, cx_outside='zero', cx_invalid='zero', threads=8)
```

#### Two-moment secondary-electron deposition

For each shell, the photoelectron kinetic energy is $K=E-I_s$.
Shift the electron-band and threshold edges by $I_s$ into the photon grid.
The FS10 deposition function for channel $a$ is $d_a(K,x)$ in eV per
injected electron, where $x=f_{\rm HII}$. Ionization channels use
$d_a=\chi_a Y_a$ (threshold times secondary yield); heating and excitation
use $K$ times their appropriate tabulated fractions.

Define two nonnegative equivalent photon weights at the group edges,
using the actual photon and energy moments:

$$
w_{g,+}=\frac{F_g-u_{\rm eV}E_g\Phi_g}
{u_{\rm eV}(E_{g+1}-E_g)},\qquad w_{g,-}=\Phi_g-w_{g,+}.
$$

These exactly conserve both group moments. With midpoint cross section
and linear interpolation of the deposited energy within that group,

$$
p_{i,s,a}(x)\simeq u_{\rm eV}\sum_g\sigma_{i,s}(\bar E_g)
\left[w_{g,-}d_a(E_g-I_s,x)+
w_{g,+}d_a(E_{g+1}-I_s,x)\right].
$$

Only active groups contribute. This is a quadrature for the selected
interpolant, not an arbitrary exact within-group deposition spectrum.
The per-ion powers are weighted by populations to form volumetric
powers. For available target species $a$ and ionization power $P_a$,
the additional per-target frequency is
$\Gamma_a^{\rm sec}=P_a/(n_a\chi_a u_{\rm eV})$.
Unavailable targets contribute no secondary events; the removed energy
stays unresolved. The energy ledger for primary electrons is

$$
P_{\rm primary}=P_{\rm HI}+P_{\rm HeI}+P_{\rm HeII}
+\mathcal H_{\rm modeled}+P_{\rm exc}+P_{\rm unresolved},
\qquad 0\le P_{\mathrm{Ly}\alpha}\le P_{\rm exc}.
$$

Ly-alpha is part of excitation, not another independent energy sink.
These optional deposition kernels are numerically qualified in M12.4h
under the FS10 data and target-availability assumptions; the integrated
M12.10.8 AMR application does not enable this feedback.

### KM93 Auger energy metadata

The KM93 electron-distribution table provides charge branching, mean Auger kinetic energy and signed discrepancy metadata. Keep original Lotz thresholds distinct from Verner thresholds. The signed remainder is not heat.

### KM93 fluorescence yields

Table 3 is an external input; obtain it separately under the appropriate data terms.

`rt.FluorescenceYields("atomic/auger/table3")` reads all 30-character CDS records. `records[(Z,q,s,delta,line_id)]` gives an immutable `FluorescenceRecord`; `by_vacancy[(Z,q,s)]` retains tuples in source order. The emitting charge is `q+1+delta`, not the final cascade charge. `mean_photon_number(Z,q,s)` sums original decimal photon yields, and `mean_energy_eV(Z,q,s)` sums yield times photon energy. Yields may exceed unity; do not normalize or divide by 10000. Absent vacancy keys raise `KeyError`. The 1440 fluorescence vacancies include 385 absent from table2; 35 table2 vacancies are absent from table3. No implicit zero or inner join is used. These are approximate photon energies, not precision spectroscopy or a deposited heat model.

```python
from chianti_tools import rt
fl = rt.FluorescenceYields("atomic/auger/table3")
print(fl.mean_photon_number(26, 0, 1))
print(fl.mean_energy_eV(26, 0, 1))
```

### Ionic potential and fluorescence energy kernels

`rt.IonizationPotentials(chianti_root)` reads the CHIANTI 11.0.2 ground-state `ip/chianti.ip` file, converting wavenumbers from cm^-1 to eV with hc/e. Initial charge is stage minus one. Missing ionization potentials raise. A transition from charge q to u requires the sum of successive ionization potentials between q and u; the adjacent and nonadjacent photo-transition cross sections are multiplied by this energy. Fluorescence uses the mean photon energy sum of KM93 table3 (yield times photon energy, without normalization), with exactly the existing Auger mapping weights (1:2 for p-shell fine structure). Both energy kernels have units eV cm^2. Verner threshold energy is contracted independently; primary kinetic power uses the accepted optional radiation energy moment. Native contraction routines are reused, with no new native ABI or equilibrium changes.

```python
from chianti_tools import rt
ip = rt.IonizationPotentials('./chianti')
auger = rt.AugerProbabilities('atomic/auger/table2')
fl = rt.FluorescenceYields('atomic/auger/table3')
data = rt.PhotoCrossSections('atomic')
layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
grid = rt.EnergyGrid.logarithmic(1., 1e5, 512,
    thresholds_eV=data.thresholds(layout, model='subshell'))
k = rt.RelaxationEnergyKernels.prepare(data, auger, fl, ip, layout, grid,
    missing_auger='single', missing_fluorescence='partial')
# Given a compatible PlasmaState and RadiationField:
r = k.volume_rates(state, field, threads=8)
print(r.ionic_potential_power, r.known_fluorescence_power)
print(r.remaining_power, r.incomplete_events)
```

The shell-event energy ledger distinguishes primary kinetic energy,
Auger kinetic energy, ionic potential, known fluorescence and an
unresolved (possibly signed) relaxation remainder. For a charge jump $j$,

$$
\Delta E_{\rm ion}(Z,q,j)=\sum_{k=0}^{j-1}\chi_{Z,q+k},
\qquad \overline E_{\rm ion}=\sum_jP_j\Delta E_{\rm ion}(Z,q,j).
$$

The event-level conservation convention is

$$
E_\gamma=K_{\rm primary}+\sum_a K_{{\rm Auger},a}
+\sum_l E_{{\rm fluorescence},l}+\Delta E_{\rm ion}
+E_{\rm unresolved}.
$$

KM93 supplies mean quantities, not a reconstructed event-by-event
cascade. With the total mean Auger kinetic energy $\overline E_A$,
the expected number of Auger electrons is
$\overline N_A=\sum_j(j-1)P_j$, and the mean-electron prescription
uses $\overline K_A=\overline E_A/\overline N_A$ if positive.
Because FS10 is energy dependent, depositing this mean electron
$\overline N_A$ times is an explicit approximation; depositing the
combined kinetic energy as a single electron is a different model.
The signed remainder is not thermal energy (TDR M12.4i.3--5).

### Explicit Auger-energy prescriptions

`rt.AugerEnergyKernels.prepare(data, auger, relaxation, prescription="tabulated", invalid="raise")` selects mean kinetic energies per vacancy. The alternative `km93_corrected` uses the signed KM93 equation (7), while `energy_balance` uses the Verner threshold minus CHIANTI ionic potential and known KM93 fluorescence energies (a mixed-source approximation assuming no remaining excitation for Auger-producing vacancies). All require complete data and nonnegative candidate and residual energies. The mean multiplicity is the expectation of ejected electrons minus one. Positive energy with zero Auger multiplicity is rejected. For a one-electron ion, the candidate is zero. There is no clipping or automatic fallback; even small negative residuals are retained and rejected. `invalid="partial"` explicitly excludes rejected components from the accepted kinetic kernel, while retaining the per-vacancy signed diagnostics, rejected event rates and rejected binding power. Missing power is unknown rather than physical zero. `volume_rates` returns accepted Auger kinetic power, not heat; the residual is signed. No change to the established charge branching or FS10 deposition. Individual electron spectra and deposition remain pending.

```python
kinetic = rt.AugerEnergyKernels.prepare(
    data, auger, kernels,
    prescription="energy_balance", invalid="partial",
)
result = kinetic.volume_rates(state, field, threads=8)
print(result.auger_power, result.rejected_events)
```

### Mean-energy Auger-electron FS10 deposition

The opt-in `rt.FS10AugerKernels` interface couples explicit Auger kinetic power to the FS10 model. For each accepted original fine-structure vacancy, define the expected Auger multiplicity $N_A=\sum_j (j-1)P_j$ and mean energy $K_A=E_A/N_A$ when $E_A>0$. The mean-electron approximation deposits $N_A D_c(K_A,x)$ eV per absorption in channel $c$, where $D_c$ is the FS10 deposited energy per electron. The mean multiplicity is not an integer event count; the unknown true electron spectrum is not reconstructed. Evaluate each component before applying its statistical weight, then contract with the photon-group cross section and local ion densities. The kinetic energies are independent of incident photon energy once a vacancy is formed. Rejected or missing components do not enter deposition; signed atomic discrepancies and rejected absorption event/binding budgets are preserved. FS10 boundary and reference-mixture assumptions remain unchanged.

```python
# Construct relaxation kernels with the FS10 photon thresholds inserted.
grid = rt.EnergyGrid.logarithmic(1., 1e5, 2048,
    thresholds_eV=rt.primary_electron_thresholds(data, layout,
                                                deposition.electron_edges_eV))
relaxation = rt.RelaxationEnergyKernels.prepare(
    data, auger, fluorescence, ip, layout, grid,
    missing_auger='single', missing_fluorescence='partial')
kinetic = rt.AugerEnergyKernels.prepare(data, auger, relaxation,
    prescription='energy_balance', invalid='partial')
combined = rt.FS10AugerKernels.prepare(data, kinetic, deposition)
# Construct a compatible field on grid, including photon and energy moments.
r = rt.solve_coupled_equilibrium(table, temperature_K, hydrogen_density_cm3,
    abundance_per_H, relaxation.branches, field,
    primary_bands=combined, deposition=deposition, threads=8)
print(r.auger_deposition.auger.heat_power)
print(r.auger_deposition.energy.rejected_events)
print(r.auger_deposition.remaining_power)
```

Primary and Auger per-ion powers at the 14 FS10 ionization nodes are prepared separately, added before applying target-availability suppression and iterated self-consistently. `secondary` returns combined electron deposition, while `auger_deposition` retains both separate final-state partitions and the original relaxation ledger. The `band_power_erg_cm3_s` of the combined result contains both accepted kinetic powers. The existing `unresolved_shell_binding_power` field excludes accepted Auger power for this opt-in model, but still contains ionic potential and known fluorescence energy; the signed residual after those are removed is `auger_deposition.remaining_power`. The full photon ledger is primary plus Auger kinetic power plus ionic potential plus known fluorescence plus signed residual. Ly-alpha remains a subset of excitation. The output-byte limit covers the two prepared rate arrays and one combined array, not all temporary memory or RSS. No default changes, physical cascade reconstruction, transport or net thermal balance are claimed. The existing primary-only interface remains unchanged.

### Intrinsic fluorescence-line photon and energy emissivities

`rt.FluorescenceLineKernels` exposes the original Kaastra & Mewe (1993; KM93, A&AS 97, 443) Table 3 fluorescence records using the same Verner & Yakovlev (1995; V95) subshell cross sections, threshold-aligned photon groups and statistical fine-structure weights as the vacancy-relaxation energy ledger. For initial ionic charge $q$, original vacancy $v$, and V95 subshell $s$, the cell-local vacancy-production rate and emitted line powers are

$$
R_{Z,q,v}=n_{Z,q}\sum_{s,g}w_{s,v}\sigma_{Z,q,s}(\bar E_g)\Phi_g,\qquad
\eta_l=R_{Z,q,v}\omega_l,\qquad
\varepsilon_l=\epsilon_{\rm eV}E_l\eta_l.
$$

Here $\eta_l$ is the photon emissivity (photons cm$^{-3}$ s$^{-1}$), $\varepsilon_l$ is the energy emissivity (erg cm$^{-3}$ s$^{-1}$ integrated over all solid angles), $\Phi_g$ is the group photon intensity, and $\omega_l$ is the original expected photon count per vacancy. No electron-density factor is applied. Use the existing equilibrium fractions or an explicitly supplied `PlasmaState`; temperature is not solved by fluorescence. The optional radiation energy moment does not enter this contraction. Unlike a probability, a fluorescence yield need not be less than one. Known radiative channels are independent of whether the separate Auger energy prescription accepts a vacancy. Missing radiative contributions remain unknown.

```python
from chianti_tools import rt
fluorescence = rt.FluorescenceYields('atomic/auger/table3')
# data, layout, grid and field are the existing V95/FS10 inputs.
lines = rt.FluorescenceLineKernels.prepare(
    data, fluorescence, layout, grid, missing='partial')
# Optional check against the relaxation kernel:
lines.check_relaxation(relaxation)
# r is the previously solved coupled equilibrium result.
line_rates = lines.volume_rates(r.equilibrium.state, field, threads=8)
print(line_rates.known_fluorescence_power)
print(line_rates.known_photon_rate)
print(line_rates.missing_fluorescence_events)
print(line_rates.missing_absorption_fraction)
for j, record in enumerate(line_rates.records):
    if record.Z == 26 and record.shell == 1:
        print(record.q, record.emitting_charge, record.line_id,
              line_rates.energy_keV[j], line_rates.wavelength_angstrom[j],
              line_rates.photon_emissivity[:, j],
              line_rates.energy_emissivity[:, j])
```

The line arrays have shape `(cells, original_records)`. Identity is `(Z, q, shell, delta, line_id)` with emitting charge `q + 1 + delta`; this need not be the final cascade charge. Records are ordered by `(Z,q,shell)`, then original catalogue order. Original approximate line energies and decimal yields are retained, including explicit zero-yield records. Identical photon energies are not merged at this stage. `energy_eV`, `energy_keV` and `wavelength_angstrom` use $hc=12398.4198433$ eV Angstrom. There is no claim of high-resolution atomic line energies. The result includes original source hashes and missing vacancy keys.

The strict default `missing='raise'` rejects active unlisted multi-electron vacancies. The opt-in `missing='partial'` returns the known emissivities and the cross-section-weighted missing absorption-event rate, not an estimate of unlisted emission. `missing_absorption_fraction` is NaN if there are no absorption events. One-electron ions cannot fluoresce after photoionization to the bare nucleus. No synthetic fluorescence yields, guessed line energies or rescaling are introduced.

```python
import numpy as np
# Bin-integrated, unbroadened intrinsic emission on a 0.1--10 keV grid.
spectrum = line_rates.bin_spectrum(np.geomspace(100., 1e4, 401))
print(spectrum.photon_emissivity, spectrum.energy_emissivity)
print(spectrum.below_photons, spectrum.above_photons)
print(spectrum.below_energy, spectrum.above_energy)
```

The lower edge of each bin is inclusive and the last upper edge is included. Photon and energy moments are deposited independently using the original photon energies (not bin-center energies). The binned photon and energy sums plus below/above losses equal the original line sums. The line energy sum must recover `RelaxationEnergyRates.known_fluorescence_power` when using the same sources, grid and state. No renormalization of the retained band is performed. There is no intrinsic line width, Doppler shift, instrumental response, line opacity, escape probability, reabsorption or net thermal balance.

The kernel stores one group cross section per active known vacancy rather than per fluorescence line. Existing native OpenMP contractions are reused without ABI or default changes. The `max_kernel_bytes` guard covers the retained cross-section arrays, not all temporary copies or total RSS. `max_output_bytes` limits cell-local work/output arrays; slice the supplied state and radiation field into bounded batches for large meshes. The spectrum guard covers two output grids and four loss vectors. Full H--Zn *kernel* qualification does not extend the coupled ten-element equilibrium scope.

The optional output prefix produces a CSV line table, binned NPZ spectrum and JSON provenance. Fluorescence Table 3 must be obtained separately under appropriate data terms.

### Recommended explicit electron-rate configuration

The modern CHIANTI provider is recommended explicitly for new RT equilibrium calculations. Existing public signatures and defaults are unchanged. This ten-element nonrelativistic profile is a scoped reference configuration.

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

Keep primary/Auger kinetic energy, ionic potential, known fluorescence and signed relaxation remainder separate. Missing coverage remains unresolved; the remainder is not net heat. Dark CIE without charge exchange differs from dark coupled equilibrium with charge exchange.

## 10. Thermal Balance and Cooling

Heating and cooling are evaluated for explicitly supplied states or with a coupled thermal root. GF2012 and modern CHIANTI have different physical models and coverage; numerical agreement is not physical identity.

### GF2012 ion-by-ion cooling

The original GF2012 tables, KM93 fluorescence, FS10 and XSTAR-derived Compton files are restored in the supplementary atomic inventory (atomic/). Their source terms, restricted scope and opt-in requirements remain unchanged; redistribution clearance remains pending.

The original Gnat & Ferland (2012, ApJS 199, 20, [DOI](https://doi.org/10.1088/0067-0049/199/1/20)) tables are externally supplied under `atomic/cooling/`. All H–Zn stages (495), including bare ions, are retained. The tabulated domain is 10,000–100,000,000 K (189 printed nodes per element). Coefficients are in erg cm^3 s^-1. The last column is the original elemental CIE coefficient, exposed separately as a diagnostic and never used to weight arbitrary PIE populations.

$$
C_{Z,q}=n_e n_{{H}} A_Z f_{Z,q}\Lambda_{Z,q}(T),\qquad C=\sum_{Z,q}C_{Z,q}.
$$

```python
from chianti_tools import rt
cooling = rt.GnatFerlandCooling("atomic/cooling")
# state is a supplied PlasmaState, e.g. result.equilibrium.state
cooling_table = cooling.prepare_table(state.layout, outside="raise")
rates = cooling_table.volume_rates(state)
print(rates.electron_density_cm3, rates.total_power)
print(rates.ion_power, rates.element_power)
```

`evaluate(T)` returns packed coefficients ordered by ascending ionic charge. The prepared table retains original knots inside an optional requested temperature interval; it does not silently resample across slope changes. `element_table(Z)` returns original temperatures, ion columns and the separate CIE column. `cie_coefficient(Z,T)` interpolates the last column. `source_sha256` records consumed original files. The NumPy contraction recomputes charge-neutral electron density from the supplied state. Use bounded cell batches for large simulations. No native rebuild is needed for cooling itself.

The default rejects out-of-range temperatures, including the 300 K hard-field test. `outside="superwind"` explicitly reproduces the historical constant low-T and square-root high-T continuations, with `outside_temperature` marking unsupported values. This is not a low-temperature physical model. GF2012 is a Cloudy 10.00 low-density, optically thin total electron kinetic cooling model; its losses already include excitation, ionization, recombination kinetic losses and bremsstrahlung. Do not add overlapping process-resolved cooling. Mixing GF2012 and modern CHIANTI ion fractions is an approximate model, not Cloudy physical parity. No cooling from neutral collision partners, dust or molecules is asserted.

The thermal inventory audits the restored GF2012 files and the optional XSTAR Compton grid under the supplied atomic root. Use the explicit Compton and thermal interfaces in the following sections.

### Fixed-temperature FS10 heating and GF2012 cooling

Use the converged coupled equilibrium state without changing its temperature or populations. The partial net thermal power is $L=H_{\rm primary}+H_{\rm Auger}-C_{\rm GF2012}$ (erg cm$^{-3}$ s$^{-1}$). The single-temperature ideal monatomic energy density is $u=3k_B T(n_e+n_{\rm H}\sum_Z A_Z)/2$. Heating, cooling and net times are $u/H$, $u/C$ and $u/|L|$ in seconds; zero denominators return infinity, including vacuum. These are instantaneous diagnostic times, not evolution times.

```python
from chianti_tools import rt
# result is the converged FS10 primary + Auger coupled equilibrium result.
gf = rt.GnatFerlandCooling("atomic/cooling")
table = gf.prepare_table(result.equilibrium.state.layout, outside="raise")
thermal = rt.fixed_temperature_diagnostics(result, table)
print(thermal.primary_heat, thermal.auger_heat, thermal.total_heat)
print(thermal.cooling.total_power, thermal.net_power)
print(thermal.thermal_energy_density, thermal.heating_time_s)
print(thermal.cooling_time_s, thermal.net_time_s)
```

The diagnostic requires the combined deposition ledger and rejects residuals above 1e-9, inconsistent charge or heat additivity, and nonfinite/negative heat arrays. Cooling uses the charge sum from final fractions. Unresolved electron energy, excitation, fluorescence, ionic potential energy and signed relaxation remainder are not heat. Strict GF2012 bounds remain 1e4–1e8 K; historical continuation is explicitly flagged and not physically qualified. No Compton exchange, thermal root, CX energy defect, transport or complete physical thermal balance is claimed. Do not add overlapping process-resolved cooling.

The archived-state qualifier independently replays the prior AGN populations; full actual-data qualification requires CHIANTI 11.0.2 and the original SEDs.

### Thomson and XSTAR Compton exchange

The Compton radiation input contains positive photon energies and nonnegative cell-major angular energy weights $W_i=\int_i 4\pi J_E\,dE$ (erg cm$^{-2}$ s$^{-1}$). These are $c$ times local radiation energy density, not a net vector flux; a single freely streaming radial beam is the special case where the scalar equals its flux. For a prescribed SED and radius, integrate the represented spectral interpolant; do not restrict the Compton integral automatically to the photoionization band.

Let $\theta=k_B T_e/(m_ec^2)$ and $\epsilon=E/(m_ec^2)$. The Thomson reference and XSTAR table models are alternatives:

$$
Q_{\rm T}=n_e\sigma_T\sum_i W_i(\epsilon_i-4\theta),\qquad Q_{\rm X}=-n_e\sigma_T\sum_i W_i K(\theta,\epsilon_i).
$$

The original XSTAR `coheat.dat` is a signed photon-gain kernel; the gas-gain sign is opposite. The 101-by-101 printed grid uses bilinear interpolation of the signed values on log coordinates. The low-energy limit $K\simeq4\theta-\epsilon$ and the cold-electron Klein–Nishina energy-transfer integral independently support its cross-section normalization. See the [XSTAR manual, Thermal Equilibrium](https://heasarc.gsfc.nasa.gov/docs/software/xstar/docs/sphinx/xstardoc/docs/build/html/physics.html#thermal-equilibrium) (Ross 1979; Shestakov et al. 1988, JQSRT 40, 577). The exact generating release and external executable parity remain unverified.

The Thomson reference temperature is $T_C=\sum_i W_i E_i/(4k_B\sum_i W_i)$ with energies in erg; it is not the XSTAR zero-exchange temperature. A dark field has undefined (NaN) $T_C$ and zero powers. Thomson rejects active $\theta$ or $\epsilon$ above the explicit default limit 0.01. This is a conservative approximation guard, not a universal accuracy certificate. The XSTAR table spans dimensionless coordinates $10^{-7}$--$10^2$ (photon energies approximately 0.0511 eV--51.1 MeV). The strict default rejects active nodes outside the table. Historical `outside="clip"` explicitly clips coordinates and returns the affected fraction of incident energy; this is not validated extrapolation. A specified SED band reports its excluded luminosity fraction. The two fractions describe coverage, not missing heating.

```python
from chianti_tools import rt
# sed is an absolute SED; distances are in pc; temperatures are in K.
k = rt.XstarComptonKernel("atomic/compton/coheat.dat")
rad = rt.ComptonRadiation.from_sed(
    sed, [1000., 10000., 100000.],
    band_eV=(k.energy_eV[0], k.energy_eV[-1]),
    split_energies_eV=k.energy_eV, order=32,
)
c = rt.compton_rates([1e4, 3e4, 1e5], [100., 100., 100.],
                     rad, backend="xstar", kernel=k)
print(c.heating, c.cooling, c.net_power)
print(c.thomson_temperature_K, c.outside_fraction, c.excluded_sed_fraction)
# The same interface accepts a converged FS10/GF2012 result.
thermal = rt.compton_thermal_diagnostics(result, cooling_table, rad,
                                        backend="xstar", kernel=k)
print(thermal.total_heat, thermal.total_cooling, thermal.net_power)
```

`ComptonRadiation.from_sed` uses Gauss–Legendre integration in log energy, split at original SED knots and optional extra knots (use XSTAR energies for the table). Use bounded cell batches. `ComptonRadiation.from_field(field)` requires group energy and photon moments and explicitly approximates the spectrum by the mean photon energy of each group. Those moments alone do not determine the second photon moment needed by Thomson; the approximation must be frequency-converged. For general radiation, supply the angular energy weights directly, for example `rt.ComptonRadiation([[100., 1000.]], [[1., 2.]])`. No source geometry is assumed by the rate function.

The positive and negative spectral parts give nonnegative $H_C$ and $C_C$ and $Q_C=H_C-C_C$; they are not individual microscopic scattering probabilities. At the final converged populations the partial ledger is

$$
L=H_{\rm primary}+H_{\rm Auger}+H_C-C_{\rm GF2012}-C_C.
$$

The wrapper preserves the fixed-temperature result in `base`, adds only Compton exchange, and recomputes instantaneous thermal times from the same thermal energy. Existing APIs and defaults are unchanged. GF2012 strict bounds still apply; no thermal root, Comptonization, radiative transfer, complete thermal physics, or relativistic plasma-equilibrium qualification is provided.

The historical superwind calculation clips both axes, uses trapezoidal integration on the original SED samples, and interpolates precomputed positive and negative powers in log temperature. Its net agrees on identical nodes with the signed contraction. The new quadrature instead integrates the declared SED interpolant. These are distinct numerical models; the sparse AGN SED produces significant quadrature differences. Do not interpret the historical comparison as full Athena++ hydro or XSTAR executable parity.


### Initial coupled thermal-equilibrium root solver

`rt.solve_thermal_equilibrium` is a single-cell, isochoric, bracketed **partial** thermal-equilibrium solver. Hydrogen density, elemental abundances and the two representations of the local radiation field are fixed. The caller is responsible for their physical consistency: the photoionization field can use the threshold-aligned 1 eV–100 keV grid while the Compton representation covers the broader SED. At each trial temperature the complete coupled ionization solver is called again, including explicit primary/Auger FS10 deposition and selected CX policies. Prepared atomic tables and kernels are reused; no interpolated ionization states or temperature-dependent radiation transport are assumed.

$$
L(T)=H_{\rm primary}+H_{\rm Auger}+H_C-C_{\rm GF2012}-C_C.
$$

The logarithmic midpoint $T_m=\sqrt{T_lT_h}$ is used to maintain a sign-changing bracket. Convergence requires the normalized residual

$$
\delta_{\rm th}=\frac{|L(T)|}{H(T)+C(T)}\leq10^{-6}
$$

with positive total denominator and accepted inner stationarity/secondary feedback residuals at most $10^{-9}$. Width alone never certifies a root. The bounds must lie inside the prepared rate and cooling domains and the strict GF2012 interval $10^4$–$10^8$ K. The explicitly selected Compton backend retains its own coverage guards (the Thomson guard can restrict the admissible bracket further). The root solver does not accept historical GF2012 continuation. No net ionization-potential, fluorescence, excitation or unresolved power is promoted to heat.

```python
solution = rt.solve_thermal_equilibrium(
    rate_table, hydrogen_density_cm3=100.,
    abundance_per_H=abundance, branches=relaxation.branches,
    field=field, cooling_table=cooling_table,
    radiation=compton_radiation, backend="xstar", kernel=compton_kernel,
    outside="clip", temperature_bounds_K=(1e4, 1e6),
    equilibrium_options=dict(charge_exchange=cx, cx_outside="zero",
        cx_invalid="zero", cx_method="native", primary_bands=bands,
        deposition=deposition, threads=8),
)
print(solution.status, solution.bracket_K)
if solution.converged:
    print(solution.temperature_K, solution.thermal.net_power)
    print(solution.equilibrium.equilibrium.state.fractions)
```

Here `bands` is the prepared `FS10AugerKernels`, not just the primary kernel. Explicit `outside="clip"` is for the original PG1211 SED coverage; use `raise` with an appropriately supported Compton spectrum otherwise. `ThermalEquilibriumResult.history` contains each successful `ThermalTrial` (temperature in K, heating/cooling/net in erg cm$^{-3}$ s$^{-1}$, normalized residual or `None` at zero total power). Failed inner evaluations report `evaluation_failed` and `failed_temperature_K`; invalid configuration raises. `no_bracket` means endpoint signs agree and does not exclude interior roots. `degenerate` flags a zero-power evaluation, not a unique temperature. `residual_not_met` and `max_iterations` are nonconverged statuses. Only a converged result returns a solution temperature and full plasma/thermal ledger. Multiple-root enumeration, stability, low-temperature extension, missing process accounting, and external physical comparison remain future milestones. No change to existing fixed-temperature defaults.

### Finite thermal scans and isochoric stability

`rt.scan_thermal_equilibrium` accepts the same fixed single-cell inputs as
`rt.solve_thermal_equilibrium`, with `n_temperature=81` logarithmically spaced
samples by default. It returns ordered `ThermalRoot` objects, scan samples,
failed evaluations, unresolved intervals and near-zero same-sign extremum
candidate intervals. Sign changes are refined using the coupled thermal
logarithmic bracket solver; exact nondegenerate sampled zeros are retained.
No interpolation bridges failed or degenerate samples. A finite scan cannot
certify that all roots have been found. Tangencies are candidates only, not
certified roots unless an exact sampled zero is obtained.

For each root, the solver re-evaluates coupled equilibrium at $T\exp(\pm h)$
for $h=10^{-3}$ and $h/2$ by default. The central slope is

$$
D_h=\frac{\mathcal L(T e^h)-\mathcal L(T e^{-h})}{T(e^h-e^{-h})}.
$$

Two nonzero slopes of the same sign with relative discrepancy at most 5%
are classified as stable (negative) or unstable (positive). Boundary roots,
failed perturbations and nonconverged slopes are indeterminate. This is a
local isochoric diagnostic along instantaneous ionization equilibrium at
fixed radiation, not time-dependent stability. Isobaric stability requires
a separately defined pressure constraint and density-dependent recalculation;
it is not implemented here. The strict GF2012 range remains 1e4–1e8 K.

```python
scan = rt.scan_thermal_equilibrium(
    rate_table, 100., abundance, relaxation.branches, field,
    cooling_table, compton_radiation, backend="xstar",
    kernel=compton_kernel, outside="clip", n_temperature=81,
    equilibrium_options=options,
)
for root in scan.roots:
    print(root.temperature_K, root.stability, root.dnet_dT)
print(scan.unresolved_intervals_K, scan.tangent_candidates_K)
```

### Modern CHIANTI process-resolved electron cooling (partial)

`rt.ChiantiCooling` is an independent opt-in CHIANTI 11.0.2 provider for electron-impact excitation cooling, direct ionization (DI), and excitation-autoionization (EA). It does not replace or augment the aggregate GF2012 cooling table. The latter already contains overlapping processes. This excitation/DI/EA subset alone is not a complete thermal equilibrium model. See the process-resolved thermal-loss ledger below for the separately tracked RR/DR, free-free and CX terms.

For level fractions $p_l$, excitation/de-excitation rate coefficients $q_{lu},q_{ul}$ (cm³ s⁻¹) and internally consistent level energy differences $\Delta E_{ul}$ (erg), the net electron energy loss coefficient is

$$
\Lambda_{\rm CEL}(T,n_e)=\sum_{u>l}(p_lq_{lu}-p_uq_{ul})\Delta E_{ul}.
$$

At stationary electron-only collisional-radiative equilibrium this equals $\sum_{u>l}p_u A_{ul}\Delta E_{ul}/n_e$. The low-density ground-state limit is $\sum_u q_{0u}\Delta E_{u0}$, with an explicit radiative relaxation path requirement. The solver uses all represented radiative transitions, including theoretical negative-wavelength lines and zero-wavelength two-photon decays (count the total decay energy once). It uses the same level energy differences for detailed balance and energy closure. There is no external pumping, proton excitation, trapping or collisional coupling to other charge states. Known autoionization files, nonpositive radiative level identifiers, collision-connected levels at/above the ionization threshold, inverted energy order and unsupported or missing CEL records are rejected in strict mode; the explicit `missing="partial"` mode omits the affected stage and retains its reason. These omissions are unknown cooling, not physical zero. The dedicated strict SCUPS reader validates each record and does not confuse negative type-6 log-strength knots with record terminators; independent mathematical descaling uses cubic splines, the six Burgess–Tully inverse scalings, endpoint hold outside stored scaled knots and nonnegative clipping for non-logarithmic strengths. This is not a claim of full ChiantiPy executable parity or complete bound-state coverage.

The DI/EA split reuses the explicit raw-rate prescription (full knots, local PCHIP, strict nonnegative DI, split-24 quadrature, nonrelativistic temperature window 100–1e8 K). For the initial ground-state threshold approximation,

$$
\Lambda_{\rm DI}=C_{\rm DI}\chi,\qquad \Lambda_{\rm EA}\simeq C_{\rm EA}\chi.
$$

EA threshold-energy accounting is approximate; DI uses the total qualified ground-stage rate times the ground-state ionization potential (not shell-resolved electron energy loss). The coefficients have units erg cm³ s⁻¹. The volumetric process powers are $n_e n_{Z,q}\Lambda_{Z,q}$, with charge-neutral electron density recomputed from supplied fractions. Bare ions have exact zero in these three channels only. All table arrays are finite and nonnegative, with exact node recovery and log-temperature interpolation (log-positive coefficients, linear coefficient interpolation for zero endpoints); no temperature extrapolation. Fixed-density mode requires the supplied state's electron density to match the prepared density. The low-density mode is an approximation, not a universal guarantee at arbitrary density.

```python
from chianti_tools import rt
import numpy as np

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
provider = rt.ChiantiCooling("./chianti")
inventory = rt.inventory_chianti_cooling("./chianti", layout)
table = provider.prepare_table(layout, np.geomspace(1e4, 1e8, 801),
                               density_mode="low_density", missing="partial")
# state: an existing PlasmaState with the same layout
rates = table.volume_rates(state)
print(rates.line_power, rates.direct_ionization_power)
print(rates.excitation_autoionization_power, rates.total_power)
print(rates.ion_process_power.shape)  # cell, packed ion, process (CEL, DI, EA)
print(table.missing_cel, table.issues)
print(table.source_sha256)
```

Use `density_mode="fixed_density", electron_density_cm3=ne` for an explicitly prepared positive density. Sparse stationary populations are checked for normalization, nonnegativity, stationarity and collisional/radiative energy closure. Low-density preparation is blocked over ground transitions; finite-density solves can be expensive. `line_power` includes two-photon excitation cooling and must not be counted again in a subsequent continuum ledger. The provider is restricted to CHIANTI 11.0.2 and H–Zn layouts. Strict missing DI/EA inputs always raise even with partial CEL enabled. Inventory and coverage are separate: file presence is not proof of valid model completeness.

### Opt-in CHIANTI bound-network compatibility


Recovery reads the CHIANTI modern fixed-width ELVLC layout, checks the original reader against those fields, and uses a consistent observed-with-theoretical-fallback energy map. If bound spontaneous transitions would run uphill, a complete theoretical map may be selected only if bound membership is unchanged and the radiative inversions disappear. Collision pairs are oriented by the selected energies (the SCUPS fit energy remains unchanged); a spontaneous A coefficient is never reversed. Bound levels below the ground-state ionization threshold are retained unless explicitly identified as autoionizing. All incident/exiting excluded channels are recorded; no excluded excitation is added to CEL or EA. This is a restricted electron-only bound submodel, not a full coupled autoionization/cascade solution. An explicit `exclude_inverted_radiative=True` option drops residual inverted radiative records only in partial mode, and is not recommended as a default physical model. Invalid/duplicate SCUPS records remain rejected with offending headers; metastable ground-excitation traps remain invalid in ground-state low-density mode. Fixed-density evaluation is available as before.

```python
provider = rt.CompatibleChiantiCooling('./chianti')
table = provider.prepare_table(layout, temperature_grid, missing='partial')
rates = table.volume_rates(state)
print(table.recovery_audit)  # original failure, retained IDs, exclusions, energy basis
print(rates.missing_cel)    # omitted stages
print(rates.partial_cel)    # represented but incomplete extracted networks
```

### Robust stationary populations and generalized metastable cooling


`stationary_level_populations` uses a column-oriented nonnegative event matrix. For departure rates $s_j=\sum_{i\ne j}R_{ij}$ and $P_{ij}=R_{ij}/s_j$, solve $(I-P)w=0$ and recover $p_j\propto w_j/s_j$. First remove unreachable and transient states; require a single reachable closed class. The anchored sparse jump-chain solve validates both global and per-level original physical event balance (relative tolerance $10^{-8}$, the latter with an absolute $10^{-300}$ flux guard), nonnegative populations without clipping, and normalization. A bounded positive state-elimination fallback (GTH-type, at most 1500 levels) avoids subtraction of nearly equal rates; it is explicitly reported by `return_method=True`. This does not imply all actual CHIANTI matrices will converge. The finite-density energy closure tolerance remains $10^{-7}$. The qualifier constructs independent scalar FITPACK collision rates and a row-oriented, reversed-order positive state reduction reference. If the candidate uses positive elimination, the reference shares the mathematical reduction method but not its implementation, orientation or ordering; it is not a wholly independent algorithm in that case. Reference execution does not depend on production success.

The generalized metastable limit is computed analytically to first order in electron density, not by imposing a numerical population floor. For a radiative DAG, let $B_{ia}$ be the probability that a cascade from level $i$ terminates at radiative sink $a$; structurally unreachable sinks are excluded and recorded. The reduced electron collision network is $K_{ba}=\sum_i q_{ai}B_{ib}$ for $b\ne a$. Its normalized stationary sink populations $p_a^{(0)}$ give

$$
\Lambda_0=\sum_a p_a^{(0)}\sum_i q_{ai}\left(E_i-\sum_b B_{ib}E_b\right).
$$

Evaluate expected cascade radiation independently from collisional energy transfer, and reject nonconservative results. Require irreducibility over structurally reachable radiative sinks; higher-order selection among disconnected first-order classes, radiative cycles, proton collisions, pumping and complete autoionization/cascade physics remain outside scope. The separate `generalized_metastable=True` option attempts recovery only of the previous ground-radiative-path omissions; all previously represented f.1 CEL and DI/EA coefficients are retained exactly. This is not a generalized recalculation of every previously represented model, some of which may also merit a metastable audit. The model table remains low-density; direct finite-density evaluation is available after preparation. The original f and f.1 APIs remain unchanged.

```python
provider = rt.RobustChiantiCooling('./chianti')
table = provider.prepare_table(layout, temperature_grid,
    missing='partial', exclude_inverted_radiative=True,
    generalized_metastable=True)
rates = table.volume_rates(state)
rad, coll, population, method = provider.finite_density(
    26, 6, 22283.507485, 117.423510, return_method=True)
print(method, table.recovery_audit, rates.missing_cel, rates.partial_cel)
```


### Opt-in low-temperature atomic cooling diagnostics

The cold diagnostic extends numerical evaluation to 100–10000 K without asserting physical low-temperature fit validity. `ColdAtomicCooling` prepares the existing bound-network selection at the warm boundary and evaluates direct cold nodes, with per-node missing/partial CEL masks, SCUPS endpoint-continuation record counts, and explicit errors. The independent direct 10000 K boundary replay must agree within 1e-10 before copying the exact warm coefficients. No interpolation across cold nodes or omissions. A cold metastable failure masks that node only. DI/EA use the accepted split-24 threshold approximation. Existing warm thermal and continuum APIs retain their default 10000–1e8 K range; `temperature_scope="cold_diagnostic"` explicitly permits 100–1e8 K numerical evaluation. Formulas and default choices are unchanged. No GF2012 extrapolation, neutral-particle excitation, molecular or dust cooling, or modern thermal root is added.

```python
from chianti_tools import rt

layout = rt.IonLayout((1, 2, 6, 7, 8, 10, 12, 14, 16, 26))
provider = rt.ColdAtomicCooling("./chianti")
nodes = provider.prepare_nodes(
    layout, rt.COLD_NODES, missing="partial",
    exclude_inverted_radiative=True, generalized_metastable=True,
)
rec = rt.RecombinationThermalLosses("./chianti")
cont = rt.ChiantiContinuumLosses("./chianti")
# state: PlasmaState with all cells at one exact prepared cold temperature.
result = rt.cold_thermal_losses(
    state, nodes, rec, cont, missing="partial",
    mao_unavailable="derivative", gaunt_outside="clip",
)
print(result.rates.electron_cooling)  # erg cm^-3 s^-1
print(result.rates.baseline.missing_cel)  # shape (cells, packed stages)
print(result.rates.recombination.missing_moment)
print(result.mao_used, result.gaunt_outside, result.scups_outside)
print(result.fit_validity_unverified)
```

Mao selection respects the existing declared Z-scaled temperature range; the derivative fallback remains a fitted-rate approximation. Sutherland bounds are strict by default; clipping is explicit and masked. At 100 K, 83/102 charged stages are outside the Gaunt table and only 3/102 are in the Mao fit range (before TR omissions). At 10000 K the counts are 1/102 and 74/102. All six TR overrides remain unresolved for thermal moments. CX is a signed ground-state potential-energy ledger, not automatically heat. Pass `cx=rt.ChargeExchangeFits("atomic/cx/CHXDAT.txt"), ip=rt.IonizationPotentials("./chianti"), cx_outside="zero", cx_invalid="zero"` explicitly for the CX diagnostic. The `zero` policies mask disabled reactions. Cold states at different temperatures must be evaluated separately so a bad fit cannot hide another node. The base low-density electron cooling is distinct from finite-density line diagnostics.

Actual-data qualification targets: complete ten-node ledger and masks, 99/102 represented and 43 partial warm boundary, independent ground and metastable reference records (344 and 52 attempted at 100, 300, 1000, 10000 K), 1940 RR/DR comparisons against the 70-digit reference, 10 priority infrared transition energy-gap matches within 3% (upper energy <=3000 K relative to ground), 30 finite-density comparisons at ne=1 cm^-3, dark log-recurrence CIE and prescribed mixed states, four hard-filtered AGN replays and four fixed-temperature stellar states. Energy-gap matches are candidates, not spectroscopic reidentifications. Unresolved cold metastable cases are recorded as omitted, not counted as successful comparisons. All source inventories and warm results remain explicit. Local: 11 new tests, 130 focused passes in 17.84 s, 9/9 local gates. Full actual-data target 25/25 and 1022 regression passes; pending. Manufactured full-path run completed all 25 gates, 17 passed and 8 failed due to the artificial model/actual-data targets; no real atomic or irradiated-state conclusion follows. No changes to the native ABI, equilibrium solver, or old CEL/DI/EA kernels.


### Matched-population PIE cooling

`rt.prescribed_pie_field` and `rt.compare_pie_cooling` compare GF2012 and modern partial electron cooling on identical stationary ionic populations, composition and prescribed temperature. Five 41-node curves (10^4–10^8 K, nH=100 cm^-3, superwind ISM abundances): dark without CX, dark with CX, 1 Myr Starburst99 at 10 pc, PG1211+143 at 1000 pc, and PG1211+143 at 1 Mpc with photons below 1 keV removed without renormalization. An additional AGN anchor uses the historical composition and exact archived temperature 22283.507485 K. One shared warm cooling table and 1201-node electron-rate table are prepared for all cases. No thermal root or transport is solved.

GF2012 published CIE columns are contextual references only. The modern ledger contains CEL, DI, EA, RR, DR and free-free; retain missing/partial CEL, total-recombination omissions, Mao fallback and Sutherland boundary masks. Photon absorption is separated into primary electron, Auger electron, ionic potential, known fluorescence and signed relaxation remainder. FS10 heat, secondary ionization, excitation and unresolved energy are separate; Ly-alpha is a subset of excitation. Charge-exchange potential energy is not heat. Compton is excluded. Partial net heating is primary plus Auger heat minus cooling, not a complete thermal balance.


The example `examples/rt_compare_pie_cooling.py` writes numerical JSON/CSV and PNG/EPS/PDF curves, with progress after each temperature batch. Preserve original evidence and external Athena++ simulation archives.

### Historical Athena++ normalization and EOS audit

Use pc, Myr, Msun, with rho unit 6.768109984e-23 g cm^-3, velocity unit 97779.222168 cm s^-1, pressure unit 6.470838545e-13 erg cm^-3. Temperature is T = mu m_p P/(k_B rho). Fixed CIE EOS: mu=0.61 and ne=rho/(1.16 m_p). NEI: reverse primitive scalar bound-electron ordering, normalize by element, sum charge contributions of the ten evolved elements; sum nuclei over all 30 abundance entries. Apply mu=1/[X_H(nuclei/H+ne/H)] and its input bounds. Distinguish fixed EOS electrons from ionic charge-balance electrons. GF2012 CIE interpolates a pre-summed aggregate; NEI interpolates each ionic coefficient on printed nodes and uses published elemental CIE columns for the 20 unevolved elements. Preserve both historical and actual printed-knot aggregate interpolations: historical uniform first log interval produces up to 43.81% local difference in active CIE cells. Reconstructed cooling coefficient maximum error is 7.127e-7; cooling power 6.448e-7; electron density 1.452e-7. Spherical shell volumes use exact radial faces, and wedge volumes use original input angles rather than rounded HDF5 angular coordinates. Full-sphere power is a symmetry extrapolation, not emitted spectral luminosity.

At the strict 1e4 K cooling cutoff, float32 outputs cannot resolve the exact active branch within relative 1e-6. Record this explicit uncertainty mask and verify active coefficients conditionally. No cutoff mismatches outside the band. Final NEI-only diagnostic cooling is 9.980112e42 erg/s; 99.98356% comes from cutoff-ambiguous cells. The original cooling update caps energy loss at 0.1 of available energy above the floor and can repair internal energy. Stored diagnostic cooling does not measure actual applied loss.

**Known historical RT source discrepancy:** `LocalPhotoheatingRateCgs()` applies `RTRadiationFieldFactor()*RTPhotoheatingScale()`, but the NEI branch of `ApplyPhotoheating()` omits both factors before the heating cap (0.01 of internal energy in the benchmark). Original run source and snapshots remain unmodified. At the final RT state the stored attenuated diagnostic integrates to 1.020008e42 erg/s, whereas the unattenuated source request evaluated on the same state is 4.226128e46 erg/s (41432.3 times greater). Neither is a measured applied source-step energy. Historical fixed stellar spectrum quadrature gives 9.233306e41 erg/s over 1–100000 eV and 3.881286e41 erg/s above 13.605693 eV, including endpoint extension above the original spectrum's 136.25 eV upper edge. The stored heating diagnostic is 1.1047 times the configured-band luminosity. These data do not qualify photon or energy conservation. Keep the RT model as a historical plasma/attenuation reference, not a self-consistent heating benchmark. An independently versioned Athena++ correction and rerun are needed before any coupled heating validation; do not overwrite historical evidence. Radial photon-conserving transport is a distinct numerical model.

Run the targeted audit with the separately preserved benchmark and runs directories (NumPy and h5py required). No expensive historical CHIANTI replay:

### Spherical HDF5 plasma-state reconstruction

The warm mask covers 10000–1e8 K inclusive; cold_range covers 100–10000 K excluding the upper endpoint; outside is its disjoint complement with warm. The cold_exact_node mask additionally requires exact agreement with the previously qualified cold diagnostic nodes (warm has precedence at 10000 K). Cold range membership does not authorize interpolation or extrapolation. Preserve the separate relative 1e-6 historical floor ambiguity band, even for adiabatic states; for historical cooling-enabled statistics only, exclude adiabatic states. No actual cold-node evaluation is performed here. Explicitly handle the floor ambiguity rather than silently substitute a temperature.

### Matched-state radial cooling and integrated powers

New APIs: `rt.radial_temperature_selection(snapshot, policy)`, `rt.integrate_radial_power(power, volume, evaluated)`, `rt.historical_radial_cooling(snapshot, historical, config)` and `rt.compare_superwind_cooling(snapshot, gf, historical, config, modern=None)`. The input is the accepted `SuperwindState`; `gf` is the original `GnatFerlandCooling`, `historical` is `superwind_audit.HistoricalCooling`, and optional `modern` is a tuple of the shared low-density warm `RobustChiantiCooling` prepared table, `RecombinationThermalLosses` provider, and `ChiantiContinuumLosses` provider. The example `examples/rt_compare_superwind_cooling.py` shows the complete workflow. No new equilibrium or RT solve is performed. Historical CIE retains the aggregate uniform-log interpolation, fixed historical electrons, all 30 elements and conditional active branch within the float32 floor uncertainty; the historical printed-knot counterfactual only changes that interpolation. Historical NEI already uses printed knots, priority ionic populations and 20 published CIE extras. Stored and reconstructed historical powers are retained on the full domain and on each selected subset; they are not actual applied source-step energies.

For the matched comparison, both prescriptions use the same ten-element ionic populations, abundance per H, and charge-consistent electron density. The GF2012 coefficient is $\Lambda_{\mathrm{GF}}=\sum_{Z,q} A_Z f_{Z,q}\Lambda_{Z,q}$; the partial modern coefficient includes CEL, DI, EA, RR, DR and electron-ion free-free only. Both volumetric powers are $\mathcal{C}=n_en_{\mathrm H}\Lambda$. Do not add GF2012 to the modern ledger. Published ten- and thirty-element CIE columns and the hybrid matched ten plus published extra-element GF2012 are contextual comparisons, not modern PIE contributions. Compare coefficient ratios even if the electron density vanishes; no division by a zero volumetric power. Do not infer CX thermal loss, complete heating or spectral luminosity. Preserve all previously qualified CEL omissions/partial networks, TR thermal-moment omissions, Mao and Sutherland masks.

Two explicit policies: `strict_warm` evaluates the supplied temperature in $10^4\le T\le10^8$ K, and `floor_boundary` also evaluates every floor-ambiguous state within relative $10^{-6}$ of $10^4$ K at exactly $10^4$ K, including ambiguous warm states. Only the evaluation temperature changes; the original hydro state is never mutated. No clipping of other temperatures, cold interpolation, or extrapolation. Unevaluated cell arrays are IEEE NaN, not physical zero. Integrate only evaluated contributions $L_k(<r_{i+1/2})=\sum_{j\le i,\,j\ \mathrm{evaluated}} \mathcal C_{k,j}V_j$, using exact full-sphere shell volumes. The cumulative sum can remain constant through a missing cell; it is only an evaluated-subset sum. Always report cell, volume and mass coverage. Zero of an empty sum does not imply physical zero. The adiabatic model may have hypothetical post-processed cooling while its stored cooling remains disabled. Do not interpret any integrated power as applied energy or emitted spectral luminosity. Historical RT heating and CIE interpolation caveats remain in force.

### Process-resolved losses and matched-population comparisons

Keep CEL, direct ionization, excitation-autoionization, radiative and dielectronic recombination and free-free losses separate. Recombination thermal moments must use the appropriate electron kinetic-energy convention; total recombination radiation is not equivalent to electron kinetic-energy loss. Compare CIE and PIE cooling at the same temperature, density, composition and populations. Report missing channels and excluded cells separately. Stationary reference and native/NumPy parity are numerical checks.

### Tabulated cooling, caching and runtime evaluation

```python
from chianti_tools import rt
nodes = rt.prepare_modern_cooling_nodes("/path/to/chianti")
print(nodes.coefficients.shape)
print(nodes.processes)
```

The warm reference uses ten elements, 112 stages, six cooling processes and 801 original log-temperature nodes (10^4–10^8 K); the guarded reference table has 809 nodes. It is a low-density model. Tables retain process masks, structural zeros and source fingerprints. Use `rt.interpolate_modern_cooling_table`, `rt.save_modern_cooling_cache`, `rt.load_modern_cooling_cache` and `rt.verify_modern_cooling_atomic_sources`. Loading verifies live atomic sources by default; offline inspection is not source verification. Do not extrapolate or replace unsupported channels with physical zero.

`rt.evaluate_modern_cooling_table` evaluates a supplied `rt.PlasmaState` in bounded chunks. NumPy is the default; the opt-in native backend uses C++17/OpenMP. Prepared native total-only evaluation retains all six interpolations. The native thermal interface advances temperature with fixed populations, density, supplied heating and heat capacity, rather than a coupled hydro/ionization solve.

### Matched-state radial cooling comparisons

The spherical superwind comparison reconstructs exact cell volumes from radial faces and preserves the input hydro and ionic state. Strict warm support and floor-boundary diagnostics remain separate. Integrate volumetric power only over valid cells and report excluded masks.

## 11. Spherical Radial Radiative Transfer

### Prescribed-opacity photon transport

Import `SphericalShellGrid` and `transport_photons` from `chianti_tools.rt.radial_transport`. Supply nonnegative absorption coefficients (cm^-1), increasing radial faces (cm) and incident grouped photon luminosities (photons/s). Results include face luminosities, shell absorption, optical depths and photon closure. Flux at zero radius is undefined. See `examples/rt_radial_prescribed_opacity.py`.

For exact radial faces $r_i,r_{i+1}$, let $\Delta r_i=r_{i+1}-r_i$ and

$$
V_i=\frac{4\pi}{3}\Delta r_i
(r_{i+1}^2+r_ir_{i+1}+r_i^2).
$$

For homogeneous group opacity $\kappa_{ig}$, conserve luminosity, not
diluted flux. The incoming photon luminosity $Q_{ig}^{\rm in}$,
outgoing luminosity and removed photons obey

$$
\begin{aligned}
\tau_{ig}&=\kappa_{ig}\Delta r_i,\\
Q_{ig}^{\rm out}&=Q_{ig}^{\rm in}e^{-\tau_{ig}},\\
A_{ig}&=Q_{ig}^{\rm in}[-\operatorname{expm1}(-\tau_{ig})],\\
\bar\Phi_{ig}&=\frac{Q_{ig}^{\rm in}\Delta r_i}{V_i}
\frac{-\operatorname{expm1}(-\tau_{ig})}{\tau_{ig}}.
\end{aligned}
$$

Here $\bar\Phi_{ig}$ is the exact shell-volume average of the direct
photon flux for piecewise-constant opacity, derived by integrating
$Q_{ig}^{\rm in}e^{-\kappa_{ig}(r-r_i)}/(4\pi r^2)$ over the shell.
The factor tends to one as $\tau_{ig}\to0$. It is not the flux
evaluated at the geometric shell center; even a transparent thick shell
has a different volume average. An inner face at zero is allowed
for a nonzero-volume shell, though the point flux there is undefined.
The subsequent input luminosity is the preceding outgoing luminosity,
and the same attenuation and volume average apply to the energy
moment with $L_g$ replacing $Q_g$. Empty groups stay zero.
No optical-depth clipping, renormalization or geometrical dilution as
absorption is necessary. Per group,
$Q_{0g}^{\rm in}=Q_{\rm esc,g}+\sum_i A_{ig}$; the energy balance is
analogous. These are shell-march conservation identities (TDR M12.6b).

### Cell-local ionic opacity

`PreparedIonicOpacity` in `chianti_tools.rt.radial_opacity` combines Verner cross sections, a fixed ion layout, energy grid and local populations. Choose `align_thresholds=True` before binning the incident SED. `PlasmaState` supplies ionic fractions, densities and abundances. NumPy or opt-in native opacity contraction feeds the conservative photon march. See `examples/rt_radial_ionic_opacity.py`.

### Species-resolved absorption and primary photoionization

`evaluate_primary_photoionization` in `chianti_tools.rt.radial_photoionization` partitions absorption by species opacity, returning integrated species rates, volumetric primary events and per-target rates from shell-average direct flux, including the transparent limit. Group-resolved absorption has an allocation cap. Zero population does not force a test-particle rate to zero. See `examples/rt_radial_primary_photoionization.py`.

For nonzero total opacity and a prescribed constant mixture within the
shell, the species event partition is

$$
A_{igs}=A_{ig}\frac{n_{is}\sigma_{sg}}{\kappa_{ig}},
\qquad \Gamma_{is}=\sum_g\sigma_{sg}\bar\Phi_{ig},
\qquad R_{is}=n_{is}\Gamma_{is}.
$$

$A_{igs}$ is an integrated shell rate (s$^{-1}$),
$\Gamma_{is}$ a test-particle frequency (s$^{-1}$), and
$R_{is}$ a volumetric reaction rate (cm$^{-3}$ s$^{-1}$).
For positive opacity the species sums recover $A_{ig}$.
For zero opacity there are no absorption events, but a test-particle
frequency for a species with zero population can remain nonzero.
This constant-mixture finite-volume identity is not a general rule for
apportioning power along an entire inhomogeneous AMR sight line
(TDR M12.6d).

### Frequency-group energy ledger and deposition

`PreparedRadialEnergy` in `chianti_tools.rt.radial_energy` propagates photon and energy moments independently, partitions absorbed power and uses actual energy moments for primary kinetic/binding energy. Primary, FS10 and detailed modes retain fluorescence, ionic potential, secondary channels, excitation and signed unresolved budgets separately. Ly-alpha is a subset of excitation. Unevaluated channels are not physical zero. Detailed modes require separately supplied atomic data. See `examples/rt_radial_energy.py`.

### Energy and radial-grid convergence

Use `chianti_tools.rt.radial_convergence` to compare threshold-aligned grids on common energy bands and nested spatial grids. Compare transmitted spectra, rates, mean photon energies and budgets. The prescribed-population reference used 0.5% energy and 0.1% radius targets with a significance floor and two finer passing grids. This is not a universal resolution guarantee.

### Native radial transport and coupled equilibrium

The opt-in C++17 radial ABI and `chianti_tools.rt.radial_native` parallelize energy groups with OpenMP; shells remain causal.

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
```

The `radial_coupled`, `radial_multielement`, `radial_branches`, `radial_thermal` and `radial_pie_native` modules provide scoped coupled radial ionization and thermal models. These are one-dimensional direct-radiation models, not 3D or diffuse transfer. `superwind_rt` supports archived spherical post-processing with prescribed populations and explicit illumination; it is not historical source-step evolution.

#### Causal shell-local ionization and thermal balance

For the hydrogen-only reference, with ionized fraction $x$, neutral
fraction $y=1-x$, collisional coefficient $C(T)$ and recombination
coefficient $\alpha(T)$, solve the shell-local stationary equation

$$
y\Gamma+n_{\rm H}Cxy-n_{\rm H}\alpha x^2=0,
\quad
\Gamma=\sum_g\sigma_g\bar\Phi_g,
\quad
\tau_g=n_{\rm H}y\sigma_g\Delta r .
$$

The rate depends on the shell's own neutral fraction through its
opacity. Solve with the incident luminosity fixed, then propagate
the converged outgoing moments to the next shell. This avoids replacing
the implicit shell balance with an optically-thin center estimate.
The solver uses the smaller ionic fraction as a root coordinate to
preserve small positive values; vacuum is masked. The multi-element
model couples the full charge network and charge neutrality before
advancing. The following manufactured front checks the numerical
solution, not atomic-model validity.

```{figure} ../generated/rt_reference/m12_7a-hydrogen_front.png
:width: 90%

M12.7a original workstation hydrogen-front fixture (Technical Development Record). Numerical shell balance and photon transport are coupled; the supplied coefficients are numerical fixtures, not independent atomic data.
```

In the separately scoped M12.7d isochoric thermal-root model, each
trial temperature requires updated ionization and radiation. The
partial balance is

$$
\mathcal H_{\rm dep}+\mathcal H_{\rm Comp}
=\mathcal C_{\rm CEL}+\mathcal C_{\rm DI}+\mathcal C_{\rm EA}
+\mathcal C_{\rm RR}+\mathcal C_{\rm DR}+\mathcal C_{\rm ff}
+\mathcal C_{\rm Comp}.
$$

Net Compton exchange is split into heating and cooling as appropriate;
all powers are volumetric. The final re-march must satisfy
$|H-C|/(H+C)\le10^{-6}$ where $H+C>0$. This partial process
ledger must not be supplemented by a second total cooling curve
containing the same terms. Root selection is explicit, not proof of
dynamical stability or completeness of roots. Hydro-temperature mode
does not replace the supplied hydro temperatures. The current
M12.10.8 superwind application remains a scoped prescribed-temperature
reference rather than a radiation-hydrodynamics or thermal-front solve.

## 12. Optically Thin Hybrid PIE+CIE Simulation Post-processing

The BlackHoleWeather workflow is a fixed-temperature research pilot combining an unattenuated central AGN field, conservative uniform coarse-grid warm PIE, native hot CIE and separate residual H/He diagnostics. No attenuated 3D PIE or hydrodynamics is solved.

| Task | Module under `chianti_tools.rt` |
|---|---|
| Snapshot preparation and conservative coarsening | `bhw_prepare`, `bhw_coarsen` |
| Optically thin illumination | `bhw_illumination`, `bhw_illumination_portable` |
| Coarse-grid populations and emission | `bhw_uniform_population`, `bhw_pie_emission`, `bhw_pie_maps` |
| Native hot CIE and hybrid assembly | `bhw_hot_cie`, `bhw_hybrid_emission`, `bhw_hybrid_refresh` |
| Selected lines and differential free-free | `bhw_synthetic_spectrum`, `bhw_differential_spectrum` |
| Velocity profiles, cubes and moments | `bhw_velocity_profiles`, `bhw_ppv` |
| Grid-aligned volumes and full-depth windows | `bhw_spatial_selection` |
| Ideal Gaussian spatial and spectral responses | `bhw_observations` |

The reference used a 64^3 coarse grid, 259,244 solved warm PIE rows and 2,900 excluded rows; 304,575 native hot CIE cells are separate. The 105,334-cell residual H/He inventory is diagnostic, not a complete hot solution. Selected 33 lines and three Cartesian sight lines retain Newtonian and finite-window limits. Strict contributions, conditional ceilings and residual diagnostics must remain separate. Unsupported channels remain unavailable, not physical zero. Differential electron-ion free-free is not a complete continuum. Selections are coarse-grid aligned, projected windows full-depth, and ideal Gaussian PSF/LSF are not telescope calibrations. No full absorption, shielding, self-consistent 3D transfer, complete spectrum or production activation is claimed.

Private checkpoint files and original workstation campaigns are not shipped. The restored supplementary atomic-data inventory is included in this maintainer candidate with its original bytes and source-specific terms; review redistribution rights before public release. Explicit provider APIs and existing validity policies remain unchanged.

## 13. Validation and Benchmarks

Long benchmark interpretation is kept in `docs/validation_report.md`.  The user
guide only lists how to run each optional example.

### 13.1 ChiantiPy benchmark

Requires ChiantiPy and a full uncleaned CHIANTI tree:

```bash
export XUVTOP=/path/to/full/CHIANTI_11.0.2_database
python examples/benchmark_chiantipy.py
```

### 13.2 PyNeb benchmark

The PyNeb benchmark compares selected ionic quantities and emissivity-style outputs against PyNeb using the configured atomic data. It is useful for checking conventions and for identifying differences caused by using different collision strengths or transition probabilities.

```bash
export XUVTOP=/path/to/CHIANTI_database
python examples/benchmark_pyneb.py
```

### 13.3 pyEQUIB benchmark

The pyEQUIB benchmark is intended for AtomNeb-style validation. Point the example at the pyEQUIB AtomNeb data directory so that the comparison uses the same external files expected by that package.

```bash
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
```

### 13.4 AtomDB/APEC benchmark

The AtomDB/APEC benchmark is optional and requires a local AtomDB/PyAtomDB installation. It compares CHIANTI line-only X-ray coefficients with APEC/CIE line-list or band-integrated products without making AtomDB a core dependency.

```bash
export ATOMDB=/path/to/atomdb
python examples/benchmark_atomdb.py
```

### 13.5 XSTAR wavelength benchmark

The XSTAR benchmark uses bundled CSV line lists to check wavelength and transition identification for selected O VII and O VIII lines. It is not an absolute emissivity benchmark because the XSTAR output used here is model-context dependent rather than a local coefficient table.

```bash
python examples/benchmark_xstar.py
```

### 13.6 Cloudy line-ratio benchmark

The Cloudy benchmark compares robust line ratios, such as [O III] ratios and H alpha/H beta, against bundled Cloudy output tables. Differences should be interpreted in the context of Cloudy's model physics and the CHIANTI version embedded in the Cloudy run.

```bash
python examples/benchmark_cloudy.py
```

### 13.7 Validation caveats: atomic-data differences

External packages use different atomic databases and physical assumptions.
Benchmarks validate line-ratio scale, wavelength matching, unit conventions, and
bookkeeping; exact equality is not always expected.

## 14. Observational Line Tables

The first observation-table workflow supports real CDS/VizieR emission-line lists such as `table4.dat` from Danehkar (2021, ApJS, 257, 58).  The reader keeps the original observational information, but it also adds analysis-friendly fields such as CHIANTI-style ion names, compact line labels, line classifications, and blend flags.  The output is a lightweight `LineTable`, which behaves like a list of dictionaries and therefore does not require pandas.

### 14.1 Reading a CDS/VizieR line table

Use `read_line_table(..., format="cds")` for the pipe-delimited `table4.dat` file.  The parser normalizes columns such as `F(lambda)`, `I(lambda)`, wavelength, ion label, multiplet, lower/upper terms, and statistical weights.

```python
import chianti_tools as ct

tab = ct.read_line_table("table4.dat", format="cds", readme="ReadMe")
print(len(tab))
print(tab.object_names[:5])
```

Each row contains original columns and derived columns.  For example, `[O III] 5006.84` is converted into `ion="o_iii"`, `line_label="O3_5007A"`, and `line_kind="CEL"`.  Hydrogen rows such as `H 4` are treated as H I lines and become labels such as `H1_4861A`.

### 14.2 Selecting one object

Large CDS tables often contain many nebulae or several apertures for the same nebula.  Use `select_object(...)` to work on one object before computing ratios or abundances.

```python
pb6 = ct.select_object(tab, name="PB 6")
# or
pb6 = ct.select_object(tab, png="PNG278.8+04.9")
```

The selected table remains a `LineTable`, so it can be passed directly to the line-intensity and line-ratio helpers.

### 14.3 Compact line labels

Compact labels make observational tables easier to connect to existing CHIANTI-style calculations.  The label parser is intentionally simple and covers common optical and infrared line notation.

```python
ct.parse_line_label("O3_5007A")
ct.parse_line_label("Ne3_15.5um")
ct.make_line_label("[N II]", 6583.50)
ct.make_line_label("H 4", 4861.33)
```

The parser returns the element, ion stage, CHIANTI-style ion name, wavelength, and unit.  The generated labels are useful when extracting intensities or writing compact ratio expressions.

### 14.4 Line intensities and ratios from tables

The helper `get_line_intensity(...)` extracts one line from a selected object using either a compact label or an ion plus wavelength.  By default it uses the dereddened intensity column and ignores rows marked as blended-only entries.

```python
I5007 = ct.get_line_intensity(pb6, "O3_5007A")
I4363 = ct.get_line_intensity(pb6, ion="o_iii", wavelength=4363)
```

Line ratios can then be computed directly from the table.  Wavelength-only expressions require an `ion=` argument, while compact label expressions already encode the ion.

```python
ratio_o3 = ct.calc_line_ratio_from_table(
    pb6,
    ion="o_iii",
    wave_ratio="4363/(5007+4959)",
    value_col="intensity_dered",
)

ratio_o3_label = ct.calc_line_ratio_from_table(
    pb6,
    ratio="O3_4363A/(O3_5007A+O3_4959A)",
)
```

The resulting ratios can be passed to the existing diagnostic functions, for example `ct.calc_temperature(...)` or `ct.calc_density(...)`.  This keeps the first observation-table implementation lightweight while connecting it to the mature CEL solver and diagnostic API.

### 14.5 Blend handling

The CDS table marks blended rows with `*`.  The reader records these rows with `is_blend=True` and stores `blend_parent_index` when the blend belongs to the previous measured line.  This prevents blank blended components from being accidentally treated as independent measurements.

```python
for row in pb6:
    if row["is_blend"]:
        print(row["line_label"], "is blended with row", row["blend_parent_index"])
```

Future abundance-table helpers can use these blend flags to combine or skip blended features consistently.

## 15. Examples

### 15.1 Basic examples

These examples cover data setup, root discovery, direct CHIANTI readers, AtomNeb-compatible collision data, and simple wavelength discovery. They are good first checks after installing the package or changing the local CHIANTI data path.

```bash
python examples/download_data.py
python examples/roots_and_available_data.py
python examples/read_o3.py
python examples/atomneb_compatible_omij.py
python examples/cel_wavelengths.py
```

### 15.2 Diagnostic and abundance examples

These scripts demonstrate the common CEL analysis path: compute line diagnostics, use named diagnostic definitions, and convert observed line intensities into ionic abundances. They are the closest examples to a small PyNeb-style nebular-analysis workflow.

```bash
python examples/diagnostics_o3.py
python examples/equib_like_diagnostics.py
python examples/temperature_density_abundance_examples.py
python examples/builtin_diagnostics.py
python examples/diagnostic_monte_carlo.py
python examples/benchmark_diagnostic_monte_carlo.py
python examples/benchmark_cross_temden_monte_carlo.py
```

### 15.3 Recombination-line examples

The recombination examples show the H I, He I, He II, and heavy-element RL APIs, including vectorized calls and generic dispatchers. They are also useful for checking that `rc_data` has been installed and discovered correctly.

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

### 15.4 Extinction examples

These examples combine reddening corrections with abundance post-processing. Use them as templates for dereddening observed line intensities before computing ionic and elemental abundances.  `extinction_law_values.py` prints numerical `f(lambda)` and `X(lambda)` tables at common nebular wavelengths for quick validation and comparison.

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
```

For the IC 4997 iterative Balmer-extinction benchmark, the first command uses
uncorrected `Te([N II])`, while the second command applies the Liu et al.
auroral recombination correction to [N II] 5755 using fixed ORL inputs. To
reproduce the Danehkar & Parthasarathy (2022) low-ionization-zone solution with
`Ne([O II])` close to `3.0e4 cm^-3`, use CHIANTI 7.1.4-style [O II] atomic data.
Later CHIANTI versions can give different [O II] diagnostic curves and may not
reproduce the published [O II] intersection.

### 15.5 Plotting examples

The plotting examples require the optional plotting dependency.  They are useful for visually checking common diagnostics and for comparing extinction-law shapes.

```

The final `c(Hbeta)` confidence interval uses the Balmer flux percentage-error
column. For the IC 4997 reader this is `flux_obs_err_percent`; if the printed
uncertainty is `-0.00000 +0.00000`, check that `--balmer-err-col` points to a
nonzero error column.
bash
python examples/diagnostic_grid_plot.py
python examples/ic4997_cross_diagnostic_plot.py tablea1.dat --c-hbeta 0.65
python examples/extinction_law_plot.py
```

`diagnostic_grid_plot.py` builds diagnostic grids and produces contour plots for common line ratios. `ic4997_cross_diagnostic_plot.py` defaults to a fast [N II]--[Cl III] grid-contour overlay; the [O II] version is useful for CHIANTI-7 validation but is not used as a bundled documentation image because later CHIANTI versions can move the [O II] curve. `extinction_law_plot.py` plots selected available extinction laws in the form `X(lambda) = A(lambda) / E(B-V)` using `ext.redlaw_x(...)`.

### 15.6 Benchmark examples

Benchmark examples are optional QA scripts for users who have the corresponding external packages or data installed. They are not required for normal `chianti-tools` calculations, but they help validate units, wavelength matching, and expected atomic-data differences.

```bash
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
python examples/benchmark_atomdb.py
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

## 16. API Reference Summary

### 16.1 chianti_tools top-level CEL API

The top-level namespace exposes the user-facing CEL reader, solver, diagnostic, wavelength-matching, and grid helpers. Very low-level parser and container utilities are intentionally kept internal or module-scoped so the public namespace remains focused on analysis workflows.

```text
read_elj, read_aij, read_omij
calc_populations, calc_crit_density, calc_emissivity
calc_temperature, calc_density, calc_abundance, print_ionic
get_wavelengths, get_energies, match_wavelength, match_wave_ratio
list_diagnostics, get_diagnostic, list_lines, get_line
calc_cross_temden, calc_emissivity_grid, calc_ratio_grid
```

### 16.2 chianti_tools.rc

The `rc` module contains recombination-data readers, emissivity and abundance calculators, and wavelength/energy discovery utilities for supported recombination ions. Most user scripts should call these high-level functions rather than reading the raw rc tables directly.

```text
H I, He I, He II, and heavy-element recombination emissivities and abundances;
RL wavelength and energy helpers; generic calc_emiss_rl/calc_abund_rl dispatchers.
```

Common wavelength/energy helper names include `get_h_i_wavelengths`, `available_h_i_wavelengths`, `get_h_i_energies`, `available_h_i_energies`, `get_he_i_wavelengths`, `available_he_i_wavelengths`, `get_he_i_energies`, `available_he_i_energies`, `get_he_ii_wavelengths`, `available_he_ii_wavelengths`, `get_he_ii_energies`, `available_he_ii_energies`, `get_rl_wavelengths`, `available_rl_wavelengths`, `get_rl_energies`, and `available_rl_energies`. The `available_*` forms are aliases of the corresponding `get_*` forms.

### 16.3 chianti_tools.obs

The `obs` module contains lightweight observational emission-line-table helpers.  They are designed to read real CDS/VizieR line lists, normalize columns, parse line labels, select objects, and compute line ratios before calling the existing diagnostic and abundance functions.

```text
LineTable, read_line_table, read_cds_line_table, select_object
parse_line_label, make_line_label, classify_line
get_line_intensity, calc_line_ratio_from_table
```

### 16.4 chianti_tools.ext

The `ext` module groups reddening laws, `c(Hbeta)` estimators, and dereddening helpers. The API distinguishes relative H beta-normalized intensities from absolute observed fluxes because the correction formula differs by a factor of `1 + f(lambda)`.

```text
Extinction laws, c(Hβ) from Balmer decrement, c(Hβ) from radio/Hβ, and
relative/absolute dereddening helpers.
```

`ext.c_hbeta_from_radio(...)` is an alias for `ext.c_hbeta_from_radio_hbeta(...)`. `ext.deredden_intensity(...)` is an alias-style convenience wrapper around `ext.apply_extinction_correction(...)`, whose `relative=True` mode is for Hβ-normalized line intensities and whose `relative=False` mode is for absolute observed fluxes. Use `ext.list_ext_laws()` to list the supported public extinction-law names. `GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, and `LMC` are the public laws; duplicate `IRAF_*` aliases are intentionally omitted from the public API. The public `SMC` and `LMC` curves are the smooth chianti-tools SMC/LMC-style curves, not the jagged pyEQUIB/IRAF tabulated SMC/LMC variants.

### 16.5 chianti_tools.icf

The `icf` module performs classical PN ionization-correction post-processing after ionic abundances have been measured. It returns structured result objects so scripts can report both the corrected abundance and the selected ICF branch.

```text
Classical PN ICF helpers, total elemental abundances, abundance ratios, and ADFs.
```

### 16.6 chianti_tools.xray

The `xray` module provides lightweight utilities for line-window selection, band integration, CHIANTI line coefficients, optional AtomDB/APEC comparisons, and volume-emissivity scaling. These helpers are designed for post-processing and validation rather than replacing a full X-ray plasma-code backend.

```text
X-ray wavelength/energy conversion, line-window masks, band parsing, band sums,
binned-spectrum integration, CHIANTI and AtomDB/APEC volume-emissivity scaling,
transition matching, and coronal direct-excitation fallback helpers.
```

## Frequency-dependent RT: physical and numerical methods

This chapter describes the v0.6.10 direct radiative-transfer implementation
and its associated qualified reference solvers. It distinguishes numerical
fixtures, fixed-state transfer, and the scoped integrated applications.
Hydrodynamic temperature is prescribed in the production applications;
neither a thermal root nor time-dependent hydrodynamic evolution is implied.

### Radiation field, source spectrum and units

Use CGS internally; energies may be in eV, wavelengths in Angstroms, and
velocities in km/s when the interface explicitly declares those units.
Let $L_E$ be source luminosity per eV, $u_{\rm eV}$ the conversion from eV
to erg, and $E_g$ the group boundaries. The independently integrated source
moments are

$$
Q_g=\int_{E_g}^{E_{g+1}}\frac{L_E}{u_{\rm eV}E}\,dE,
\qquad L_g=\int_{E_g}^{E_{g+1}}L_E\,dE.
$$

$Q_g$ is photons/s, $L_g$ is erg/s. The PG1211+143 SED is supplied as
`examples/sed/pg1211_spectrum.dat`; the BHW benchmark uses
$L_{\rm ion}=1.567\times10^{45}$ erg/s. Normalize the specified ionizing
band, not an unrelated bolometric integral. The accepted BHW spectral
refinement spans 13.6--13600 eV. Superwind uses the supplied stellar SED
and benchmark input configuration. The radial/source-to-center fields are

$$
\Phi_g(\boldsymbol{x})=\frac{Q_g e^{-\tau_g(\boldsymbol{x})}}{4\pi r^2},
\qquad F_g(\boldsymbol{x})=\frac{L_g e^{-\tau_g(\boldsymbol{x})}}{4\pi r^2}.
$$

These are group-integrated photon and energy fluxes, not frequency
densities or mean intensity. The source exclusion/inner radius must be
specified; the point-source expression is singular at $r=0$.
For an isotropic point source the conventional ionization diagnostics are
$U=\sum_g\Phi_g/(cn_{\rm H})$ and
$\xi=4\pi\sum_g F_g/n_{\rm H}$ over their stated ionizing band.
These are diagnostic scalars, not substitutes for group-resolved rates.
Attenuated $U$ and $\xi$ need not retain a fixed conversion when the SED changes.

### Geometry, mass and transport columns

Native dyadic Cartesian AMR leaves have width $\Delta x_\ell$ at level
$\ell$, and at maximum level $L$ an exhaustive disjoint leaf partition
satisfies $\sum_i8^{L-\ell_i}=N_xN_yN_z8^L$. Morton ancestor and duplicate
checks reject overlap; equality alone cannot detect compensating overlap
and holes. The geometry maps integer indices to physical faces. Native,
uniform and adaptive emission meshes share a conservative overlap budget.
For overlap volume $V_{ij}$ from source cell $i$ to target $j$,

$$
V_j=\sum_i V_{ij},\quad M_j=\sum_i\rho_i V_{ij},\quad
\boldsymbol p_j=\sum_i\rho_i\boldsymbol v_i V_{ij},\quad
T_j=\frac{\sum_i\rho_i T_i V_{ij}}{M_j}.
$$

Phase-specific extensive moments are kept where required; mass-weighted
temperature does not conserve nonlinear emissivity. Geometry and emission
accuracy are separate. The source-to-observer ray is
$\boldsymbol x=\boldsymbol o+s\hat{\boldsymbol n}$; sorted material chords
have $\Delta s_i=s_{i,\rm exit}-s_{i,\rm enter}>0$. Half-open faces provide
deterministic ownership; zero-length intersections are discarded. The native
dyadic cache and BVH traversal avoid constructing a dense finest-resolution
radiation field. Exact columns are valid for the piecewise-constant leaf state:

$$
N_{Z,q}=\sum_i n_{\rm H,i} A_Z f_{i,Z,q}\Delta s_i,\qquad
\tau_g=\sum_{Z,q}N_{Z,q}\sigma_{Z,q,g}.
$$

Vacuum, outside-domain length, material with unknown support, and known
material are distinct. Missing material is not assumed transparent.

### Frequency-dependent bound-free opacity

For elemental abundance $A_Z=n_Z/n_{\rm H}$ and charge stage $q=0,\ldots,Z$,

$$
n_{Z,q}=n_{\rm H}A_Z f_{Z,q},\quad
\sum_q f_{Z,q}=1,\quad
n_e=n_{\rm H}\sum_Z A_Z\sum_q q f_{Z,q}.
$$

Hydrogen number density follows the adopted composition, not an arbitrary
fixed mean particle mass. Verner (1995/1996) subshell cross sections and
restored data provide the supported ground-state bound-free opacity

$$
\kappa_{g}^{\rm bf}=\sum_{Z,q}n_{Z,q}\sigma_{Z,q,g},\qquad
\tau_g=\sum_i\kappa_{g,i}^{\rm bf}\Delta s_i.
$$

Ten priority elements H, He, C, N, O, Ne, Mg, Si, S and Fe contribute
112 charge stages; bare nuclei have zero BF cross section by physics.
The group opacity uses the geometric midpoint; it is not a group-averaged
cross section. SED integration and group transmission are separate numerical
operations. The exact grouped direct beam identity is

$$
Q_{g,\rm out}=Q_{g,\rm in}e^{-\tau_g},\qquad
Q_{g,\rm removed}=Q_{g,\rm in}[-\operatorname{expm1}(-\tau_g)].
$$

The corresponding identity holds independently for energy $L_g$.
Optical depths are additive by element, but species-specific absorbed
energy cannot be inferred from optical depth fractions without a consistent
deposition model. Removal from a pencil beam is not automatically heating.
A single isotropic-equivalent ray is not the total 3D luminosity.

#### Optically thin and optically thick direct transfer

For prescribed emissivity $j_\nu$ per unit solid angle and extinction coefficient $\kappa_\nu$ in cm$^{-1}$, the time-independent direct transfer equation is

$$
\frac{dI_\nu}{ds}=j_\nu-\kappa_\nu I_\nu,\qquad
\tau_\nu(s)=\int_0^s\kappa_\nu(s')\,ds'.
$$

The continuous formal solution (no scattering source unless explicitly supplied) is

$$
I_\nu(s)=I_\nu(0)e^{-\tau_\nu(s)}
+\int_0^s j_\nu(s') e^{-[\tau_\nu(s)-\tau_\nu(s')]}\,ds'.
$$

Define $t_i=\kappa_{\nu,i}\Delta s_i$ and $\varphi(t)=(1-e^{-t})/t$, with $\varphi(0)=1$. For a homogeneous leaf:

$$
I_{i+1}=I_i e^{-t_i}+j_i\Delta s_i\varphi(t_i)
=I_i e^{-t_i}+S_i(1-e^{-t_i}),\quad S_i=j_i/\kappa_i.
$$

The source-function form requires nonzero opacity. As $t_i\to0$, $I_{i+1}\to I_i+j_i\Delta s_i$; as $t_i\gg1$ at fixed nonzero source function, the incident beam is suppressed and $I_{i+1}\to S_i$. Numerically use $-\operatorname{expm1}(-t_i)$ and the series $\varphi(t)=1-t/2+t^2/6-\cdots$ to avoid cancellation. The ray ledger separately records intrinsic production $P_i=j_i\Delta s_i$, absorption of entering radiation $A_i^{\rm in}=I_i(1-e^{-t_i})$, and absorption of locally produced emission $A_i^{\rm loc}=P_i[1-\varphi(t_i)]$:

$$
I_0+\sum_iP_i=I_{\rm out}+\sum_i(A_i^{\rm in}+A_i^{\rm loc}).
$$

Unsupported opacity or emission is propagated as incomplete, rather than set to zero. These exact piecewise-constant solutions were the starting point for optically thick fixtures, not evidence of an optically thick native-scale plasma solution.

For an isotropic central source with luminosity density $L_\nu$, a directly illuminated cell at radius $r$ has

$$
F_\nu^{\rm thin} = \frac{L_\nu}{4\pi r^2},\qquad
F_\nu^{\rm direct}=\frac{L_\nu}{4\pi r^2}e^{-\tau_\nu}.
$$

With abundance $A_Z=n_Z/n_{\rm H}$ and ionic fraction $f_{Z,q}$, the bound-free column and optical depth are

$$
N_{Z,q}=\sum_i\Delta s_i n_{{\rm H},i}A_Zf_{Z,q,i},
\qquad \tau_\nu^{\rm bf}=\sum_{Z,q}N_{Z,q}\sigma_{Z,q}(\nu).
$$

The **general direct extinction** also admits bound-bound opacity: $\tau_\nu=\int(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})ds$. The center-ray population feedback implemented here uses BF opacity; moving BB extinction is not yet fed into those population iterations. Geometric dilution must not be confused with true absorption.

### Local CIE/PIE and coupled shielding

The local ionization rate per ion from a shell is
$\Gamma_{Z,q,s}=\sum_g\Phi_g\sigma_{Z,q,s,g}$.
An adjacent-channel illustration uses upward rates
$R_q^+=n_e C_q(T)+\Gamma_q$ and downward
$R_q^-=n_e\alpha_q(T)$, with electron-impact ionization coefficient $C_q$
and total supported recombination coefficient $\alpha_q$ (cm3/s).
The balance equation is

$$
0=f_{q-1}R^+_{q-1}+f_{q+1}R^-_{q+1}
-f_q(R_q^++R_q^-).
$$

At endpoints omit nonexistent links. In full prepared branch kernels,
Auger channels can change charge by more than one; the actual solver sums
all supported incoming and outgoing rates:

$$
0=\sum_{p\ne q} f_p R_{p\to q}
 - f_q\sum_{p\ne q}R_{q\to p}.
$$

CIE sets external photoionization to zero. PIE includes direct attenuated
radiation, electron-impact ionization, recombination and qualified branch
channels; it is not a simple switch that removes collisions. Earlier
optional CX and FS10 secondary feedback are separately supported by
prepared providers. The integrated M12.10.4/8 ten-element branch-only
feedback does not include CX, secondary feedback or temperature updates.
Photoelectron energy above a subshell threshold is a primary kinetic
power budget; the optional FS10 heat/excitation/secondary partition is
not a proof of full absorption/deposition balance.

At fixed hydro $T$ and density, iterate from the old fractions:
compute exact rays and columns, attenuate both moments, solve local
equilibrium with charge-neutral $n_e$, damp the update, then recompute the
radiation from the updated state. Convergence requires small fractional
updates and an independently normalized reaction residual on the final
state, not merely a stable luminosity. The checkpoint stores input
identity, next iterate and convergence history. Replicated state and
rank-local ray work are not yet a fully distributed native spatial domain.

#### Continuous photoionization and nonlinear convergence

For a supported subshell with threshold $\nu_{Z,q,s}$, the continuum photoionization rate is

$$
\Gamma_{Z,q,s}=\int_{\nu_{Z,q,s}}^{\infty}
\frac{F_\nu\sigma_{Z,q,s}(\nu)}{h\nu}\,d\nu
\simeq\sum_g \Phi_g\sigma_{Z,q,s,g},
\quad \Phi_g=\frac{Q_g e^{-\tau_g}}{4\pi r^2}.
$$

For the supported rate network, write the net fractional event rate and independent stationarity diagnostic as

$$
B_{Z,q}=\sum_{p\ne q}f_{Z,p}R_{p\to q}
-f_{Z,q}\sum_{p\ne q}R_{q\to p},\qquad
a_Z=\sum_p f_{Z,p}\sum_{q\ne p}R_{p\to q},
$$
$$
r=\max_Z\frac{\sum_q|B_{Z,q}|}{a_Z}.
$$

Zero activity has zero residual in the implementation, but is not evidence of unique physically supported populations. The combined CIE/PIE network retains electron-impact processes in illuminated gas. CIE is recovered when the external photoionizing contributions vanish. The application phase partition, not a general solution of simultaneous PIE/CIE at every native cell, is documented separately.

At iterate $k$, the packed fractions $f^{(k)}$ determine ionic columns, opacity and attenuated radiation; solve the local equilibrium under that field for candidate $f^*$. Apply $f^{(k+1)}=(1-\omega)f^{(k)}+\omega f^*$ ($0<\omega\leq1$, default 0.6 in the general solver). Monitor

$$
d_k=\max_{i,Z,q}\frac{|f^*_{i,Z,q}-f^{(k)}_{i,Z,q}|}
{\max(f^*_{i,Z,q},f^{(k)}_{i,Z,q},10^{-14})}.
$$

Return the current consistent state only when both $d_k$ and the reaction residual of the current state meet tolerance. MPI distributes ray and equilibrium ownership with collective maxima and population exchange; packed fractions and geometry remain replicated. Checkpoints bind the input signature, next iterate and history. Per-ray photon/energy closure and angular escape quadrature are not a global cell-volume deposition budget. The M12.9.3 serial/MPI restart and cross-owner shielding gates establish this bounded fixed-temperature direct iteration.

### Independent spatial and spectral refinement

Emission uses density, temperature, phase and emissivity information to
select an adaptive partition. Shielding remains independent; its
optical-depth indicator estimates photon-weighted local absorption, with
child-density contrast, while its ionization-front indicator measures
neighboring ionic-stage fraction jumps. Default indicator thresholds
0.02 and 0.05 and a leaf budget are engineering controls, not rigorous
error bounds. After real splits, recompute coupled child states; do not
treat inherited parent fractions as final. A no-split result is reported.

The frequency grid preserves ionization thresholds and relevant switches.
Requested groups 64, 128, 256, 512, 1024 produced 486, 550, 678, 934, 1446
actual BHW groups. Adaptive frequency refinement evaluates coarse versus
two half-bin contributions for transmission, removal, rates and primary
electron energy over pilot rays, inserts significant SED knots, and bisects
high-error intervals subject to a budget. Compare grids over the union of
edges; normalize rate errors by each channel budget and report zero channels
separately. Weak absorption can hide sizable relative absorption error
in a source-normalized transmitted spectrum. Converged spectral quadrature
does not imply converged spatial or angular quadrature.

#### Refinement scores and primary energy quadrature

Uniform meshes have $N^3$ leaves ($N=32,64,128$). Adaptive refinement starts with $32^3$ leaves, with each non-overlapping octant split adding seven. A leaf budget limits the selection even when maximum allowed resolution is 128. For a parent with eight potential children $a$ and nonempty phase $p$, define
$S_\rho=\max_p[\max_a\ln\rho_{ap}-\min_a\ln\rho_{ap}]$ and analogously $S_T$ for temperature; absent phases are omitted. Phase variation is $S_f=\sum_p(\max_a f_{ap}^{V}-\min_a f_{ap}^{V})$ where $f_{ap}^{V}=V_{ap}/\sum_p V_{ap}$. The optional emissivity indicator comes from actual frozen equal-volume voxel powers of selected lines, not the newly calculated emission:

$$
S_\epsilon=\max_{\ell,\langle i,j\rangle}
\frac{|P_{\ell i}-P_{\ell j}|}{\max(P_{\ell i},P_{\ell j})},
\qquad S=w_\rho S_\rho+w_T S_T+w_fS_f+w_\epsilon S_\epsilon.
$$

Two zero reference powers contribute zero; maximum neighbor contrast is restricted to coarse levels or inherited by finer levels. Budgeted splits respect the source mask and conservative extensive moment redistribution. The reference-line choices include [O III] 5007, S XV z and Fe XXVI Ly$\alpha_1$. The fixed observer grid and identical shielding isolate changes of emission resolution. The shared central excluded region differs from v0.6.9, so historical comparisons must be separate.

Emission and shielding meshes have separate refinement budgets. The shield supports uniform 8, 16, 32 and adaptive 8/16/32(/64) configurations. Let $\ell_i$ be the largest width of parent $i$ and $d_i\ge1$ the optional child-density enhancement factor. The photon-weighted absorbed fraction and ionic-front jump are

$$
O_i=\frac{\sum_g Q_g[1-\exp(-\kappa_{ig}\ell_i d_i)]}{\sum_gQ_g},
\qquad F_i=\max_{j\in\mathrm{face}(i),Z,q}|f_{i,Z,q}-f_{j,Z,q}|.
$$

The priority is $S_i=\max(O_i/\eta_\tau,F_i/\eta_f)$ with default thresholds $\eta_\tau=0.02$, $\eta_f=0.05$. Scores are dimensionless engineering triggers, not theoretical error estimates. The density factor predicts unresolved opacity using the parent ionic composition, not a converged child state. For an actual split, recompute local coupled populations and rebuild/reuse appropriate ray geometry; checkpoint the refinement stage. In contrast to M12.10.1 inherited shield-center depths, the actual source-to-target emission ray gives

$$
\tau_g(\mathbf x_{\rm em})=\sum_j \Delta s_j(\mathbf x_{\rm em})\kappa_{jg},
\qquad \Phi_g(\mathbf x_{\rm em})=
\frac{Q_g}{4\pi|\mathbf x_{\rm em}-\mathbf o|^2}e^{-\tau_g(\mathbf x_{\rm em})}.
$$

To express the primary excess-energy quadrature, let $E_{g,\mathrm{lo}}$ be the lower edge and $E_s$ the subshell threshold (eV), and let $\sigma_{s,g}$ vanish below threshold. The grouped photoelectron kinetic energy times cross section uses the two-moment expression

$$
K_{s,g}=Q'_g\sigma_{s,g}u_{\rm eV}(E_{g,\rm lo}-E_s)
+\sigma_{s,g}\max[L'_g-Q'_g u_{\rm eV}E_{g,\rm lo},0].
$$

The first term is evaluated for the supported above-threshold part; the precomputed primary-excess kernel sums the shell contributions. Divide by $4\pi r^2$ for local primary energy rate per ion, multiply by ionic number density for volumetric power. This is primary available kinetic energy, not necessarily gas heating; FS10/CX/thermal feedback are separate. Group conservation by construction does not establish accurate rate or spectral quadrature.

For every pilot ray and supported channel $c$ (transmitted/removed photons and energy, ionization and primary kinetic energy), evaluate coarse contribution $a_{c,g}$ and the sum of its two subgroups $b_{c,g}$. The score is

$$
\eta_g=\max_c\frac{|a_{c,g}-b_{c,g}|}
{\max(\sum_h|a_{c,h}|,\sum_h|b_{c,h}|)}.
$$

Both-zero channels contribute zero. A zero-column control is included. Insert SED knots, bisect high-score intervals within budget and compare final spectra on a common union of edges. Refinement seeks to bound accumulated channel errors; no assertion of a rigorous a posteriori global error bound. Large relative changes of tiny removed power may coexist with excellent transmitted-field agreement.

### Moving bound-bound opacity and line transfer

For a supplied transition with oscillator strength $f_{lu}$, level
degeneracies $g_l,g_u$ and populations $n_l,n_u$, stimulated emission
reduces the net absorber to $n_l-(g_l/g_u)n_u$. Inversions are rejected.
With direction from source to observer,

$$
\nu_c=\nu_0(1+\boldsymbol v\cdot\hat{\boldsymbol n}/c),\quad
b^2=2k_BT/m+b_{\rm turb}^2,\quad
\Delta\nu_D=\nu_0 b/c.
$$

$b$ is the Gaussian 1/e velocity width; it is $\sqrt{2}$ times the
one-dimensional Gaussian RMS. For radiative damping rate $\Gamma_d$,

$$
x=(\nu-\nu_c)/\Delta\nu_D,\quad a=\Gamma_d/(4\pi\Delta\nu_D),
\qquad
\phi_\nu=\frac{\operatorname{Re}w(x+ia)}{\sqrt{\pi}\Delta\nu_D}.
$$

The normalized Voigt function $w$ is the Faddeeva function and

$$
\kappa_\nu^{\rm bb}=\frac{\pi e^2}{m_ec}f_{lu}
 (n_l-n_u g_l/g_u)\phi_\nu.
$$

Natural damping is obtained from pinned WGFA downward radiative rates
of both levels; pressure broadening is not calculated. Supported level
densities must be explicit, or ground-state occupation declared. Actual
transition identities and oscillator strengths are pinned; a single
strongest component is not an unresolved doublet. The accepted moving
bound-bound direct solver uses first-order Doppler shifts with
$|v|,b\leq0.01c$, BF opacity in the lab frame, and threshold/core/wing
spectral refinement. No relativistic transport or resonant redistribution
is implied.

For continuum-relative direct absorption, $I/I_c=\exp(-\tau_{\rm bb})$
with $\tau_{\rm bb}$ summed over overlapping line components. The finite
window equivalent width is

$$
W_E=\sum_g (1-e^{-\tau_{{\rm bb},g}})\Delta E_g,\qquad
W_\lambda=\sum_g(1-e^{-\tau_{{\rm bb},g}})\Delta\lambda_g.
$$

Use actual nonuniform bin widths and converge core, wings and window.
Saturated absorption is not proportional to column density.

### Emission, emergent spectra, PV diagrams and moments

Angle-integrated emissivity $\epsilon_g$ is energy per volume per time
per group; isotropic $j_g=\epsilon_g/(4\pi)$. In a homogeneous segment,

$$
I_{g,\rm out}=I_{g,\rm in}e^{-\tau_g}
 + \frac{\epsilon_g\Delta s}{4\pi}\frac{1-e^{-\tau_g}}{\tau_g}.
$$

Here $\tau_g=(\kappa_g^{\rm bf}+\kappa_g^{\rm bb})\Delta s$ for
the formal solver. Use expm1 and the analytic zero-opacity limit;
the thick constant-source limit is $j_g/\kappa_g$. The integrated BHW
33-line projections specifically use line-center BF observer attenuation;
selected direct absorption spectra separately include BB extinction.
Do not combine the direct central beam and extended stellar/plasma source
as though both were the same boundary intensity.

For a line, intrinsic power is $L=\sum_i\epsilon_i V_i$.
The escaped directional power per solid angle is integrated over projected
pixel area; $L_{\rm iso}=4\pi\,dL/d\Omega$ is isotropic-equivalent, not
actual angle-integrated escaping power. At distance $D$, flux is
$(dL/d\Omega)/D^2$. Thermal profiles are deposited in velocity bins with
power weights. With luminosity weights $w_i$ and recession velocity $v_i$,

$$
M_0=\sum_i w_i,\quad M_1=\frac{\sum_i w_i v_i}{M_0},\quad
\sigma_v^2=\frac{\sum_i w_i[(v_i-M_1)^2+k_BT_i/m]}{M_0}.
$$

The BHW compact products retain analytic moments, tails and unprofiled
power, rather than truncating a moment calculation at a display limit.
PV diagrams integrate along a transverse slit and divide by actual
retained-position and velocity bin widths. The generic finite-window
observer cube uses bin-center moments instead. Geometric coverage equals
known eligible volume divided by geometric volume; it cannot establish
all atomic coefficients are qualified. Separate unsupported, unavailable,
approximate and calculated-zero contributions; do not fill gray masks
with zero just to obtain a smooth map.

#### Definitions of the spectroscopic moments and PV normalization

For the kinematic maps define $I(v)$ as intensity density per LOS velocity, or pixel directional power density when using the corresponding archived power convention. The conventional spectroscopic moments are

$$
M_0=\int I(v)\,dv,\qquad
M_1=\frac{\int vI(v)\,dv}{M_0},\qquad
M_2=\left[\frac{\int(v-M_1)^2I(v)\,dv}{M_0}\right]^{1/2}.
$$

$M_0$ is integrated line intensity (or pixel power); $M_1$ is the emission-weighted recession velocity and $M_2$ the standard deviation, not variance or hydrodynamic momentum. For ray direction toward the observer, $v_i=-\mathbf{v}_i\cdot\hat{\mathbf{n}}$, with thermal RMS $s_i=\sqrt{k_BT_i/m_{\rm ion}}$ expressed in the same velocity units. With pixel weights $w_i$ already including attenuation and footprint overlap, the exact Gaussian-bin contribution in $[v_k,v_{k+1}]$ is

$$
P_k=\sum_i \frac{w_i}{2}\left[
\operatorname{erf}\left(\frac{v_{k+1}-v_i}{\sqrt{2}s_i}\right)
-\operatorname{erf}\left(\frac{v_k-v_i}{\sqrt{2}s_i}\right)\right].
$$

The zero-width limit is a bulk histogram. Store four additive sums:
$L=\sum w_i$, $B=\sum w_iv_i$, $C=\sum w_iv_i^2$, $D=\sum w_is_i^2$.
The complete profiled moments follow without channel-center error:

$$
M_0=L,\quad M_1=B/L,\quad
\sigma_{\rm bulk}^2=C/L-(B/L)^2,\quad
\sigma_{\rm th}^2=D/L,\quad M_2=\sqrt{\sigma_{\rm bulk}^2+\sigma_{\rm th}^2}.
$$

For empty pixels the velocity moments are undefined. If $P_{abk}$ is integrated pixel/bin power, a PV diagram retaining coordinate $a$ and integrating a slit over coordinate $b$ uses

$$
\mathrm{PV}_{ak}=\frac{\sum_{b\in\mathrm{slit}}P_{abk}}
{\Delta x_a\Delta v_k},\qquad
p_k=\sum_{a,b}P_{abk}.
$$

For the BHW products, the displayed velocity range does not truncate analytic moments; tails and power from cells not meeting the declared profiling limit (both bulk speed norm and thermal RMS must be below $0.05c$) are separately recorded:
$L_{\rm emergent}=\sum_k p_k+P_{\rm low}+P_{\rm high}+P_{\rm unprofiled}$.
The unprofiled contribution is in total emergent intensity but not in the analytic moments. For the generic M12.9.4 finite-window cube, the code instead computes moments using bin-center velocities and strictly propagates unknown channels. For global binned comparisons assuming uniform in-bin density, use $v_{k,c}^2+(\Delta v_k)^2/12$ for the second raw bin moment, rather than equating binned estimates to the archived analytic pixel moments. These distinctions explain the different qualification products.

### Interpreting accepted BlackHoleWeather products

The frozen v0.6.9 M12.9.7 reference used the 20,447,232-cell native BHW
snapshot, but conserved phase-specific moments onto the bounded emission
mesh. Define cold $T<10^4$ K, warm $10^4\leq T\leq10^8$ K, hot
$T>10^8$ K. For each phase $p$ use

$$
T_p=\frac{\sum_{i\in p}m_iT_i}{\sum_{i\in p}m_i},\qquad
\boldsymbol v_p=\frac{\sum_{i\in p}m_i\boldsymbol v_i}{\sum_{i\in p}m_i}.
$$

These are phase boundaries governing the calculation pathway, **not
temperature coverage restrictions** imposed on the output. Warm PIE uses
the prepared branch rates; cold/hot CIE use the extended rate policy and
explicit coefficient recoveries. The historical reference started from
$32^3$ adaptive leaves; each octant split adds seven leaves, so 14,043
splits give $32768+7\times14043=131069$ leaves.

For observer attenuation of a homogeneous emitting interval, the
dimensionless escaping fraction used in the Technical Development Record is

$$
a=e^{-\tau_{\rm fore}}\frac{1-e^{-\tau_{\rm cell}}}{\tau_{\rm cell}},
\qquad a\rightarrow e^{-\tau_{\rm fore}}\quad
(\tau_{\rm cell}\rightarrow0).
$$

In the newer independently refined shielding, integrate the corresponding
piecewise formal contribution across each intersected shielding interval.
This preserves order and avoids assuming one shielding center represents
the entire emitter. For a Gaussian thermal profile with centroid $v_i$
and one-dimensional width $\sigma_i=\sqrt{k_BT_i/m}$, the fraction in
nonuniform velocity bin $[v_k,v_{k+1}]$ is

$$
p_{ik}=\frac{1}{2}\left[
\operatorname{erf}\left(\frac{v_{k+1}-v_i}{\sqrt{2}\sigma_i}\right)
-\operatorname{erf}\left(\frac{v_k-v_i}{\sqrt{2}\sigma_i}\right)\right].
$$

The workstation recession sign is minus the velocity component toward
the observer. Retain out-of-window tails and separately unprofiled power
(above 0.05c in the accepted BHW reference), with closure

$$
L_{\rm emergent}=\sum_k L_k+L_{\rm tails}+L_{\rm unprofiled}.
$$

Compare all 33 intrinsic luminosities with
$\Delta_L=100(L_A/L_U-1)$ percent and normalized profiles using total
variation $\mathrm{TV}=\tfrac12\sum_k|p_{A,k}-p_{U,k}|$.
This compares power distributions; a global profile agreement does not
prove pixelwise map or moment agreement. The following original
workstation figures are reproduced from the M12.9.7 Technical Development
Record with their original rendering and labels.

```{figure} ../generated/rt_reference/m1297-uniform-SXV_z.png
:width: 90%

S XV z, Uniform64 (v0.6.9): intrinsic slices, emergent projections and known geometric coverage. Former jet-core unavailable regions are evaluated by the extended rate/line policy, not erased by plotting.
```

```{figure} ../generated/rt_reference/m1297-adaptive-SXV_z.png
:width: 90%

S XV z, Adaptive32/64 (v0.6.9): archived same-source reference. Intrinsic luminosity shift -0.0081%, approximate recovery power fraction 2.14e-10, normalized profile TV 0.5582%. Qualitative morphology is not independent pixelwise parity.
```

```{figure} ../generated/rt_reference/m1297-uniform-FeXXVI_Lyalpha1_kinematics.png
:width: 90%

Fe XXVI Ly-alpha1, Uniform64 (v0.6.9): archived PV and velocity moments. Velocity scales and masks are those of the workstation products.
```

```{figure} ../generated/rt_reference/m1297-adaptive-FeXXVI_Lyalpha1_kinematics.png
:width: 90%

Fe XXVI Ly-alpha1, Adaptive32/64 (v0.6.9): intrinsic luminosity shift -0.0044%, approximate recovery power fraction 1.8464%, normalized profile TV 0.0018%. Approximate recovery power is not total approximate population contribution.
```

The common v0.6.9 shield used 512 leaves and 486 groups; both geometries
had 99.996948% known geometric coverage and the 99 directional profile
budgets closed to 2.88e-15. This reference is distinct from the v0.6.10
integrated calculation with 4096 shielding leaves, 934 actual groups and
99.9755859% known geometry. The latter U64/A64/A128 wall times are
205.50/159.98/185.17 s. Its A128 O III and Fe XXVI sensitivity remains
unresolved; neither set of figures establishes spatial convergence.
The hydro outputs and full pixel arrays are available from the author
rather than shipped in the public repository.

### Radial RT1D, scattering and radiative force

In spherical radial transfer, march photon and energy luminosities
through ordered shells with the same exponential attenuation. Flux
at radius $r$ is the surviving luminosity divided by $4\pi r^2$.
For constant opacity within spherical shell $i$, with exact volume $V_i$
and radial width $\Delta r_i$, use the finite-volume mean field

$$
\bar\Phi_{ig}=\frac{Q_{ig}^{\rm in}\Delta r_i}{V_i}
\frac{-\operatorname{expm1}(-\tau_{ig})}{\tau_{ig}},\qquad
\tau_{ig}=\kappa_{ig}\Delta r_i.
$$

Use the analytic transparent limit and conserve face luminosities
independently for photon and energy moments. This shell-volume average,
not a center flux, drives the local radial rates. Section 11 of the
user guide derives the species partition and the causal hydrogen shell
balance from this expression, including the historical M12.7a fixture.
The full thermal-root reference is separately scoped.

The superwind reference evaluates H/He/O coupled fixed-T PIE and archives
ten-element fixed populations separately, compares to an independent
RT1D march on identical inputs, and reports radial profiles. Native inner
prefixes of 32/64/128 shells have different outer radii; a common-domain
convergence experiment would be different.

The separately qualified static plane-parallel elastic solver distinguishes
true absorption $\alpha_a$, electron scattering $\alpha_e$ and resonant
scattering $\alpha_r$. For discrete angular ordinates $\mu_j$ and
Gauss--Legendre weights $w_j$ summing to two, its source is

$$
\mu_j\partial_z I_{j,g}=-(\alpha_a+\alpha_e+\alpha_r)I_{j,g}
+\epsilon_g/(4\pi)
+\frac{\alpha_e}{2}\sum_k w_k P^e_{jk}\bar I_{k,g}
+\frac{\alpha_r}{2}\sum_k w_k P^r_{jk}\bar I_{k,g}.
$$

Isotropic and unpolarized dipole phase functions are normalized to
$\sum_j w_jP_{jk}/2=1$ with zero axial first moment. Ordered formal sweeps
and ordinary source iteration use exact segment mean intensities.
Scattering is elastic within an observer group; different AMR columns
are not coupled. There is no full 3D diffuse transport.

For the direct beam, the first-interaction force density assigned to
mechanism $p$ in a segment is

$$
\boldsymbol f_p=\frac{F_{\rm in}(1-e^{-\tau})}{c\Delta s}
\frac{\alpha_p}{\sum_p\alpha_p}\hat{\boldsymbol n}.
$$

This has units dyn/cm3. Divide by physical mass density to obtain
acceleration. Scattered-out energy is not gas heating, and the beam-only
force must not be added to the full slab force for the same photons.
Neither of these scoped reference solvers models frequency redistribution
or hydrodynamic back-reaction.

#### Radiation angular moments and local conservation

The separate plane-parallel, static reference solver evolves prescribed extinction, not the M12.9.7 production BHW ionic state. In continuous angle notation,

$$
\hat{\mathbf n}\cdot\nabla I_\nu=
- (\alpha_a+\alpha_e+\alpha_r)I_\nu+j_\nu
+\sum_{p=e,r}\alpha_p\int_{4\pi}p_p(\Omega,\Omega')I_\nu(\Omega')d\Omega' .
$$

Here $\int p_p(\Omega,\Omega')d\Omega=1$. For unpolarized isotropic or dipole scattering the outgoing first angular moment vanishes. The discrete slab uses ordinates $\mu_j$ and Gauss--Legendre weights $w_j$ with $\sum_jw_j=2$; define phase matrices $P^p_{jk}$ with $\sum_jw_jP^p_{jk}/2=1$. The implementation uses $P_{jk}=1$ for isotropic scattering and $P_{jk}=\tfrac34[1+\mu_j^2\mu_k^2+\tfrac12(1-\mu_j^2)(1-\mu_k^2)]$ for azimuth-averaged unpolarized dipole scattering. The scattering source and cell-averaged intensity on each slant ray of length $d_j=\Delta z/|\mu_j|$ are
 
$$
q_j=j_0+\sum_{p=e,r}\frac{\alpha_p}{2}\sum_k w_k P^p_{jk}\bar I_k,
\qquad
\bar I_j=I_{j,\rm in}\varphi(t_j)+q_j d_j\beta(t_j),
$$
$$
t_j=\alpha_{\rm tot}d_j,\qquad
\beta(t)=\frac{1-\varphi(t)}{t},\quad\beta(0)=1/2.
$$

Source iteration repeats the ordered formal sweeps until the relative source change passes tolerance. In the slab (per group), the radiation moments are distinct from the line kinematic moments:
 
$$
J_g=\frac12\sum_j w_j\bar I_{j,g},\quad
F_g=2\pi\sum_j w_j\mu_j\bar I_{j,g},\quad
P_g=\frac{2\pi}{c}\sum_j w_j\mu_j^2 I_{j,g}^{\rm face}.
$$

In this zero-first-moment angular model the force per volume is $\mathbf f_p=\alpha_p F_g\hat{\mathbf n}/c$ for each process, summed over the groups (or integrated over frequency for spectral densities). True absorbed power density is $4\pi\alpha_a J_g$. With isotropic intrinsic power density $\epsilon_g$, the local energy and momentum tests are

$$
F_{g,L}-F_{g,R}+(\epsilon_g-4\pi\alpha_a J_g)\Delta z=0,
\qquad P_{g,L}-P_{g,R}-\Delta z\sum_p f_{p,g}=0.
$$

### Hot-plasma rate support and relativistic diagnostics

A finite Maxwellian coefficient or a numerically closed charge chain
is not proof of valid atomic physics at the jet temperature.
The dimensionless electron temperature is
$\theta=k_{\rm B}T_e/(m_ec^2)$; $m_ec^2\simeq511$ keV. At
$10^8$, $10^9$, $10^{10}$ K, $\theta\simeq0.01686$, 0.16864,
1.68637 respectively. The historical M12.4f nonrelativistic investigation
guard was a scoped policy, not a universal validity interval.

The separately qualified finite-window M12.8k.1d.5e.3c.4 diagnostic uses
the Maxwell--Jüttner distribution for kinetic coordinate
$x=E/(k_{\rm B}T_e)$, $\gamma=1+\theta x$, and
$p_*=\sqrt{\gamma^2-1}$:

$$
f(x)=\frac{\gamma p_*e^{-x}}{e^{1/\theta}K_2(1/\theta)},
\qquad v(x)=\frac{cp_*}{\gamma},\qquad
\langle\sigma v\rangle=\int \sigma(E)v(x)f(x)\,dx .
$$

$K_2$ is the modified Bessel function of the second kind. A finite
integration must respect both the cross-section energy range and chosen
thermal window. This relativistic velocity weighting is not itself a
relativistic atomic-structure cross section or a total RR/DR or
ionization coefficient. The partial model and finite energy diagnostics
in the Technical Development Record do not qualify extrapolated total
relativistic rates or self-consistent pair equilibrium. Strict
unsupported and explicitly recovered/approximate contributions remain
separate; original hydro temperatures are never silently replaced.
The M12.10.6 approximate integration uses its own frozen ledger and
support policy, not blanket Maxwell--Jüttner activation.

#### Targeted recovery equations

The finite-cascade X-ray coefficient recovery samples actual-temperature classical models at nodes, retaining separate coefficient and charge-population provenance. Between positive finite endpoint coefficients $K_0,K_1$ and temperatures $T_0,T_1$, use

$$
w=\frac{\ln(T/T_0)}{\ln(T_1/T_0)},\quad K(T)=\exp[(1-w)\ln K_0+w\ln K_1].
$$

An independent sample $K_m$ at $T_m=\sqrt{T_0T_1}$ must satisfy
$|\sqrt{K_0K_1}/K_m-1|\le0.02$ (default gate). No interpolation bridges a failed midpoint or invalid end; this qualifies a numerical interpolant of the chosen classical model, not new atomic physics.

For the high-temperature mixed Fe stationary adjacent chain, $f_{q+1}/f_q=C_q(T)/\alpha_{q+1}(T)$ with no external photoionization. In the declared interval $10^9<T\le10^{10}$ K use 17 restored analytical links and nine positive finite frozen endpoint pairs; if any required endpoint is missing, retain original whole-element fallback. The numerically stable normalization is

$$
u_0=0,\quad u_q=\sum_{p=0}^{q-1}\ln(C_p/\alpha_{p+1}),\quad
f_q=\frac{e^{u_q}}{\sum_p e^{u_p}}.
$$

Charge normalization and adjacent flux balance are audited, but the remaining frozen links and classical X-ray rates stay approximate. Total RR or DR coefficients are not line-specific Ly$\alpha$ cascade coefficients; neither incomplete relativistic kernels nor unsupported level-resolved recombination are silently promoted.

For N II and S II below the supported collision-strength domain, keep endpoint effective collision strength $\Upsilon_{lu}(T_{\min})$ but use actual kinetic $T$:

$$
q_{lu}=\frac{8.629\times10^{-6}\Upsilon_{lu}}{g_l\sqrt T}
e^{-\Delta E_{lu}/(k_BT)},\qquad
q_{ul}=\frac{8.629\times10^{-6}\Upsilon_{lu}}{g_u\sqrt T}.
$$

Solve the level stationarity equations with collisional upward/downward rates and spontaneous downward $A_{ul}$; normalized level fractions $p_u$ give $\epsilon_{ul}=n_{Z,q}p_u A_{ul}h\nu_{ul}$. Cold ionic populations are not recalculated by this coefficient correction. The cold path was a fixture success but exercised zero volume in the BHW recovery run. Known, approximate, unsupported and invalid statuses remain independent of geometric coverage. Preserve the no-overlap luminosity ledger, identical shielding and reference geometry, and exact atomic identities for absorption and emission transitions.

### Native execution, validation and remaining limitations

The consolidated C++17/OpenMP library handles fused columns/rates,
dyadic rays, formal transfer, local residuals, interpolation and angular
sweeps. Python coordinates input provenance, MPI cyclic ownership,
geometry, maps and checkpoint/restart. Optimize by conserving ray geometry,
sparse opacity, bounded batches, and single-thread BLAS; MPI/OpenMP
matched workload and restart parity are not maximum full-application
speed or a complete production distributed tree. See Appendix A for
native module responsibilities.

Validate independently: volume/mass/momentum, path lengths and columns,
photon/energy moment closure, ionic normalization and charge neutrality,
local stationary residual, spectral refinement/EW, spatial maps and
profile marginals, angular quadrature, MPI/OpenMP parity and input hashes.
Global production-scale spatial and angular convergence are not established.
The frozen M12.10.1 and M12.10.2 NOT_MET gates remain. M12.10.8 uses
934 groups, 4096 shared shield leaves, U64/A64/A128 emission; O III and Fe
XXVI remain sensitive to resolution. Si XIV/S XVI interpolation,
endpoint and mixed Fe recovery are explicitly approximate, and cold
forbidden-line recovery was exercised only by fixtures. No arbitrary
temperature cutoff is a substitute for explicit atomic-rate support.
The production roadmap next targets rank-local self-consistent fixed-T
PIE/CIE and native-scale resources; diffuse/reprocessed radiation and
resonant redistribution remain later developments.

For running the two applications, see the integrated RT guide and
`examples/run_bhw_rt.py` / `examples/run_superwind_rt.py`.


## Integrated frequency-dependent RT applications

The M12.10.8 workflow is the qualified **scoped** reference for post-processing
BlackHoleWeather (BHW) and Athena++ superwind outputs. It preserves hydrodynamic
temperature and does not evolve the snapshot. The ten-element bound-free
opacity is

$$
\kappa_\nu^{\rm bf}=\sum_{Z,q} n_{Z,q}\sigma_{Z,q}(\nu).
$$

Direct transfer with supported bound-bound extinction solves
$dI_\nu/ds=j_\nu-(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})I_\nu$.
For constant coefficients on a segment, $I_{\rm out}=I_{\rm in}e^{-\tau}
+S_\nu(1-e^{-\tau})$, with $\tau=\kappa_\nu\Delta s$ and
$S_\nu=j_\nu/\kappa_\nu$ (the zero-opacity limit is
$I_{\rm in}+j_\nu\Delta s$).
The application uses direct-beam attenuation, not diffuse radiation transport.

### Prerequisites

Run from the **maintainer/reference source checkout**, not an installed wheel.
The strict benchmark drivers also require the compact frozen-reference receipts,
which are maintained separately from the public sdist; contact the author for them. Supply CHIANTI 11.0.2,
restored atomic data, MPI/mpi4py, NumPy, SciPy, h5py and Matplotlib. The
simulation snapshots and generated reference arrays are **not distributed**
with the package or GitHub repository; contact the author to obtain the
benchmark inputs and provenance information. The PG1211 SED is in
`examples/sed/pg1211_spectrum.dat`. Do not substitute a different snapshot
and call it an exact replay.

Build the consolidated C++17 native library:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
```

### BlackHoleWeather: adaptive shielding and full-33 emission

The driver requires BHW prepared scientific inputs (from
`examples/bhw_uniform64/build_inputs.py`), frozen M12.10.1 Uniform64 and
Adaptive128 emission-reference directories, and the M12.10.4 ten-element
bound-free run. These are generated outputs, not bundled files. See
`docs/M12.10.8-workstation.md` and the earlier AMR milestone guides for
the staged procedure. Use the same inputs and shielding for every emission
mesh. A64 is the economical default; A128 is a sensitivity diagnostic.
No Uniform128 or full native emission run is required.

Python example (replace all external paths with the supplied data locations):

```python
from pathlib import Path
import subprocess
import sys

root = Path.cwd()
data = Path("/path/to/benchmark")
subprocess.run([
    sys.executable, "examples/run_bhw_rt.py",
    "--snapshot", str(data / "snapshot_high_turb_02080.rhdf"),
    "--inputs", str(data / "bhw-uniform64-full33-inputs"),
    "--uniform-reference", str(data / "m12_10_1-u64"),
    "--emission-reference", str(data / "m12_10_1-a128"),
    "--bound-free-run", str(data / "m12_10_4-ten-element"),
    "--chianti-root", str(root / "chianti"),
    "--atomic-root", str(root / "atomic"),
    "--library", str(root / "src/chianti_tools/cpp/libctrt.so"),
    "--ranks", "8", "--geometries", "a64", "u64", "a128",
    "--out-dir", str(root / "bhw-rt-new"),
], check=True)
```

The wrapper runs shared independently refined shielding (default at most
4096 leaves, levels 8/16/32), then the three requested emission products, and
one direct continuum/selected Voigt absorption run. Request only `a64` for
a smaller production comparison. Use fresh output paths. The direct render
driver also supports optional `--save-ppv`; compact PV, velocity moments,
profiles and maps are default. The 33-line emergent projections use
line-center bound-free attenuation, not self-consistent resonant
line radiative transfer. The separate direct spectra cover selected
O VII, O VIII and Fe XXVI transitions.

### Superwind: radial RT and emission

The qualified superwind driver accepts only the two explicitly pinned
snapshot pairs (`workstation` or `archive`). The workstation pair is
distinct from the uploaded archive pair; confirm both hashes and all
ancillary inputs before choosing. The run validates identities itself.

```python
from pathlib import Path
import subprocess
import sys

root = Path.cwd()
bench = Path("/path/to/superwind-1d-benchmark")
run = bench / "runs/production/nei_pie_rt"
subprocess.run([
    sys.executable, "examples/run_superwind_rt.py",
    "--pair", "workstation",
    "--prim", str(run / "superwind.prim.00020.athdf"),
    "--uov", str(run / "superwind.uov.00020.athdf"),
    "--input", str(bench / "inputs/nei_pie_rt.in"),
    "--abundance", str(bench / "atomic/abundances.dat"),
    "--sed", str(bench / "atomic/pie_rates/fixed_pie_sed_slice.spectrum1"),
    "--chianti-root", str(root / "chianti"),
    "--atomic-root", str(root / "atomic"),
    "--library", str(root / "src/chianti_tools/cpp/libctrt.so"),
    "--groups", "512", "--out-dir", str(root / "superwind-rt-new"),
], check=True)
```

The 32/64/128 runs are native inner-shell prefixes, not fixed-domain
resampling. They provide radial ionization, attenuation and emission
profiles, H/He/O fixed-temperature coupled PIE, archived ten-element
fixed-state opacity and matched RT1D parity. The archived NEI state is not
a requirement that equilibrium match time-dependent NEI.

### Scientific limits

The accepted BHW A64 and U64 luminosities agree to 0.511% in the shared-shield
comparison, but A128 [O III] luminosities are strongly resolution sensitive
(260--277 times U64), and Fe XXVI changes by about 21%. Full spatial
convergence is not established. Geometric coverage is not atomic support:
endpoint continuation, mixed Fe charge rates and other approximate
contributions remain explicitly tracked. Cold forbidden-line improvements
were fixture-qualified, not exercised in the BHW recovery dataset.
The prescribed source and direct-beam, fixed-temperature coupled shielding
are not a complete native-scale self-consistent PIE/CIE solution.
Diffuse radiation, full angular convergence, resonant scattering and
frequency redistribution are not qualified for these integrated applications.


## Reproducible ionization and radiative transfer workflows

The v0.6.15 scientific baseline is a **post-processing** toolkit. Choose a model
and report its support separately from numerical convergence. All examples
below keep hydrodynamic density, temperature, and velocity fixed unless an
explicit local thermal equilibrium pathway is selected.

### Governing equations and units

For element $Z$, charge $q$ and abundance $A_Z=n_Z/n_H$, use ionic number
fractions $f_{Zq}$ (not mass fractions). Populations and electron density obey

$$
\sum_{q=0}^{Z}f_{Zq}=1,\qquad
n_e=n_H\sum_Z A_Z\sum_{q=0}^{Z}q f_{Zq}.
$$

At fixed temperature, stationary populations obey a rate network

$$
0=\sum_{p\ne q} f_{Zp}R_{p\to q}-f_{Zq}\sum_{p\ne q}R_{q\to p}.
$$

Adjacent ionization rates are $n_e C_q+\Gamma_q$ and recombination rates
$n_e\alpha_q$. CIE uses zero external photoionization; PIE includes a specified
radiation field and may also include collisional processes. The explicit
branch-aware network supports selected multielectron jumps and supplied
charge exchange/secondary terms. Do not count a multielectron jump as a
second absorbed photon. Prescribed NEI instead reads snapshot fractions;
it does **not** integrate this time-dependent network.

| Quantity | CGS unit |
|---|---|
| Temperature, density | K, cm$^{-3}$ |
| Collisional / recombination coefficients | cm$^3$ s$^{-1}$ |
| Ionization frequency | s$^{-1}$ |
| Length, cross section, opacity | cm, cm$^2$, cm$^{-1}$ |
| Photon rate, energy luminosity | photons s$^{-1}$, erg s$^{-1}$ |
| Volumetric heating / cooling, emissivity integrated over angles | erg cm$^{-3}$ s$^{-1}$ |
| Frequency, velocity | Hz, cm s$^{-1}$ |

The local photoionization frequency for cross section $\sigma_q$ and
angle-integrated photon field is

$$
\Gamma_q=\int_{\nu_q}^{\infty}\frac{4\pi J_\nu}{h\nu}\sigma_q(\nu)\,d\nu.
$$

Here $J_\nu$ is angle-averaged energy intensity, per steradian. Direct
radial photon luminosity $Q_g$ in group $g$ follows

$$
Q_{g,i+1}=Q_{g,i}\exp(-\tau_{g,i}),\qquad
\tau_{g,i}=\kappa_{g,i}\Delta r_i.
$$

For a spherical surface at positive radius, the direct flux is
$Q_g/(4\pi r^2)$; shell absorption is the luminosity difference, divided
by the shell volume for a volumetric rate. Per-group incident equals
escaped plus absorbed in the direct-only case. Carry the energy moment
separately: photon closure does not prove energy closure or atomic accuracy.

For a ray segment with constant coefficients, the formal intensity solution is

$$
I_{\rm out}=I_{\rm in}e^{-\tau}+j\,\Delta s\frac{1-e^{-\tau}}{\tau}.
$$

The zero-opacity limit is $I_{\rm in}+j\Delta s$. Here $j$ is an emission
coefficient in intensity units per cm, not automatically the angle-integrated
volume emissivity. Geometry, spectral and support masks are part of the result.
Thermal balance, when requested and within its supplied rate domain, solves
$\mathcal H-\mathcal C=0$ locally. This does not advance hydro or guarantee
a stable or unique equilibrium.

### Small runnable examples

From a source checkout with NumPy and Matplotlib installed:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
python examples/scoped_rt_workflows.py --library "$LIB" --out-dir example-scoped
```

The script uses a manufactured hydrogen-only rate network and fixed
opacities, not a CHIANTI atomic-data validation or a hydrodynamic input.
It exercises the actual APIs: `IonLayout`, `solve_equilibrium` (CIE and
PIE), `PlasmaState` (prescribed NEI), `SphericalShellGrid` and
`transport_photons` (1D radial direct), and `LeafMesh`, `LeafIndex`,
`trace_ray`, `CellField`, `formal_transfer` (a direct ray in 3D).
It checks analytic stationary H fractions, charge, attenuation and budgets,
then writes JSON and EPS/PDF/PNG. No external atomic files are required.
For a database CIE example, see `examples/cie_ion_fraction.py`; obtain
CHIANTI data first and use the version appropriate to the comparison.

```{figure} ../generated/m12153-scoped-example.png
:width: 100%
:alt: Manufactured CIE PIE NEI fractions and radial and Cartesian direct attenuation.

Illustrative supplied-rate hydrogen fractions, radial photon transmission and
a Cartesian direct ray with two opacity groups. NEI is prescribed, not evolved.
```

### Simulation acquisition and production workflows

**BlackHoleWeather (BHW).** Obtain the original, authorized RHDF output
`high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf` from the
simulation owner/maintainer. No public download location is established
here. Do not replace it with an unrelated snapshot or redistribute it.
The expected SHA-256 is
`ba35219f3352d3ecfa1ca2b365a385f102a4110d21c9c79ccdb206a56dffda0a`.
Use the bundled shape `examples/sed/pg1211_spectrum.dat` with the
documented 1–1000 Ryd luminosity normalization, the original mixture, and
CHIANTI 11.0.2 for the historical reference. Follow
`examples/bhw_uniform64/README.md` and `reference_inputs.json` in that
directory for exact files, checksums, frozen full-33 lines, installation
and preflight. For example, inspect inputs before starting any computation:

```bash
export SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
export SED="$PWD/examples/sed/pg1211_spectrum.dat"
sha256sum "$SNAP" "$SED"
```

Retain known/approximate/unsupported emission and nuclear-source masks;
do not silently set missing support to zero. Reuse existing hydro and
authenticated stage files. Larger jobs require a fresh resource forecast
and prior authorization for many-hour runs. No full native snapshot RT
completion is implied by the 4096-leaf targeted pilot.

**Superwind.** Acquire the matched Athena++ PRIM/UOV outputs, original
Athena++ input, abundance table and stellar SED from the benchmark
maintainer. Use a single directory, e.g. `../superwind-1d-benchmark`.
For the accepted M12.14.2 case, the expected files and identity checks are:

```bash
export WORKSTATION="$PWD/../superwind-1d-benchmark"
D=runs/production/nei_pie_rt
sha256sum "$WORKSTATION/$D/superwind.prim.00020.athdf" \
  "$WORKSTATION/$D/superwind.uov.00020.athdf" \
  "$WORKSTATION/inputs/nei_pie_rt.in" \
  "$WORKSTATION/atomic/abundances.dat" \
  "$WORKSTATION/atomic/pie_rates/fixed_pie_sed_slice.spectrum1"
```

The accepted primary pair is identified by content, not directory name:
PRIM `9cdebc0ed2d92058a602c68165351e9f389b9f8920f373f56ffd9aa3b466c501`
and UOV `f36ed3a5b3596d0137e70a818a5b3eb6fcab3522f993da5a7343b3f256c112f0`.
The expected configuration, abundance and SED hashes are in
`chianti_tools.rt.application_integration.COMMON_INPUTS`.
The other known pair is distinct; never mix outputs. The second-pair
comparison is deferred. The matched reference used 128 shells over
1–16.5625 pc, ten-element prescribed NEI and H/He/O equilibrium comparisons
at fixed hydro temperature. No NEI evolution was performed.
Use the documented reader `chianti_tools.rt.superwind_state.read_superwind_state`
and explicit prescribed state or direct radial workflows. The private
M12.14.2 qualification is historical evidence, not a required example run.

### Display labels and observer products

Use `chianti_tools.synth.line_labels.format_line_label(identifier)` for
registered line display names and `format_line_text(text)` for labels in
plots or legends. Unknown IDs are unchanged. These helpers never modify
scientific wavelengths, file keys, powers or support masks. Keep line ratios
undefined when the denominator is zero or unsupported; report support
fractions, missing emission budgets and uncertainty separately. PV and
moment maps have finite velocity-window and geometric support limitations.

### Validity and nonpassing gates

The independent M12.15.2 scope review accepted the evidence chain, not
arbitrary parameter coverage. The following distinctions matter:

- **1D direct RT**: radial spherical attenuation plus scoped fixed-temperature
  coupled PIE; separately, manufactured static plane-parallel columns
  support selected diffuse/scattering processes. Independent columns are
  not a general multidimensional diffuse field.
- **3D direct RT**: ray geometry and direct frequency-dependent transfer,
  fixed-temperature PIE and observer diagnostics within qualified domains.
  General self-consistent multidimensional diffuse PIE/RT, radiation
  hydrodynamics and hydrodynamic backreaction are not implemented/qualified.
- Spatial, angular and spectral refinement results are case-specific.
  Earlier nonpassing global convergence gates remain nonpassing.
  A production-proxy speedup is not universal parallel scaling; resource
  envelopes and restart evidence apply only to their tested workload.
- Rate support, missing recombination links, approximate high-temperature
  continuations, limited line/cascade coverage and model-specific channels
  are not eliminated by arithmetic closure. Cloudy/XSTAR discrepancies
  and the external XSTAR RSS exception remain explicit; independent-code
  comparisons are not forced agreement.
- The Superwind second-pair comparison and larger BHW production runs are
  deferred. Publication of the bounded scientific methods is distinct
  from final maintainer approval, data rights and package release gates.

The private M12.15.2 acceptance inventory remains the authoritative
quantitative record. See the scientific scope page and the API reference
for additional context; no previously accepted numerical campaigns are
required to reproduce the manufactured example above.

## Native AMR performance

Version 0.6.11 adds a rank-local, bounded native-leaf pilot for complete Cartesian subdomains. The existing point-source solver is retained as a reference. The native path stages authenticated source rows into fixed-size Morton-ordered chunks; rank-local BVH and ionic state avoid replicating the full native mesh. Read-only rate/cross-section tables remain replicated.

For target cell $i$, ion $s$ and MPI rank $r$, the ionic column is

$$N_{is}^{(r)}=\sum_{j\in r} n_{\mathrm H,j}A_s f_{js}\Delta\ell_{ij},\qquad N_{is}=\sum_r N_{is}^{(r)}.$$

The target owner evaluates frequency-dependent attenuation and photoionization rates using the reduced columns:

$$\tau_{ig}=\sum_s N_{is}\sigma_{sg},\qquad \phi_{ig}=\Phi_g(R/d_i)^2\exp(-\tau_{ig}),\qquad \Gamma_{is}=\sum_g\phi_{ig}\sigma^{\rm adj}_{sg}.$$

The coupled fixed-temperature population update uses the existing charge-neutral equilibrium solver and damping,

$$f^{k+1}=(1-\omega)f^k+\omega\mathcal E(T,n_{\mathrm H},\Gamma[f^k]),\qquad n_e=n_{\mathrm H}\sum_Z A_Z\sum_q qf_{Zq}.$$

Native geometry and ionic-column kernels use the consolidated C++17/OpenMP library. The Python orchestration broadcasts target batches and reduces local columns, while preserving fixed shard boundaries across MPI rank counts. Geometry batches are stored on disk and rebuilt on restart. Checkpoint commits include a signed-by-digest manifest of shard hashes, stage identity, and convergence history. A budget violation or missing native material fails explicitly.

The reported workstation benchmark used a complete 512-native-leaf corner box, with 1/2/4/8 ranks and one OpenMP thread per rank; elapsed solver times 5.091/2.762/1.570/1.006 s, nine iterations each. Peak rank RSS increased from 296 to 337 MiB. Weak scaling retained 512 leaves per rank to 4,096 leaves; eight-rank solver time 7.657 s. Same-rank and cross-rank checkpoint comparisons passed. The independent compact receipt audit passed; raw NPZ payloads remain outside the compact archive.

These are controlled local point-source subdomains, not complete global BHW AGN illumination. Per-ray photon and energy closure are not a global volume-deposition budget. No complete native 33-line synthesis, spatial/angular convergence, diffuse field, resonant redistribution or thermal feedback is implied. The prior BHW and superwind application workflows remain documented in the integrated RT guide. Large external hydro snapshots are not included.

The retained local mixed 288-leaf workload required 4.755, 2.845, 2.125 and 1.544 s on 1, 2, 4 and 8 ranks. All converged in 22 iterations, with maximum ionic fraction difference below $7\times10^{-16}$. A retained actual 64-leaf box required 0.992, 0.585 and 0.383 s on 1, 2 and 4 ranks (six iterations). These are small controlled workloads, not full-native performance forecasts.


## Appendix A. Package Layers and Design Notes

The main guide is organized around workflows, but the package layers are useful when navigating the source tree or deciding where to add new functionality.

| Layer | Role |
|---|---|
| `chianti_tools.io` | read CHIANTI `.elvlc`, `.wgfa`, `.scups`, and `.splups` files |
| `chianti_tools.atom` | level, transition, and collision containers |
| `chianti_tools.solver` | compact n-level statistical-equilibrium solver |
| `chianti_tools.emissivity` | CEL emissivity utilities |
| `chianti_tools.diagnostics` | temperature, density, abundance, `print_ionic`, wavelength matching, built-in diagnostics, grids |
| `chianti_tools.xray` | X-ray line, band, AtomDB/APEC, and coronal-fallback helper layer |
| `chianti_tools.convert` | optional converter wrappers such as `chianti2atomneb` |
| `chianti_tools.rc` | recombination-data readers and RL emissivities/abundances |
| `chianti_tools.ext` | reddening laws, Balmer/radio extinction estimates, and dereddening helpers |
| `chianti_tools.icf` | classical PN ICFs, total abundances, ratios, and ADF helpers |
| `chianti_tools.rt` | ionization and recombination rate providers, CIE/PIE, frequency-dependent radiative transfer, thermal and cooling kernels |
| `chianti_tools.rt.amr_geometry`, `amr_rays` | conservative native, uniform and adaptive geometry and ray intersections |
| `chianti_tools.rt.amr_spectral`, `amr_transfer` | threshold-aligned groups, opacity and direct formal transfer |
| `chianti_tools.rt.amr_pie`, `amr_fused` | coupled fixed-temperature PIE, native fused rates and convergence |
| `chianti_tools.rt.amr_emergent`, `amr_scattering` | observer spectra, transfer and scoped scattering/force fixtures |
| `chianti_tools.rt.bhw_*`, `application_integration` | adaptive shielding, line recovery and BHW/superwind application integration |

### Native radiative-transfer architecture

The Python RT layer coordinates preparation, provenance, mesh refinement,
MPI ownership, checkpointing and scientific products. The C++17/OpenMP
native kernels live in one `libctrt.so` shared library, built from
`src/chianti_tools/cpp/` using the radial Makefile. The consolidated
architecture in v0.6.10 is organized by responsibility, not one source file
per function:

| Native module | Responsibility |
|---|---|
| `ct_rt_backend.cpp`, `ct_rt_spectral.cpp` | direct transfer primitives and spectral coefficients |
| `ct_rt_equilibrium.cpp` | local charge equilibrium |
| `ct_rt_radial.cpp` | conservative radial RT1D |
| `ct_rt_amr.cpp` | fused AMR transport, batched PIE residuals and prepared rate interpolation |
| `ct_rt_amr_geometry.cpp` | native dyadic traversal and ray geometry |
| `ct_rt_transfer.cpp` | moving-gas absorption and formal observer transfer |
| `ct_rt_scattering.cpp` | scoped elastic angular sweeps |
| `ct_rt_cooling.cpp`, `ct_rt_cooling_total.cpp`, `ct_rt_thermal.cpp` | cooling and thermal-equilibrium primitives |

The qualified application path separates independently refined shielding
from emission refinement, reuses native ray/rate kernels, propagates
explicit approximate/unknown contributions, and produces emission, PV,
moments and selected direct absorption spectra. MPI distributes work, but
the current implementation is not fully rank-local production domain
decomposition. The thermal primitives and scattering fixtures are not
evidence of a fully coupled native thermal or diffuse/resonant RT solution.


The package intentionally keeps heavy optional comparisons in `examples/` and `docs/validation/`.  ChiantiPy, PyNeb, pyEQUIB, AtomDB/PyAtomDB, XSTAR, and Cloudy are not required by the core package.  Their benchmark examples validate units, line matching, and physical scale against external tools while keeping the installed package lightweight.

## Appendix B. Full versus Minimal Data Philosophy

`chianti-tools` only needs a compact subset of CHIANTI files for the current CEL calculations: level files, radiative transition files, and collision-strength files such as `.elvlc`, `.wgfa`, `.scups`, and `.splups`.  A cleaned/minimal database is therefore enough for most `chianti-tools` CEL examples and diagnostics.

Some external tools need a full uncleaned CHIANTI database.  In particular, `examples/benchmark_chiantipy.py` requires a full ChiantiPy-compatible database through `XUVTOP`, including auxiliary files such as ionization-potential and abundance tables.  Do not point ChiantiPy at a cleaned/minimal `chianti-tools` database unless those extra files are still present.

The saved `datapath` file is used only to remember local CHIANTI and `rc_data` roots for convenience.  Examples should not normally call `ct.set_root(...)` or `rc.set_rc_root(...)` unless the user intentionally wants to override the saved data paths for that Python process.


## Appendix C. Direct radiation transport and convergence

These detailed methods and historical qualification procedures retain the original numerical scope and evidence. Milestone identifiers in commands, paths and provenance are intentional; historical candidate or pending language refers to the original stage, not a new requirement. See the current scientific scope inventory for accepted and deferred gates. No previous campaign is required to run the reproducible examples.


### Cartesian AMR geometry and fixed-state transfer

**v0.6.9 candidate.** This is a serial Python/NumPy reference for native
Cartesian leaves, uniform meshes and explicitly specified dyadic adaptive
meshes. The accepted v0.6.8 atomic kernels, temperatures, populations,
scientific references and Uniform64 workflow are unchanged. This stage
does not solve new physical spectral opacity or self-consistent 3D PIE.

#### Geometry and conservation

The mesh has a signed Cartesian domain, a level-zero root shape
$(N_x,N_y,N_z)$, and integer per-level xyz indices. At maximum level $L$,
a leaf at level $\ell_i$ accounts for $8^{L-\ell_i}$ finest lattice cells.
Complete coverage requires

$$
\sum_i 8^{L-\ell_i}=N_xN_yN_z8^L.
$$

A sorted Morton ancestor check also rejects duplicates and overlapping
parents/children; the volume identity alone is not sufficient. Physical
faces in cm are reconstructed from the domain and level-index lattice.
Native volume and coordinates are checked against that geometry.
Native block/local IDs and stable leaf IDs are retained and the geometry
hash identifies the ordered mesh (not the full source snapshot).
If the root lattice is not declared, the adapter derives it only from
native widths and verifies consistency across the supplied rows;
an exported uniform grid cannot restore lost AMR refinement.
Holes are rejected by default; explicitly allowed holes represent geometric
vacuum, not unknown material. Non-Cartesian and non-dyadic geometry is out
of scope. Native chunks must come from one snapshot and together describe
the declared domain. The index remains resident in memory.

`select_volume` computes exact box-intersection volumes, including partial
cells; `projected_volume` uses a sky rectangle and optional depth along the
specified LOS axis. For source and target meshes, `overlap_receipt` records
sparse intersection volumes $V_{ij}$ and checks both source and target budgets.
A piecewise constant supported density $q_i$ contributes $q_i V_{ij}$;
unknown support and uncovered target volume are carried separately.
There is no automatic density renormalization, spatial interpolation,
temperature averaging, or population recomputation.

#### Ray intersections

For a finite directed ray, $\mathbf{x}(s)=\mathbf{o}+s\hat{\mathbf{d}}$,
the slab method intersects the requested path interval with each cell.
The resulting positive chord lengths are

$$
\Delta s_i=s_{i,\rm exit}-s_{i,\rm enter}.
$$

The output is sorted along the ray and includes separate material, in-domain
vacuum and outside-domain length ledgers. Cells are half-open on each axis;
a parallel ray lying on a shared face belongs to the high-side cell. The
global upper face is excluded for parallel rays. Tangencies have zero
length; no artificial epsilon advances the origin. A balanced bounding-volume
hierarchy prunes candidates without constructing a dense finest grid.
This is not an MPI, OpenMP, C++ or full native BHW performance qualification.

#### Columns and analytic fixed-coefficient transfer

A mesh-aligned `CellField` supplies fixed densities or opacities for each
leaf and independent channel, with an explicit boolean support mask.
For number density in cm$^{-3}$ and absorption coefficient in cm$^{-1}$,

$$
N=\sum_i n_i\Delta s_i,\qquad
\tau_g=\sum_i \kappa_{i,g}\Delta s_i.
$$

A known partial column and its missing material length are reported
separately; the complete column is NaN if any material is unsupported.
Unknown opacity is not transparent vacuum. Physical atomic opacity
construction, spectral thresholds and photon/energy group integration
will be developed in M12.9.2.

For prescribed, nonnegative, piecewise constant absorption $\kappa_g$
and emission $j_g$ (intensity per cm), the independent channel equation is

$$
\frac{dI_g}{ds}=-\kappa_g I_g+j_g,
\qquad
I_{g,\mathrm{out}}=I_{g,\mathrm{in}}e^{-\Delta\tau_g}
+j_g\Delta s\frac{1-e^{-\Delta\tau_g}}{\Delta\tau_g}.
$$

Use the continuous zero-opacity limit $I_{\rm out}=I_{\rm in}+j\Delta s$;
the implementation uses a stable exponential difference and small-depth
series for absorbed local emission. For each complete channel the total
incident plus generated intensity equals the outgoing plus absorbed
intensity. A missing emission or opacity channel gives an unavailable
emergent intensity, rather than a silent zero. The ledger distinguishes
absorption of entering radiation and of locally generated emission.
There is no scattering, angle/frequency redistribution, geometrical
dilution of a point source within this formal intensity solver, velocity
line profile, or coupling back to temperature and populations.

#### Minimal example

```python
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.rt.amr_transfer import CellField, integrate_column, formal_transfer

mesh = LeafMesh.uniform([0, 0, 0], [2, 1, 1], [2, 1, 1])
index = LeafIndex(mesh)
path = trace_ray(index, Ray([-1, 0.5, 0.5], [1, 0, 0], 4))
column = integrate_column(path, CellField(mesh, [3, 3]))
opacity = CellField(mesh, [0.5, 0.5])
transfer = formal_transfer(path, opacity, 1.0)
assert np.allclose(column.total, [6])
assert np.allclose(transfer.outgoing, [np.exp(-1)])
```

For native snapshots, use `LeafMesh.from_hydro_cells` or
`LeafMesh.from_hydro_chunks` with the existing `iter_snapshot` reader.
The optional `examples/m12_9_1_native_geometry.py` reads geometry and reports
three central chords; see its help. Athena input needs explicit code units;
BHW is already cgs. Set a deliberate cell budget; collecting chunks does
not make the BVH out-of-core. The smoke script defaults to one million
cells and the mesh constructor to ten million. Large native snapshots
need further memory/performance work.

#### Qualification

Run from the package root:

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -u qualification/amr/qualify_m12_9_1.py --out-dir m12_9_1-workstation
```

The new driver executes only the focused M12.9.1 tests and manufactured
Uniform64 fixture; it records source hashes and error/candidate counts.
Current local results: 41 tests, 320 randomized independent ray-oracle
comparisons and 32 additional analytic Uniform64 rays; maximum relative
transfer intensity error $3.89\times10^{-15}$, exact fixture volume closure.
A tiny real AthenaK legacy VTK reader/CLI fixture also passed (exported
uniform grid, not recovered native refinement). Actual BHW/Athena++/AthenaPK
snapshot smoke and workstation acceptance remain pending; no inherited
atomic or scientific campaign was repeated.


### Direct fixed-state spectral absorption

Local candidate (v0.6.9), following scoped M12.9.1 workstation acceptance.
The original v0.6.8 scientific references and M12.9.1 geometry kernels are
unchanged. No ionization, thermal, emission or scattering solve occurs.

#### Bound-free opacity

Use the accepted Verner 1995/1996 data through PreparedIonicOpacity; their
exact SHA-256 identities are required. The energy grid inserts all relevant
thresholds and hybrid switches before grouping the source (up to 100 keV).
For each intersected cell the packed supplied ionic population provides
the number density n(Z,q) = nH A(Z) f(Z,q). The opacity is the sum of
n(Z,q) times its accepted ground-state cross section at the geometric
group midpoint. The source photon and energy moments are independently
integrated from the SED, not inferred from midpoint photon energy.
Both are attenuated by exp(-kappa ds). Absorbed moments use -expm1(-tau)
for numerical stability. Spectral relaxation and spectral hardening emerge
between groups, but intragroup spectral redistribution is not solved.
Only intersected rows are contracted; the mesh and ionic state are
resident in memory. The direct source-to-target helper applies isotropic
geometric dilution at the target. Beam fractions are explicit solid-angle
fractions; a single ray's isotropic-equivalent luminosity is not a global
multi-ray luminosity. Continuum opacities are evaluated in the static frame.

#### Optional bound-bound absorption

The DopplerLine API uses explicitly supplied lower and upper level densities,
statistical weights, oscillator strength, vacuum wavelength and velocity
width b (Gaussian 1/e width). Net density is n_l - (g_l/g_u)n_u; inversions
are rejected. The integrated cross section is pi e^2 f/(m_e c), with a
unit-integral Gaussian in frequency. The lab center is shifted by
E0 (1+v_parallel/c) in the propagation direction. The nonrelativistic
approximation requires speed and b <= 0.01c. Refine the actual ray's group
edges before preparing the BF table and binning the SED. The core
resolution guard rejects underresolved profiles. The equivalent width is
the energy integral of 1-exp(-tau_line), relative to the continuum
(including overlapping lines), in eV. Test convergence for each strong
line. No damping wings, line scattering, stimulated emission inversion,
or relativistic line transport. The pin-checked CHIANTI loader accepts
positive vacuum wavelengths below 2000 Angstrom and requires exact
previously recorded elvlc and wgfa identity. Supplied level densities
are never automatically inferred. Actual CHIANTI file smoke is optional
in the driver and was not run locally; Gaussian line fixtures passed.

#### Support and qualification

Unknown material is not vacuum: unsupported rows yield unavailable
emergent spectra and a missing path-length ledger; known partial optical
depth remains accessible. Fixed PlasmaState must have normalized complete
charge chains for its declared elements, with a separate boolean support
mask; no temperature coverage cut is applied to supplied populations.
No missing population is inferred. Use the NPZ example CLI for one
bound-free ray; the API also accepts adaptive mesh and line inputs.
No full BHW native snapshot, MPI/OpenMP scaling, or new scientific
campaign was run.

From the package root:
```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
make -C src/chianti_tools/cpp rt OPENMP=1
python -u qualification/amr/qualify_m12_9_2.py \
    --library "$PWD/src/chianti_tools/cpp/libctrt.so" \
    --out-dir m12_9_2-workstation
```

Add --chianti-root /path/to/chianti for a pinned H I Ly-alpha actual file
smoke (manufactured fixed level populations). The expected local gate is
30 focused tests and real PG1211 SED/Verner tables with manufactured
ten-element plasma and radial parity. This is not a prediction of the
actual BHW spectrum.


### Direct self-consistent Cartesian PIE

M12.9.2 workstation evidence (including the actual pinned CHIANTI Ly-alpha
transition) is accepted and preserved in frozen-references/v0.6.9-M12.9.2.
This additive stage uses existing qualified atomic kernels; no previous
atomic-physics or scientific qualification campaign is reopened.

#### Coupled equations and discretization

For each leaf center x and point source at x0, trace the directed ray from x0
to x using M12.9.1 geometry. The number density of charge stage (Z,q)
is nH A(Z) f(Z,q). The group optical depth is the exact path integral for
that piecewise-constant state:

$$
\tau_g(\mathbf{x})=\sum_{i\in{\rm ray}}\Delta s_i
  \sum_{Z,q}n_{\mathrm{H},i}A_Z f_{i,Z,q}\sigma_{Z,q,g}.
$$

Column contraction is performed before the group contraction; no
cell-by-ion-by-group tensor or all-cell opacity cube is needed in each
iteration. With r=|x-x0| and isotropic incident photon and energy luminosities
Q_g and L_g, the direct scalar field is

$$
\Phi_g=\frac{Q_g e^{-\tau_g}}{4\pi r^2},\quad
F_g=\frac{L_g e^{-\tau_g}}{4\pi r^2}.
$$

These are energy-integrated group moments, not flux densities per eV. They
are integrated against the same accepted Verner cross sections at group
midpoints. PreparedBranchRadial reuses V95 subshell absorption, accepted
Auger charge branches and optional FS10 primary/mean-Auger secondary
feedback; the accepted missing-branch single-ionization approximation is
explicit. The existing CHXDAT CX provider can be selected with explicit
validity policies. In adjacent-only H the accepted native equilibrium
kernel is used; adjacent-only multi-element runs require opt-in. Prepared
ElectronRateTable determines the actual temperature support; no hidden
clipping, table extrapolation or thermal change is made.

Each outer iteration computes a fresh field from the old global state,
solves local coupled equilibrium, and damps the candidate fractions.
The final returned state must satisfy its own recomputed field, maximum
relative fraction update (floor 1e-14 for the diagnostic only), and
independent normalized reaction residual. Charge neutrality is imposed
by the accepted solver and the final electron density is derived from
the returned ion fractions. Vacuum has zero density and electrons; its
placeholder fractions are retained. Unsupported material fails closed.
A point source at a target center is rejected: define explicit inner
geometry. Nonconvergence raises, not a successful partial output.

#### Distributed execution

Cyclic leaf ownership assigns one center ray and local equilibrium solve
to exactly one MPI rank. Rays and local spectral fields are rank-local;
packed fractions are exchanged once per iteration. Nonlinear secondary/CX
inner convergence is cell-local, so rank/batch composition cannot change
its stopping criterion. Geometry, packed populations, and final outputs
remain replicated. There is no distributed spatial tree or boundary
packet exchange yet. The memory cap estimates dominant output/state
arrays, not total RSS; the separate local segment cap bounds stored paths.
Checkpoint files store the next iterate, input identity, payload checksum
and iteration history, written atomically by rank zero. Rank count may
change on restart. The converged output is separate from the last checkpoint.
A collective error exchange handles Python-side validation/solver failures;
hard process death still needs MPI/job-manager handling.

Each directed ray closes independently in photon and energy moments. The
optional angular escape audit transports explicit solid-angle weights
summing to one and closes the angularly discretized total source luminosity.
**Center rays are not a globally photon-conservative volume deposition
scheme:** their overlapping sightlines cannot be summed as independent
physical beams. The angular audit does not certify volume-integrated
ionization/recombination or angular quadrature convergence. A globally
conservative volume coupling, nonreplicated spatial decomposition,
thermal roots, diffuse radiation, scattering and true production-scale
BHW evaluation require further integration. No source population or
hydrodynamic temperature is mutated.

#### Usage and qualification

Use examples/m12_9_3_pie.py with the explicit geometry/state NPZ schema of
M12.9.2 and an accepted ElectronRateTable exported as NPZ with
atomic_numbers, temperature_K, collisional_cm3_s, rr_cm3_s, dr_cm3_s,
provenance (scalar string), and optionally total_recombination_cm3_s.
The example requires explicit acknowledgment of missing Auger single
ionization. It defaults to FS10, leaves CX opt-in and requires a new
output path. It is a resident-mesh pilot, not a BHW production CLI.

Build the existing radial ABI for the independent radial reference and
thread checks:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
python -u qualification/amr/qualify_m12_9_3.py --library "$LIB" \
    --chianti-root "$PWD/chianti" --out-dir m12_9_3-serial
mpiexec -n 2 python -u qualification/amr/qualify_m12_9_3.py --mpi \
    --library "$LIB" --reference m12_9_3-serial/result.npz --out-dir m12_9_3-mpi2
mpiexec -n 4 python -u qualification/amr/qualify_m12_9_3.py --mpi \
    --library "$LIB" --reference m12_9_3-serial/result.npz \
    --restart-from m12_9_3-serial/restart_seed.npz --out-dir m12_9_3-mpi4-restart
```

The local driver uses packaged legacy electron rates on H/He/O and
explicit historical missing-DR/CX-disabled approximations, real Verner,
Auger and FS10 data; actual CHIANTI electron-provider smoke is selected
by --chianti-root on the workstation. The test suite covers analytic
charge/thin/dark limits, AMR invariance, source geometry guards,
restart, nonlinear feedback, native thread and angular conservation
checks. Radial and frequency refinement gates reuse the previous
reference solver without reopening its scientific qualification.

The additional cross-owner shielding gate explicitly traces rays through
leaves owned by other MPI ranks (not just rank-local center chords):

```bash
mpiexec -n 4 python -u qualification/amr/qualify_m12_9_3_mpi_shielding.py \
    --library "$LIB" --out-dir m12_9_3-mpi-shielding
```


### Direct emergent spectra at fixed state

This observer-side reference consumes the accepted M12.9.3 `AMRPIEResult.fixed_state`
(or a supplied `FixedIonicState`) and qualified emissivities. Neither ionic
fractions nor hydrodynamic temperature is changed. Use a separately prepared
ionic-opacity grid if needed for optical, UV or X-ray observer frequencies.
The source-to-cell PIE illumination grid and observer energy grid need not
coincide. No previous scientific campaign was repeated.

#### Formal solution and units

Each group carries integrated energy intensity, not intensity per eV.
Emission inputs are angle-integrated volume powers
(erg s^-1 cm^-3 per group or per line). Isotropic emission has
$j_g = \epsilon_g/(4\pi)$. For each ordered leaf segment:

$$
I_{g,\mathrm{out}}=I_{g,\mathrm{in}}e^{-\tau_g}
+\frac{\epsilon_g\Delta s}{4\pi}
\frac{1-e^{-\tau_g}}{\tau_g},\quad
\tau_g=\alpha_g\Delta s.
$$

The code uses expm1 and a stable small-optical-depth loss formula. At zero
opacity the factor is one; in the thick limit the source is $j_g/\alpha_g$.
Boundary background is a separate spectrum of intensity, not a point-source
luminosity spread over the image. For a pencil-beam point source use the
accepted M12.9.2 `direct_spectrum`, separately; avoid double counting its
luminosity when adding extended emission. Foreground pure absorption applies
after the in-medium transfer, separately to each component. For complete
groups, intrinsic plus incident equals outgoing plus internal and foreground
absorption. This is a directional energy-intensity ledger, not total absorbed
energy or photon deposition in the 3D gas.

`emergent_ray` returns component x energy arrays in erg s^-1 cm^-2 sr^-1.
`emergent_cube` integrates areas over exact axial subrays. It partitions each
sky pixel by intersecting leaf boundaries, retaining attenuation order and
the projected aperture/depth. The arrays are (component, vertical,
horizontal, energy) in erg s^-1 sr^-1, **not pixel-average intensity**.
Divide by pixel area for intensity and by actual group width for spectral
density. Component zero is boundary background; remaining components are
supplied in order. `observer_spectrum` sums the finite field:
$L_{\rm iso}=4\pi\,dL/d\Omega$,
$F=(dL/d\Omega)/D^2$, for distant observers without cosmological effects.
This is isotropic-equivalent power in that direction, not true total escaping
luminosity.

#### Emissivity providers and support

- `GroupedEmission`: qualified per-leaf grouped power from continuum or
  other already computed microscopic processes. Exact energy grid required.
- `LineEmission`: integrated power, matched vacuum wavelength, xyz bulk
  velocity in km/s, and 1-D Gaussian dispersion in km/s (not FWHM or Doppler b).
  Supplies exact Gaussian bin energy fractions and lower/upper intrinsic
  finite-window tails. Positive velocity toward the observer blueshifts the
  energy. First-order nonrelativistic line scope is explicitly limited to
  |v|, sigma <= 0.01c; no relativistic transfer is claimed.
- `qualified_power_field`: accepts the existing BHW coefficient power/status
  arrays with verified stable IDs; only status 1 is complete. Status 4
  partial free-free power is conservatively excluded by the adapter, not
  relabeled complete. `free_free_emission` wraps the existing FreeFreeBands
  Gaunt quadrature with exact group edges and records the table checksum.
- CEL can be supplied directly from CollisionalGroup with actual matched
  wavelength and provenance; RR/ORL can be supplied from the accepted
  hydrogenic/SH95 or other qualified coefficient products. Free-bound and
  fluorescence use supplied qualified grouped/line powers; no new automatic
  free-bound spectrum or vacancy-rate/fluorescence solver is implemented.
  Missing processes must be declared by the caller; omitted components do not
  assert total physical spectral coverage.
- Opacity comes either from an explicit nonnegative `CellField` or the
  previously qualified `PreparedIonicOpacity` / `FixedIonicState` and optional
  `DopplerLine` transitions. The existing path-local transition density,
  supported-state and line-resolution checks are retained.

Unknown emission is not an opacity failure; background attenuation stays
available when all its opacities are known. Unknown opacity blocks inference
of the upstream contribution, but subsequent known emission remains a lower
bound for pure absorption. The strict outputs are NaN if any requested
component or opacity is missing; known contributions, missing lengths/volumes,
and support masks accompany them. Unknown foreground opacity likewise marks
the strict outgoing group unavailable. These are not artificial temperature
cuts or a reason to remove gray masks by imputing zero.

#### Spectral and kinematic products

`velocity_products(cube,component,wavelength_A)` applies only to an isolated
line component; energy bins are reversed onto the recession velocity axis
$v=c(1-E/E_0)$. It produces an integrated line profile, two full-width PV
diagrams per actual spatial and velocity widths, moment 0, and moment 1/2
computed from velocity-bin centers over the archived finite group window.
No continuum subtraction or out-of-window renormalization. Moments of
unsupported or zero-intensity groups remain unavailable as appropriate.
The old optically thin analytic moments remain the reference for untruncated
thermal profiles. `equivalent_width_eV` requires a specified positive
continuum and returns positive absorption / negative emission EW.

`energy_response` wraps the accepted Gaussian bin-overlap matrix, propagating
support through nonzero response weights and recording escaped tails.
It redistributes **energy**, not photon counts; an effective-area/detector
response and exact emitted photon-number group moments are not part of this
candidate. For broad spectral groups with sharp absorption/emissivity structure,
refine the energy grid; the grouped transfer uses the accepted opacity
quadrature, not intra-group line-profile redistribution.

#### Initial usage

```python
from chianti_tools.rt import (LeafIndex, CellField, LineEmission,
                              emergent_cube, observer_spectrum)
# mesh, pie_result, observer_opacity, line_power, velocity, sigma are
# supplied by the caller from the accepted geometry/PIE/emissivity workflow.
line = LineEmission("OIII_5007", matched_vacuum_A,
                    CellField(mesh, line_power, line_supported),
                    velocity, sigma, line_provenance)
cube = emergent_cube(LeafIndex(mesh), observer_opacity.grid,
                     horizontal_edges_cm, vertical_edges_cm,
                     axis=0, sign=1, emissions=[line],
                     state=pie_result.fixed_state, prepared=observer_opacity)
spectrum = observer_spectrum(cube, distance_cm=distance_cm)
```

#### Qualification and limitations

Run `qualification/amr/qualify_m12_9_4.py --library LIB --chianti-root CHIANTI
--out-dir NEW_DIRECTORY`. The new 23 tests exercise slab transfer, an
independent optically thin BHW profile reference, native/uniform/adaptive
aperture volume conservation, finite velocity windows, line/continuum opacity
parity, unsupported masks, component ordering, foreground, response and flux.
The qualification produces an NPZ cube, spectra CSV/NPZ, PV/moments and
PNG/PDF plots, hashes and JSON report. Actual database CEL and free-free smoke
is requested by supplying `--chianti-root`; not run in local sandbox.

This is a bounded serial **axial observer reference**, not a production
arbitrary-inclination 20-million-cell AMR renderer. Single arbitrary pencil
rays are supported, but non-axial area quadrature, spatially distributed
observer rays, ray-cache performance, global volume-conservative diffuse
coupling, thermal coupling, polarization, scattering, natural damping,
radiation forces and exact detector spectroscopy remain open. The default
memory and subray limits fail explicitly instead of coarsening or masking.
M12.9.5–7 remain planned. No new atomic-data files or changes to the
M12.8 accepted science baseline.


### Extinction, scattering and radiation force

This milestone accepts and freezes M12.9.4 workstation evidence. It adds a
bounded observer/column reference to the fixed-state transfer architecture,
without reopening the earlier atomic and equilibrium science campaigns.
Use the frozen M12.9.3 fixed ionic state or another explicitly supplied
qualified state. No plasma feedback is performed.

#### Extinction and damped lines

The path coefficient is kept as three nonnegative mechanisms, each in cm^-1:
true absorption, electron scattering, and resonant scattering. For a line,
the supplied lower/upper densities and signed LOS velocity use the existing
DopplerLine conventions. The integrated oscillator strength is unchanged,
but the Gaussian profile is generalized to a Voigt profile:

$$
\alpha_E = \frac{n_l - (g_l/g_u)n_u}{\sqrt{\pi}\Delta E_D}
 f_{lu}\frac{\pi e^2 h}{m_e c}
 \operatorname{Re} w(x+ia),\qquad
 x=\frac{E-E_c}{\Delta E_D},\quad
 a=\frac{h\Gamma}{4\pi\Delta E_D}.
$$

Here $h$ must be in eV s for $E$ in eV; $\Gamma$ [s^-1] is the supplied
total Lorentz damping rate, not the Doppler width or FWHM. For radiative
damping it can be computed from the sum of downward spontaneous rates from
the two levels in the pinned WGFA transition list. No new collision/pressure
broadening calculation is included. At $\Gamma=0$ the earlier Gaussian is
recovered. A user-supplied albedo $\omega_l$ partitions the net extinction
into $\omega_l\alpha_E$ (scattering) and $(1-\omega_l)\alpha_E$ (true
destruction). This is an explicit model assumption, not an automatically
computed photon-destruction probability.

VoigtLine uses the group geometric midpoint, preserves the previous resolved
core rule and retains Lorentzian wings. Refine wings and the energy window
for convergence. Group opacity is not an exact intra-group profile average.
The accepted M12.9.2 bound-free model and line level-identity/density bounds
are used unchanged. An explicit supplied CellField provides additional
opacity in a declared scope. Unknown contributions are never treated as
transparent in reported strict results.

#### Direct beam and directional momentum

For an incident spectrum of normal beam flux [erg s^-1 cm^-2 group^-1],

$$
F_{g,i+1}=F_{g,i}e^{-\tau_{g,i}},\qquad
\Delta F_{g,i,p}=F_{g,i}(1-e^{-\tau_{g,i}})
  \frac{\alpha_{g,i,p}}{\alpha_{g,i}},\quad
\tau_{g,i}=\alpha_{g,i}\Delta s_i.
$$

For each mechanism, the first-interaction force density (dyn cm^-3) is

$$
\boldsymbol f_{g,i,p}=\frac{\Delta F_{g,i,p}}{c\Delta s_i}
 \hat{\boldsymbol n}.
$$

This is the removed beam momentum in a pure absorption or zero-first-moment
scattering approximation. Scattered-out beam energy is **not** thermal
deposition; the beam-only force omits the force from photons that re-enter
other rays. Do not add this beam force to the slab total force for the same
radiation: the slab already includes incident and diffuse contributions.
Line velocity shifts are first-order Doppler only; aberration and scattering
recoil terms of order v/c are not included. Flux is not scalar intensity or
luminosity. Convert to acceleration only after dividing by the supplied
physical mass density in g cm^-3.

#### Static plane-parallel elastic multiple scattering

Each ordered material segment from an AMR path becomes one layer of an
infinite plane-parallel column. Its normal is the original ray direction,
not necessarily a Cartesian axis. Vacuum gaps have no effect on this
infinite-plane transfer. This is NOT a 3D diffuse transport algorithm: photons
do not travel between different AMR columns, geometric dilution in the
column is not modeled and tangential momentum is zero by azimuthal symmetry.

Even Gauss–Legendre ordinates $\mu_j$ and weights $w_j$ integrate axial angles,
with $\sum_j w_j=2$. Each angular direction contains group-integrated energy
intensity. For static unpolarized Thomson scattering the azimuth-averaged
phase function is

$$
P(\mu,\mu')=\frac{3}{4}\left[
 1+\mu^2\mu'^2+\frac{1}{2}(1-\mu^2)(1-\mu'^2)\right].
$$

The resonant phase is explicitly isotropic or the same unpolarized dipole
model. Both obey $\sum_j w_j P(\mu_j,\mu')/2=1$ and zero first moment,
so scattering source emission has zero integrated axial momentum.
Scattering is coherent in the observer group (no inter-group exchange).
This approximates static resonance transfer without thermal frequency
redistribution; it is not a full coherent-in-atom-frame resonance model.

The grouped transfer equation is

$$
\mu_j \partial_z I_{j,g} =
 -(\alpha_a+\alpha_e+\alpha_r)I_{j,g}
 + \epsilon_g/(4\pi)
 +\frac{\alpha_e}{2}\sum_k w_k P^e_{jk}\overline I_{k,g}
 +\frac{\alpha_r}{2}\sum_k w_k P^r_{jk}\overline I_{k,g}.
$$

The bar is the exact path-average angular intensity for the piecewise
constant source during a sweep. Each source iteration uses the ordered
formal solution for both signs of mu, with exact cell-integrated intensities.
The source update is ordinary Lambda iteration (not acceleration or
diffusion approximation). Optical thickness can slow convergence; failure
at the iteration or memory budget is explicit, not acceptance of a partial
solution. Spatial subdivision and angular order must be converged for each
application. The solver prohibits moving Voigt populations in this
angle-independent slab approximation.

Physical Thomson uses the charge-neutral density of the **supplied** ionic
species and the existing sigma_T constant:
$\alpha_e=n_e\sigma_T$. It is an elastic, static-electron, nonrelativistic
approximation. For active electrons it explicitly requires photon energy
and $kT_e$ no larger than 0.01 of the electron rest energy. This is a
model validity gate (raise, no clipping), not an atomic temperature
coverage mask. Higher energies/temperatures require Compton energy-angle
redistribution. Omitting physical Thomson or supplying an explicitly
qualified coefficient is a caller decision; artificial manufactured
coefficients are for numerical fixtures only.

#### Energy and momentum diagnostics

The flux and pressure moments of group intensities are

$$
 F_g=2\pi\sum_j w_j\mu_j \overline{I}_{j,g},\qquad
 P_g=\frac{2\pi}{c}\sum_j w_j \mu_j^2 I_{j,g}.
$$

For the zero-first-moment scattering kernels and isotropic spontaneous
emission, the signed axial force density is

$$
 \boldsymbol f_g =
  \frac{(\alpha_a+\alpha_e+\alpha_r)F_g}{c}\hat{\boldsymbol n}.
$$

Each mechanism is returned separately. The independent local momentum
ledger compares $P_{\rm left}-P_{\rm right}$ to the integrated force,
and the energy ledger compares signed flux differences, true absorption
$4\pi\alpha_a J_g$ and supplied intrinsic emission. Scattering-event energy
rate $4\pi\alpha_s J_g$ counts repeated interactions and is not heating or
net energy loss. The elastic model conserves group energy; no exact emitted
photon-number moment or Compton redistribution ledger is asserted.

Outputs: process x segment x group x xyz force density, segment x group
net flux and mean intensity J, ordinate x face x group intensity, reflected/
transmitted boundary flux, true absorbed energy and scattering-event rate,
missing-material lengths and independent local conservation residuals.
Unsupported groups are marked NaN in strict results. This reference is
serial NumPy/SciPy; the accepted C++ opacity ABI is unchanged.

#### API example

Use a qualified fixed state and prepared observer grid (not necessarily the
PIE irradiation grid) and an existing ray path. Boundary arrays are energy
intensities per group and angular ordinate, and outgoing entries must be zero.

~~~python
from chianti_tools.rt import (prepare_advanced_opacity, direct_beam_force,
    angular_quadrature, solve_scattering_slab)
import numpy as np

op = prepare_advanced_opacity(path, observer_grid,
    state=pie_result.fixed_state, prepared=observer_opacity,
    include_thomson=True, lines=qualified_voigt_lines)
beam = direct_beam_force(op, incident_group_flux)
mu, w, _ = angular_quadrature(16, "isotropic")
norm = 2*np.pi*np.sum(w[mu > 0]*mu[mu > 0])
left = (mu > 0)[:, None]*incident_group_flux[None, :]/norm
right = np.zeros_like(left)
slab = solve_scattering_slab(op, left_intensity=left,
    right_intensity=right, order=16, tolerance=1e-10)
# The two force estimates are alternatives, not additive.
~~~

Use an explicit supplied emissivity CellField for added isotropic intrinsic
emission. For actual finite AMR observer images, the accepted M12.9.4
pure-absorption solver remains the qualified method; this static column
solver cannot be used as a true 3D scattered image renderer.

#### Scoped qualification

Run qualification/amr/qualify_m12_9_5.py with --library, --chianti-root and a
fresh --out-dir. Twenty-two focused tests cover Voigt Gaussian limit, line
strength and wings, fixed-state Verner and Thomson integration, directed
force and process splitting, analytic pure absorption and two-stream
scattering, phase normalization, multiple scattering energy/momentum
closure, finite AMR leaf order, support masks, vacuum, source convergence
and memory limits. The driver produces an actual PG1211 spectrum through
manufactured static plasma, static resonance fixture spectra, force
profiles and spatial and angular convergence records, with PNG/PDF and
NPZ/CSV products. The actual external CHIANTI Ly-alpha smoke uses a pinned
transition and radiative damping from its WGFA file; this is a new transfer
integration smoke, not an atomic requalification.

Not yet implemented: Compton/recoil frequency exchange, thermal resonance
redistribution, polarization, moving angle-dependent scattering, complete
frequency redistribution, diffuse 3D angular transport, radiation-feedback
hydrodynamics, general line driving with repeated resonance coupling,
production arbitrary-inclination images or MPI observer scattering.
The next application milestone may use only the qualified pathways and
must preserve these limitations in reports.


### Adaptive emission refinement and spatial convergence

**Version:** 0.6.10 candidate • **Status:** local manufactured fixtures PASS; actual workstation convergence pending (2026-12-25).

The accepted v0.6.9 full-33 result remains immutable. The new driver separates the emission partition (Uniform32/64/128 or Adaptive32/64/128) from the original 8³ H/He/O shielding calculation and common 64³ observer grid. It streams native phase-separated extensive moments; all resolution choices retain volume, mass, mass-weighted temperature numerator and momentum. Dyadic leaves form a disjoint complete partition. The source exclusion is fixed to the eight central Uniform32 cells for the five-way comparison (the earlier reference excluded the smaller Uniform64 cells). Accordingly, comparisons to the frozen result are descriptive, not isolated resolution differences. A Uniform64/128-only comparison can instead use mask side 64.

The selected-parent refinement priority combines weighted logarithmic density/temperature contrasts, phase-fraction contrasts and optional gradients of actual matched Uniform64 reference emissivity maps. The default weights are 1, 1, 1, 0. The proposed workstation sweep enables all four; [O III] 5007, S XV z and Fe XXVI Lyα1 drive the emissivity term by default; change the line subset with `--refine-lines`. The Uniform64 field is used as a guide, not as a replacement for independently recalculated emission. Refinement is budgeted, stable, and distributed across levels; this is an engineering strategy, not an error-controlled adaptive RT solver. Observer redistribution uses exact aligned overlap and conserves integrated power. Fine comparisons measure convergence on the fixed 64³ observer grid, not convergence of arbitrary viewing angles or subpixel detail.

All existing rate, line, and transfer pathways are retained: coarse directly coupled H/He/O shielding, one-way full-layout warm branch-only PIE, extended residual cold/hot CIE, approximate line recovery, and continuum line-center absorption. This does not establish production optically thick all-element PIE+CIE, resonance scattering, diffuse radiation or native-grid convergence. Kinematic exclusions remain explicit. Native-scale processing is not requested.

#### Workstation procedure

Extract the candidate in a new directory; retain the entire v0.6.9 folder and workstation outputs. Supply the exact accepted prepared inputs (adjust the path if kept in v0.6.8 instead). Use the original atomic and CHIANTI data roots; do not regenerate the coefficients or replay the accepted campaigns.

```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
REF="$PWD/../chianti-tools-v0.6.9/m12_9_7-bhw64-uniform"
test -f "$SNAP" && test -f "$INPUTS/prepared.json" && test -f "$REF/REPORT.json"
python -m pytest -v tests/test_m12_10_1.py 2>&1 | tee m12_10_1-focused.log
```

Run the following sequentially, stopping if any run fails. The output directories must not exist. Uniform64 must complete before emissivity-guided adaptive runs. PNG only and compact PV/moments avoid writing sparse PPV cubes; omit `--compact-ppv` if the full cubes are needed, or use `--formats png pdf` for both formats.

```bash
COMMON=(--snapshot "$SNAP" --inputs "$INPUTS"
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic"
        --library "$LIB" --shield-side 8 --groups 64
        --source-mask-side 32 --compact-ppv --formats png
        --reference-spectrum "$REF/selected_line_spectrum.csv")
run_emission() {
    local label="$1"; shift
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_1.py \
        "${COMMON[@]}" "$@" --out-dir "m12_10_1-$label" \
        2>&1 | tee "m12_10_1-$label.log"
}
run_emission u64 --geometry uniform --finest 64 &&
run_emission u32 --geometry uniform --finest 32 &&
run_emission a64 --geometry adaptive --base 32 --finest 64 \
    --max-leaves 131072 --refine-weights 1 1 1 1 \
    --emissivity-reference-run "$PWD/m12_10_1-u64" &&
run_emission a128 --geometry adaptive --base 32 --finest 128 \
    --max-leaves 131072 --refine-weights 1 1 1 1 \
    --emissivity-reference-run "$PWD/m12_10_1-u64"
```

Uniform128 (2,097,152 emission cells) is a separate heavy reference run, not a prerequisite for the four-run exploratory comparison. Check available RAM and runtime first: dense phase moments, replicated geometry/thermal fields and per-line observer calculations can substantially exceed Uniform64. Adaptive128 also constructs a dense finest-level moment table on rank zero, so similar leaf count alone does not promise a speedup.

```bash
run_emission u128 --geometry uniform --finest 128
```

Audit the completed five runs; if Uniform128 is deferred, omit its argument (use a different fresh audit directory for the later five-run comparison).

```bash
python -u qualification/amr/qualify_m12_10_1.py \
    --uniform32 m12_10_1-u32 --uniform64 m12_10_1-u64 \
    --adaptive64 m12_10_1-a64 --adaptive128 m12_10_1-a128 \
    --uniform128 m12_10_1-u128 --frozen-uniform64 "$REF" \
    --out-dir m12_10_1-audit 2>&1 | tee m12_10_1-audit.log
```

The audit independently validates the saved shielding state hashes, partition, native extensive totals, per-line coverage, energy and all 99 directional velocity ledgers. It compares all 33 lines, intrinsic and emergent luminosity, three LOS maps, normalized voxel power, two PV orientations per LOS, profiles (including tails/unprofiled), and full centroid and dispersion moments. The full frozen reference directory enables spatial comparisons against v0.6.9 too; missing frozen map or PPV data are left blank in the CSV and counted in the report. Only matched new runs enter the fine-resolution gate.

Proposed internal acceptance limits (configurable, not scientific accuracy claims): 5% symmetric luminosity relative difference; 2% profile total variation; 5% voxel/LOS/PV total variation; 0.001 coverage absolute or normalized volume difference; 20 km/s common-power-weighted centroid/dispersion RMS. Both U64–U128 and A128–U128 must qualify, with every line and moment axis supported. The audit writes `NOT_MET` and exits 2 if the fine pair limits fail; a four-run audit records `NOT_EVALUATED_NO_UNIFORM128`. A failed limit is useful evidence, not a reason to relax the limit after seeing results. No formal order-of-convergence claim is made.

#### Compact review upload

Retain all full run directories locally. Collect the new audit, logs, per-run reports, spectra and selected figures:

```bash
files=(m12_10_1-audit m12_10_1-*.log)
for d in m12_10_1-{u32,u64,a64,a128,u128}; do
    if [[ -f "$d/REPORT.json" ]]; then
        files+=("$d/REPORT.json" "$d/selected_line_spectrum.csv"
                "$d/velocity_profiles.npz"
                "$d/figures/SXV_z.png" "$d/figures/FeXXVI_Lyalpha1.png"
                "$d/figures/SXV_z_kinematics.png" "$d/figures/FeXXVI_Lyalpha1_kinematics.png")
    fi
done
tar -czf m12_10_1-workstation-review.tar.gz "${files[@]}"
du -h m12_10_1-workstation-review.tar.gz
```

Review the full all-line CSV and report before any freeze or M12.10.2 work. No previous atomic-physics qualification is rerun.


### Independent adaptive shielding and conservative ray traversal

**Version 0.6.10 candidate.** M12.10.1 accepted only within its demonstrated
adaptive-reference scope. The original full convergence gate remains NOT_MET.
Adaptive 32/64/128 reproduces Uniform128 within all previous tolerances; the
Uniform64 versus Uniform128 convergence failure remains recorded. The original
review archive is retained separately and authenticated in
`frozen-references/v0.6.10-M12.10.1/ACCEPTANCE.json`. Full historical run
directories are not included in the source package.

#### Implementation and scope

The emission partition is loaded from the actual accepted A128 workstation run:
131,069 leaves, native extensive moments, exact source exclusion, 33 transitions.
It is never reselected. Its REPORT.json must match the frozen bytes; geometry
and shielding file hashes are recorded and the original shielding state digest,
phase totals, leaf inventory, mask and volume are checked. The compact freeze
did not include geometry.npz, so its original byte identity cannot be checked
against that archive; retain the original workstation file.

Independent shielding moments are streamed from native cells to the historical
Uniform64 hydro moment table and restricted to the requested finest shield
scale (at most 64). This retains exact legacy Uniform8 seed order and conserves
phase volumes, mass, mass-weighted temperature numerator and momentum. Uniform8
reuses its converged state; no old PIE iteration or Uniform128 emission rerun.

At each refinement stage a local estimate of the photon-weighted absorbed
fraction is evaluated from the converged non-grey opacity, cell width and
maximum prospective child/parent density ratio. The second indicator is the
maximum absolute ionic-stage fraction jump across neighboring leaf faces.
A leaf is eligible if either indicator reaches its configured threshold.
Budgeted stable priority selects eligible splits, with a shared budget reserved
for subsequent levels; no artificial refinement of transparent regions.
Recompute the existing fixed-temperature H/He/O coupled solution after each
actual split stage. No child ionization is imputed as a final solution from
the parent. The default thresholds 0.02 and 0.05 are engineering indicators,
not guaranteed error estimators. A no-split result is explicitly reported.

For the source-to-emitter radiation, an integer finest-lattice owner map
(at most 64³ int32 entries) indexes the actual adaptive shielding leaves.
Trace each straight characteristic by sorted lattice-plane intersections
and integrate the ionic column over each interval. Coincident zero-length
intervals carry no material. This is an exact cellwise-constant column
integration for aligned dyadic leaves, not a new dense radiation solve.
An independent check compares the new traversal to the existing BVH center
rays for every shielding leaf. Spectral optical depth is
`tau = column @ sigma`; photon and energy group moments use the same
attenuation. A fixed set of 4096 source-to-target probes and 48 equal-weight
angular directions are retained in the diagnostic arrays. Discrete angular
absorption plus escape closes, but this is **not global volume-deposition
conservation**. The existing solver uses MPI cyclic target ownership, with
replicated states and spectra at final gathering. Completed adaptive stages
are checksummed and can be resumed; unfinished iterations within a stage
are recomputed. The new MPI fixture independently tests the existing
iteration-checkpoint pathway on the new mixed-level mesh.

The optional full-33 renderer uses exact source rays to each warm emitter,
rather than inheriting the shielding center attenuation. For the observer,
integrate the mixed-emitter attenuation analytically over longitudinal
shielding intervals for each aligned sky tile; this supports emitters spanning
several shielding cells. Three axial viewing directions, fixed 64³ observer
resolution, velocity tails and unprofiled power are retained. This changes
the previous emitter-center approximation even at Uniform8; render U8
with the new traversal once if comparing against adaptive shielding. No new
atomic rates, CX, secondary-ionization feedback, resonance/diffuse transfer,
thermal update or global volume coupling are implemented.

#### Workstation procedure

Run from the candidate root. Keep the original M12.10.1 A128 directory (with
REPORT.json, geometry.npz and shielding.npz) and the exact prepared inputs.
Adjust paths below to your actual location. Use a fresh output directory.
Uniform32 shielding-only can be more expensive (replicated spectral arrays,
many center rays); no Uniform128 emission run is requested.

```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1 MPLBACKEND=Agg
export OMP_NUM_THREADS=1 OMP_DYNAMIC=FALSE
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
set -o pipefail
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
INPUTS="$PWD/../chianti-tools-v0.6.9/bhw-uniform64-full33-inputs"
EMIT="$PWD/m12_10_1-a128"  # or previous candidate directory
test -f "$EMIT/geometry.npz" && test -f "$EMIT/shielding.npz"
python -m pytest -v tests/test_m12_10_2.py 2>&1 | tee m12_10_2-focused.log
python -u qualification/amr/qualify_m12_10_2_mpi.py \
    --library "$LIB" --atomic-root "$PWD/atomic" \
    --out-dir m12_10_2-fixture-serial 2>&1 | tee m12_10_2-fixture-serial.log
mpiexec -n 2 python -u qualification/amr/qualify_m12_10_2_mpi.py \
    --mpi --restart --reference m12_10_2-fixture-serial/result.npz \
    --library "$LIB" --atomic-root "$PWD/atomic" \
    --out-dir m12_10_2-fixture-mpi2 2>&1 | tee m12_10_2-fixture-mpi2.log
```

##### Shielding-only (no line emission or plots)

```bash
COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" --emission-reference "$EMIT"
        --chianti-root "$PWD/chianti" --atomic-root "$PWD/atomic" --library "$LIB")
run_shield() {
    local label="$1"; shift
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_10_2.py \
        "${COMMON[@]}" "$@" --out-dir "m12_10_2-$label" \
        2>&1 | tee "m12_10_2-$label.log"
}
run_shield u8 --shield-geometry uniform --shield-finest 8 &&
run_shield u16 --shield-geometry uniform --shield-finest 16 &&
run_shield a32 --shield-geometry adaptive --shield-finest 32 \
    --shield-max-leaves 8192 --tau-threshold 0.02 --front-threshold 0.05
```

If interrupted after a completed adaptive stage, rerun that same command with
`--resume` and identical controls and MPI size. If the original directory
already has a final REPORT.json, it is complete; do not resume it.

The bounded Uniform32 **shielding-only** reference is necessary for the
predeclared fine-mesh application convergence gate. It does not generate
emission, PV or moments. Run it after reviewing costs of the first three:

```bash
run_shield u32 --shield-geometry uniform --shield-finest 32
```

Optional higher adaptive shielding, not needed for the primary gate:

```bash
run_shield a64 --shield-geometry adaptive --shield-finest 64 \
    --shield-max-leaves 16384 --tau-threshold 0.02 --front-threshold 0.05
```

##### Convergence audit

```bash
python -u qualification/amr/qualify_m12_10_2.py \
    --uniform8 m12_10_2-u8 --uniform16 m12_10_2-u16 \
    --adaptive32 m12_10_2-a32 --uniform32 m12_10_2-u32 \
    --out-dir m12_10_2-audit 2>&1 | tee m12_10_2-audit.log
```

Omit Uniform32 if deferred; the gate becomes NOT_EVALUATED_NO_UNIFORM32.
Without a higher reference, no claim of application shielding convergence.
Optional `--adaptive64` adds a descriptive comparison. Proposed limits:
5% mean absolute transmission fraction difference (photon and energy
weighted; common probes and discrete directions), 0.1 weighted mean absolute
log(1+tau) difference, 0.05 maximum-stage volume-mean fraction difference and
0.05 HII front volume disagreement at threshold 0.5. The A32 result must
meet these limits vs Uniform32 and be nonworse than Uniform8 at each gated
metric, with a genuinely refined leaf partition smaller than Uniform32.
These numerical limits are declared before the run; do not relax them
after seeing results. If the source is nearly transparent and no cells
qualify, report no refinement needed for the chosen thresholds; this is
not a demonstration of adaptive improvement on this snapshot. Record
NOT_MET if the actual gate fails, without discarding useful diagnostics.
A zero or tiny transmitted/absorbed difference is not proof of independent
physical accuracy. Local maximum fraction differences are descriptive.

##### Selected full-33 endpoint rendering (only after reviewing shield results)

```bash
run_shield render-u8 --render-from "$PWD/m12_10_2-u8" --formats png &&
run_shield render-a32 --render-from "$PWD/m12_10_2-a32" --formats png
```

These two new renders use the same fixed A128 geometry and segment radiation
sampling, so the comparison isolates shielding. Optional `--save-ppv` keeps
sparse PPV cubes; the compact default retains PV, profiles and analytic
moments. Use a new audit output directory and add
`--render-uniform8 m12_10_2-render-u8 --render-adaptive32 m12_10_2-render-a32`
to the audit command, producing the all-line descriptive emission comparison.
Do not demand identical emission when shielding is deliberately changed.

##### Compact review

```bash
files=(m12_10_2-*.log)
for d in m12_10_2-{fixture-serial,fixture-mpi2,u8,u16,a32,u32,a64,render-u8,render-a32,audit,audit-render}; do
    if [[ -f "$d/REPORT.json" ]]; then
        files+=("$d/REPORT.json")
        for f in comparison.csv emission_comparison.csv selected_line_spectrum.csv velocity_profiles.npz; do
            [[ ! -f "$d/$f" ]] || files+=("$d/$f")
        done
        for f in SXV_z.png FeXXVI_Lyalpha1.png OIII_5007.png SXV_z_kinematics.png; do
            [[ ! -f "$d/figures/$f" ]] || files+=("$d/figures/$f")
        done
    fi
done
tar -czf m12_10_2-workstation-review.tar.gz "${files[@]}"
du -h m12_10_2-workstation-review.tar.gz
```

Keep diagnostics.npz, actual final/state.npz, stage checkpoints and full
emission arrays on the workstation; they are intentionally not in the compact
archive. Actual workstation qualification is pending. No previous accepted
campaign is replayed.


### Frequency-group refinement and spectral convergence

**v0.6.10 candidate, 2026-12-25.** M12.10.2 is accepted in its demonstrated scope by the maintainer. Its original adaptive-split gate remains NOT_MET: both adaptive configurations retained 512 leaves. The actual U8 reference report and checksums are frozen. No prior campaign is repeated.

#### Numerical design

Hold fixed A32/64/128 emission (131,069 leaves, maps at Uniform64) and Uniform8 shielding (512 leaves). The 64-group run reuses the frozen U8 state. Other grids independently solve fixed-temperature H/He/O PIE with existing direct attenuation and branch kernels. The all-element warm emitter consumes the local attenuated field one-way. All-element opacity feedback is M12.10.4, not this milestone.

The logarithmic PG1211 grids cover 13.6–13,600 eV. Retain full warm-layout subshell thresholds, H/He/O FS10 boundaries and all baseline edges.

| Requested | Actual |
|---:|---:|
| 64 | 486 |
| 128 | 550 |
| 256 | 678 |
| 512 | 934 |
| 1024 | 1446 |

Adaptive refinement inserts represented SED knots, then bisects intervals geometrically using 64 fixed interior pilot probes, 48 boundary directions and zero-column control. The indicator is the maximum normalized coarse-versus-two-half difference of transmitted/absorbed photon/energy contributions, ionic photoionization and primary electron kinetic excess rates. Normalize by each channel total, not tiny per-bin values. Choose largest indicators above tolerance, subject to added-group budget. Budget/tolerance stopping is reported, not a global accuracy guarantee.

For each group, exact integrals of the declared SED interpolant give Qg = integral L_E/(E eV_erg) dE and Lg = integral L_E dE. Existing midpoint opacity gives tau_g = sum_i N_i sigma_i(midpoint). Transmission and absorption are Qg exp(-tau_g) and Qg[-expm1(-tau_g)], with the same identity for Lg. Primary excess rates use shell thresholds and integrated photon and energy moments. Local FS10 modeled heat is bounded by primary kinetic power. This is not a global deposited-energy ledger, thermal equilibrium or applied secondary feedback.

The auditor reintegrates the same SED over the union of each pair of energy grids; attenuation is constant within each original interval. Report source-normalized transmitted spectral L1, maximum ray error, absorption-relative L1, absorbed fraction and closure. Also compare final local photo/adjacent/jump and primary excess rates stage-by-stage, modeled heat and primary power by volume, and H/He/O fractions. Exact-zero channels are recorded separately. Small absolute transmission error can coexist with large relative absorbed error.

#### Predeclared workstation gates

- Source and per-ray photon/energy closure; center-ray consistency; coupled residual <= 1e-7.
- Pairwise comparisons 256/512, 512/1024 and adaptive/1024: transmitted spectral L1 and worst ray <= 1% of incident, absorption-relative L1 <= 5%, rate channel and volume heat/primary-power L1 <= 3%, stage mean fraction absolute error <= 0.01; adaptive must perform real splits.
- Full-33 emission render pair 512/1024: intrinsic and directional emergent luminosity differences <= 5%; profile TV <= 2%; voxel, LOS and PV TV <= 5%; coverage difference and volume L1 <= 0.001; shared-support velocity centroid and dispersion RMS <= 20 km/s in all axes.
- Numerical conservation, bounded spectral and emergent convergence status reported separately. If configurations are omitted or a gate is not met, do not claim acceptance. Do not relax limits post hoc.

#### Local qualification

14 new tests PASS under Python 3.12 and 3.13. Independent 16-point Gauss–Legendre integration of restored H/He/O Verner kernels over 2048 log intervals plus exact thresholds and SED knots for three fixed ionic columns from 1e17 to 1e21 cm^-2 H I; shaped SED with sharp feature. Coarse 140, fixed fine 639, adaptive 207 groups. Adaptive improves all five aggregate quadrature errors in tighter-budget fixture; smaller budgets need not improve all signed integrals. Serial and two-rank local FS10 parity PASS. Actual PG1211 threshold counts checked. Manufactured fixed-column results, not coupled actual BHW convergence.

#### Workstation

See companion M12_10_3_WORKSTATION.md. Keep full prior A128 and U8 directories; compact review is not a restart checkpoint. New outputs independent. No Uniform128 emission sweep or prior qualification replay.


### Ten-element bound-free opacity and shielding feedback

Candidate, 2026-12-25. M12.10.3 accepted and frozen in its fixed A128/U8 scope. All four workstation conservation/spectral/emergent/integrated gates passed, including the 33-line audit. Earlier M12.10.1/2 scoped gates remain unchanged.

#### Frozen frequency-refinement evidence

64/128/256/512/1024 requested groups produced 486/550/678/934/1446 actual groups; adaptive 559. Fine 512/1024 maximum photo stage L1 = 5.922e-5, local modeled heat volume L1 = 4.072e-5, angular absorbed photon spectral L1 about 0.7%, and maximum intrinsic/emergent luminosity difference = 1.193e-4 (O III 4363). Max velocity centroid and dispersion RMS 0.000426 and 0.000531 km/s. All 33 have matched moment support. Workstation spectral runs 1.26–3.40 s (excluding emission), full render endpoints separately. Actual BHW weak absorption does not qualify global thermal or volume absorption balance.

#### Scientific scope and algorithm

Use exactly the ten priority elements H, He, C, N, O, Ne, Mg, Si, S, Fe (112 packed ionic stages). All stages contribute according to abundances and fractions, including bare nuclei with physically zero bound-free cross section. No opacity floor and no omission of metal ions. All cross sections are the existing restored Verner subshell data and existing Auger branching (explicit missing-shell single-ionization approximation).

For every group midpoint, local bound-free opacity is the sum of nH times abundance per H times ionic fraction times ion cross section. Direct long-characteristic optical depth is the path integral, evaluated from exact segment lengths and cell states. Positive additive element optical depths sum to the full optical depth. Both photon and energy moments use the same attenuation exp(-tau); absorption uses -expm1(-tau). No proportional species-absorbed energy attribution is asserted: the species ledger is optical depth, and a separate metal removal counterfactual evaluates the difference in absorbed fractions with unchanged ionic populations.

Keep the accepted A128 emission geometry, U8 shielding (512 cells), PG1211 SED and g512 spectral grid (934 groups). At the same hydro temperature and density as the M12.10.3 control:
1. Reuse the archived H/He/O center field; solve a one-way all-element state using its actual attenuated radiation.
2. Evaluate fixed-state all-element absorption and independent probe/boundary ray optical depths.
3. Iterate all ten ionic charge chains with the previous AMR direct-source solver (damped fixed point) and electron charge closure until final-state residual and fractional iteration change <= 1e-7, or fail after 512 iterations.
4. Audit 4096 interior and 48 boundary probes, all center rays, element/charge conservation, and photon/energy closure. Compare control/fixed, control/coupled, fixed/coupled using the exact same energy edges.
5. Render full-33 once from the converged all-element shielding and line-center opacity, retaining existing one-way warm emitter and residual CIE. Compare old g512 products without requiring small changes from adding physical opacity.

Rate policy: H/He/O retains exact previous temperature-specific extended rates. Metals reuse frozen 801-node table in its domain. Outside this domain, use explicitly counted approximate endpoint **coefficients** (not endpoint temperature or populations); complete D5e6e chains use previous DI/RR/HDR bridge above 1e8 K and D5e6e continuation above seam, capped at the previous limit. Incomplete chains (e.g. Fe when missing links) retain endpoint coefficients, not invented rates. Report per-element counts of table/endpoint/analytical/capped/bridge. No claim of qualified hot relativistic total rates. Primary-only branch preparation intentionally avoids FS10 deposition grids so exact g512 spectral edges remain matched. No secondaries, CX, diffuse field, thermal update, bound-bound, scattering or force changes. Full native self-consistent PIE is a v0.6.11 objective.

#### Qualification

11 focused tests PASS on Python 3.12 and 3.13. Manufactured metal-enhanced thick fixture with actual restored Verner/Auger and numerical positive electron-rate stress coefficients (not astrophysical metal-rate validation) PASS serial and MPI2. 205 iterations, maximum optical depth 305.29, max metal contribution 37.60, chemical relative error 2.22e-15, electron-charge error 4.65e-16, per-ray moment closure 1.11e-16, residual 4.98e-8. Outputs of both ranks checked against serial. Actual BHW feedback and full-33 sensitivity pending.

Workstation gate: complete state/element inventories, chemical and charge relative error <= 2e-10, stationarity and iterate change <= 1e-7, per-ray moment closure <= 2e-12, independent center optical depth consistency <= 2e-10, conserved full-33 product ledgers. Differences from H/He/O are reported as new-model sensitivity, not convergence failure; no arbitrary cap on physical metal effect. The compact archive cannot independently recompute full maps/columns, so full local diagnostics and prior checkpoint must be retained.


### Velocity-dependent bound-bound absorption

#### Direct transfer

This milestone extends the accepted M12.9.2/4/5 and M12.10.4 direct
bound-free and Voigt kernels. No previous rate or transfer kernel is changed.
For each ordered conservative AMR ray segment, the direct solution is

$$
I_{\nu,\mathrm{out}}=I_{\nu,\mathrm{in}}e^{-\tau_\nu}
 + j_\nu\Delta s\,\frac{1-e^{-\tau_\nu}}{\tau_\nu},
\qquad
\tau_\nu=(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})\Delta s .
$$

The factor tends to one as optical depth tends to zero. The application
uses zero local emissivity for transmitted central-source absorption.
The formal path routine also accepts explicitly supplied segment-integrated
emissivity in matching radiation units. It does not infer an emission source
function, scatter removed photons into the beam, or couple the solution back
to the ions or temperature. Removed direct-beam energy is not necessarily
gas heating.

For a transition with positive oscillator strength and explicit lower and
upper level densities,

$$
\kappa_\nu^{\rm bb}=\frac{\pi e^2}{m_ec}f_{lu}
 (n_l-n_u g_l/g_u)\,\frac{\Re[w(x+ia)]}{\sqrt{\pi}\Delta\nu_D},
\quad
x=\frac{\nu-\nu_c}{\Delta\nu_D},\quad
a=\frac{\Gamma}{4\pi\Delta\nu_D}.
$$

Here the ray direction points from source to observer, so
$\nu_c=\nu_0(1+\boldsymbol{v}\cdot\hat{\boldsymbol{n}}/c)$ and
$\Delta\nu_D=\nu_0 b/c$ with $b^2=2k_BT/m+b_{\rm turb}^2$.
The turbulent parameter is the Gaussian 1/e velocity width, not the
one-dimensional RMS (multiply RMS by sqrt(2)). The Lorentz damping rate is
the sum of the pinned CHIANTI WGFA radiative downward rates from the upper
and lower levels, excluding collisions and additional broadening.
Only positive published vacuum wavelengths shorter than 2000 Angstrom,
positive oscillator strengths, and supported level weights are accepted
from the pinned files. A strongest-ground-component selection is not a
doublet or blend. Fixed fractional level occupations must sum to at most one;
stimulated emission is included, inversion rejected. The explicit
ground-state approximation places all ions in the lower level (ground
transition only), not statistical equilibrium.

#### Spectral integration

All supplied bound-free thresholds are preserved and the energy grid also
resolves local shifted Voigt cores and logarithmic wings. Grouped incident
photon and energy moments are integrated exactly from the existing SED.
The opacities use group geometric midpoints, so independent frequency
convergence is required; broadening and shifts are not a group-averaged
cross section. With zero local source, the normalized line transmission is
$\exp(-\sum\tau_{\rm bb})$ relative to the bound-free continuum, even if the
direct continuum becomes very weak. Equivalent widths use actual nonuniform
energy and wavelength widths and the declared finite window. They are not
extrapolated to infinite wings.

#### Scope

The inherited first-order nonrelativistic scope is $|v|,b\leq0.01c$;
unsupported velocity/level states produce a missing-path length and NaN
combined spectrum instead of transparent substitutions. Bound-free opacity
remains evaluated in the lab frame as in M12.10.4. No bound-bound population
feedback, collisional damping, relativistic line shifts, resonant scattering
or frequency redistribution is claimed. The last two remain M12.13.
The new BHW preview uses accepted U8 mass-weighted velocities and fixed
ion populations, not resolved native velocities or emission mesh values.
It is optional, not a full-33 emission or full native calculation.

#### Qualification

Run the focused suite and the qualification script documented in
qualification/amr/M12_10_5_WORKSTATION.md. Five independent continuous
quadrature fixtures test thin static, saturated static, mixed-AMR moving,
reverse-moving, and synthetic EUV line plus physical Verner continuum.
The actual CHIANTI smoke uses H I and Fe XXVI ground absorption components,
with fixed prescribed ionic columns, and checks the pinned source files.


## Appendix D. BlackHoleWeather and Superwind application records

These detailed methods and historical qualification procedures retain the original numerical scope and evidence. Milestone identifiers in commands, paths and provenance are intentional; historical candidate or pending language refers to the original stage, not a new requirement. See the current scientific scope inventory for accepted and deferred gates. No previous campaign is required to run the reproducible examples.


### BlackHoleWeather and Superwind application pilots

This integration candidate uses the accepted M12.9.1–5 geometry, direct
frequency-dependent transfer, fixed-temperature charge balance and observer
emission machinery. It is not a new atomic-data development campaign.
Existing v0.6.8 full-33-line maps and spectra remain frozen; this is a
different reduced calculation, not a replacement nor a parity claim.

#### Shared physical scope

H, He and O, same gas temperature and density for CIE, optically thin PIE,
and self-consistent **direct** PIE. Uses legacy electron fits and the existing
Verner/subshell Auger backend (missing branches explicitly adjacent-single);
secondary and CX feedback are disabled for a matched branch-only comparison.
An external H/He/O electron table may be provided using the M12.9.3 NPZ schema.
The legacy pilot guard is 10^4–10^8 K; outside it, supply a table with physical
support or explicitly pass `--allow-legacy-outside` for an **unqualified**
legacy approximation evaluated at original T. There is no clipping, masking
of absorbing cells, or hidden zero-opacity replacement. Actual extreme
temperature conditioning may still fail; do not treat that as PASS.

For an isotropic point source each target has group flux
`F_g=L_g exp(-tau_g)/(4*pi*r^2)`, with charge-dependent bound-free opacity
and center-ray optical depth. BHW uses mass-weighted cell averages and
replicated MPI geometry with distributed target rays. Six axial angular
rays audit discrete escape, not an all-sky integral convergence claim.
The spherical superwind uses causal shell transport with the accepted radial
backend, preserving a contiguous inward-to-outward prefix and the full-sphere
geometry; an outer prefix face is not the full simulation escape surface.
Compared archived fractions are projected to H/He/O only.

Absorptive force is `sum_g kappa_g F_g/c` for the BHW target-center field,
and exact shell-integrated absorbed radial luminosity divided by volume and c
for superwind. The separate Thomson-band diagnostic is `ne sigma_T sum F_g/c`
within the M12.9.5 low-energy, cold-electron gate. It is not added to the PIE
opacity or claimed as total radiation force. The BHW +z representative
pencil additionally uses the existing direct beam first-interaction
absorption/Thomson force kernel at normalized incident flux. Unsupported
groups stay masked. No diffuse/scattered feedback, line driving, Compton,
hydro update or polarization is claimed.

Actual observer example uses the existing O III 5007 truncated CEL provider;
manufactured fixtures are explicitly labeled and not an atomic benchmark.
BHW uses one axial projection and archived nonuniform support semantics;
superwind uses annular Gauss quadrature in b², exact geometric path lengths,
piecewise-constant state and midpoint line-of-sight projected radial velocity.
The finite spectral window is not tail-renormalized. Power, support, intrinsic
and emergent products are saved independently; unsupported coefficients
and relativistic velocities remain identified rather than converted to zero.
The superwind annular PV is impact parameter versus velocity, not a slit PV.
No full 33-line emission or resonance-scattering map is claimed.

#### Workstation

Run the focused qualifier from the package root:
```bash
python -u qualification/amr/qualify_m12_9_6.py --library "$LIB" \
  --out-dir m12_9_6-workstation --formats png pdf
```

Actual BHW, start 8³ on eight ranks:
```bash
mpiexec -n 8 python -u examples/m12_9_6_applications.py --application bhw \
  --snapshot "$SNAP" --chianti-root "$PWD/chianti" --library "$LIB" \
  --n 8 --groups 64 --mpi --out-dir m12_9_6-bhw8 --formats png pdf
```
For the actual BHW temperature range, use `--electron-table` when available;
`--allow-legacy-outside` explicitly denotes a nonqualified approximation.
Start with 8³ and increase resolution only after reviewing evidence.

Actual spherical superwind:
```bash
python -u examples/m12_9_6_applications.py --application superwind \
  --prim "$PRIM" --uov "$UOV" --input "$ATHINPUT" --abundance "$ABUND" \
  --sed "$STELLAR_SED" --chianti-root "$PWD/chianti" --library "$LIB" \
  --shells 32 --groups 64 --out-dir m12_9_6-superwind32 --formats png pdf
```
Use the archived paired benchmark configuration and fixed Starburst99
stellar source; unsupported configurations are rejected by the existing
reader. No substitution of the AGN template for the stellar source.

Products: REPORT.json, plasma_rt.npz, line.npz, ionization, continuum/force,
velocity profile and PV figures, and BHW moment maps in the requested
formats. The source group band can be changed explicitly. The default
13.6–13600 eV excludes nonionizing stellar photons; it is not a bolometric
force. Actual BHW and superwind raw snapshots were not available in the
development environment. Both application fixtures pass; actual application
review, resolution/angle convergence and scope acceptance remain pending.

#### BHW rate-policy correction

The original workstation fixture qualification passed all five focused tests;
the actual BHW8 snapshot stopped before charge balance because temperatures
fell outside the legacy pilot interval. No RT result was produced. For
actual applications, explicitly add `--extended-rates` to reuse the pinned
D5e6e/f private approximate rate data. The five saved regime codes in
`plasma_rt.npz` and counts in REPORT.json distinguish unchanged legacy
pilot (0), cold legacy evaluation (1), hot legacy DI/RR/HDR-only bridge
(2), D5e6e analytical rates (3) and above-limit endpoint rate coefficients (4).
The boundary at 1e9 K is the existing approximate model seam; above 1e10 K,
only rate coefficients use the model endpoint, not hydrodynamic temperatures
or populations. This new PIE coefficient bridge is an explicitly approximate
integration, not a qualified relativistic CIE/PIE model. LDR polynomials are
not evaluated in hot rows. The strict pilot and external table remain
available; the choices are mutually exclusive. Line emission and scattering
retain their own support masks. Seven focused local tests pass, including
mixed-temperature direct PIE and exact legacy-pilot parity. Actual snapshot
replay remains required.


### Bounded BlackHoleWeather full-33 application

This bounded integration is scientifically accepted and frozen on actual workstation evidence. The accepted v0.6.8 full-33 reference and M12.9.1–6 source-scoped evidence remain immutable.

#### Workstation scope and algorithm

Stream the original native snapshot once into 64³ Cartesian bins with disjoint cold ($<10^4$ K), warm ($10^4$–$10^8$ K), and hot ($>10^8$ K) extensive volume, mass, mass-temperature and momentum. Recover phase temperatures and velocities from the conserved moments. For adaptive emission, begin with 32³ cells and split source-intersecting cells first, then mixed-phase/high octant mass contrast cells up to a requested leaf budget (default 131072; actual leaf count is a multiple of seven above the base 32768). Finest adaptive leaves are 64³ scale; this is not native-level refinement. Uniform and adaptive observer grids both use 64³, with conservative volume/area redistribution. Both use the same shielding mesh, not independently refined shielding.

The default 8³ shielding mesh uses the M12.9.6 extended H/He/O coupled direct PIE solving at original coarse hydro temperature; 64 requested photon groups plus aligned thresholds, not 64 actual groups. At emission leaf center, use the containing coarse-cell optical depth as an approximation, with geometric dilution at the actual leaf center. Warm phase full-layout branch-only fixed-temperature equilibrium uses the original 801-node rate table and Auger transition kernels, without CX or FS10 secondary feedback. Cold/hot phases use the accepted D5e6e/f residual CIE integration (including documented endpoint approximations). Reuse all 33 existing line coefficients, source-domain recovery, and nearest-node fallbacks only for missing line support. Exclude source-intersecting emission leaves, preserve missing support and distinguish calculated zero, and never fill unknown data with fabricated zeros. High-density or source exclusions can still leave gray/partial coverage. No temperature clipping is applied to hydro states.

For an observer at the positive coordinate axis, each emitter uses a piecewise constant coarse H/He/O bound-free coefficient at the line center. The slab attenuation factor is exp(-tau_fore)*(1-exp(-tau_cell))/tau_cell, with exact unit limit at zero optical depth. This is not Doppler-dependent line opacity or diffuse/resonant scattering. Intrinsic slices and emergent LOS maps therefore measure different quantities; report intrinsic and directional isotropic-equivalent power. The PPV bins integrate Gaussian thermal broadening at fixed temperatures, with exact tails, analytic moments, and explicitly unprofiled kinematic power above 0.05c. PPV velocities use recession convention (-velocity along +axis). Unprofiled power remains in the projected intensity and selected-line spectrum, not kinematic moments.

#### Workstation commands

Use previously generated full-33 direct inputs (bhw-uniform64-full33-inputs), original snapshot, restored atomic and CHIANTI roots and ordinary radial RT library. No old H4 input regeneration needed. Set single-thread BLAS/OpenMP and PYTHONPATH as before. Use separate fresh output directories. First run compact PPV (PV, moments, profiles and tails without large full cubes), then optionally rerun without --compact-ppv for sparse thermal cubes. Measured end-to-end workstation times are 207.914 s (Uniform64) and 171.306 s (adaptive). 8³ vs 64³ shielding reduces coupled target count by 512, not a claimed total runtime speedup.

    make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
    python -m pytest -v tests/test_m12_9_7.py
    SNAP="$PWD/../high_turb_large_jet_10lev/snapshot_high_turb_02080.rhdf"
    INPUTS="$PWD/bhw-uniform64-full33-inputs"
    LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
    REF="$PWD/bhw-uniform64-full33-mpi8-integrated/extended_selected_line_spectrum.csv"
    COMMON=(--snapshot "$SNAP" --inputs "$INPUTS" --atomic-root "$PWD/atomic" --chianti-root "$PWD/chianti" --library "$LIB" --shield-side 8 --groups 64 --compact-ppv --formats png pdf)
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_9_7.py "${COMMON[@]}" --geometry uniform --reference-spectrum "$REF" --out-dir m12_9_7-bhw64-uniform
    mpiexec -n 8 python -u examples/bhw_uniform64/run_m12_9_7.py "${COMMON[@]}" --geometry adaptive --max-leaves 131072 --reference-spectrum m12_9_7-bhw64-uniform/selected_line_spectrum.csv --out-dir m12_9_7-bhw64-adaptive
    python qualification/amr/qualify_m12_9_7.py --uniform m12_9_7-bhw64-uniform --adaptive m12_9_7-bhw64-adaptive --out m12_9_7-workstation-audit.json

Omit --reference-spectrum if the old CSV is unavailable. The comparison is descriptive; different phase averaging, coarse shielding and ionic physics scope preclude exact parity. The MPI output audit checks conservation, 33-line identity, PV and profile/moment marginals, common inputs and geometry budget. Review morphology, coverage, reported wall time and approximate components before freezing. Native-scale all-element coupled RT and spatial convergence are future qualification steps, not required workstation gates here.

#### Local integration evidence

Six new focused tests pass. Actual restored Verner/Auger data yield 486 aligned groups and 144 upward jumps with 64 requested groups. A small manufactured full-layout electron-rate fixture using those kernels and coarse H/He/O shielding passes, not an actual full-33 run. A synthetic adaptive S XV z power field produces mapped attenuation, both PV orientations, moments, sparse PPV and explicit unprofiled power with verified closure. No new atomic rate fits or atomic qualification.


#### Workstation acceptance and scoped integrated freeze (2026-12-25)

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
Fe XXVI Lyα $\approx 1.85$% recovery. Previous v0.6.8 and M12.9.1–6 references
untouched; superwind identity limitation retained. No native-level
all-element RT, diffuse scattering coupling or absolute atomic validation
claimed. Public distribution qualification remains separate.


## Appendix E. Observer transport, spectra and diffuse-source feasibility

These detailed methods and historical qualification procedures retain the original numerical scope and evidence. Milestone identifiers in commands, paths and provenance are intentional; historical candidate or pending language refers to the original stage, not a new requirement. See the current scientific scope inventory for accepted and deferred gates. No previous campaign is required to run the reproducible examples.


### Native and adaptive observer transfer

**Accepted: implementation, focused manufactured and physical workstation direct observer gates PASS.** M12.12.1 is accepted and frozen.
No earlier scientific campaign has been rerun. All previous frozen
references are byte-identical to the preceding source candidate.

#### Ordered direct transfer

For a constant cell segment of length ds, angle-integrated local power
density j and total extinction alpha = alpha_BF + alpha_BB + alpha_scat,
the per-channel directional intensity obeys

$$
 I_{out}=I_{in}e^{-\tau}+\frac{j\,ds}{4\pi}\phi(\tau),\qquad
 \tau=\alpha ds,\quad \phi(\tau)=\frac{1-e^{-\tau}}{\tau}.
$$

Use the continuous limit phi(0)=1 and stable expm1/small-tau series. The
emitted plus incident ledger is partitioned into outgoing and directional
removed energy. Each class receives the fraction alpha_k/alpha of the
segment removal, including internally emitted photons. Foreground has
a separate three-mechanism screen exactly once after material. Prescribed
source functions can supply j=4 pi alpha S; independent local emissivity
is not replaced by a fitted source function. Boundary and local emission
are transported separately. BB and scattering-out removal are **not**
thermal absorption, and even BF removal is not an energy deposition ledger.

The new observer layer preserves known positive partial free-free contributions.
If requested source support is incomplete, strict intensity is unknown.
If extinction is incomplete, incoming and local known contributions through
that segment have only a zero lower bound; later well-supported emission is
retained. NaN strict budgets remain distinct from known zero. No imputed
opacity, diffuse source, stimulated population change or resonant redistribution.

#### Geometry and channels

Exact Cartesian dyadic leaves, no projected averaging of opacity.
Split each axial pixel at all intersecting leaf-face footprints and integrate
ordered subrays with exact area weights. Independent clipped-volume and
intrinsic-power integrals must close to 2e-12. A computational subray and
output size cap rejects excessive jobs; no geometry is silently dropped.
Reference march is used in both modes; native mode uses the existing C++ BVH
path kernel, not a new native march. Six axis/sign views are directional
samples, not a quadrature over solid angle or global escaping luminosity.

The intrinsic bridge accepts 33 exclusive line powers plus independent
free-free band powers (never combined powers, which would double count).
Line code >0 is known; FF 2 retains partial known emission but is incomplete.
The selected line-coefficient path provenance is retained in the original
frozen raw shards.

The physical adapter authenticates exact report bytes, source and stage
geometry hashes, each original raw emission/stage shard, source IDs,
temperatures, H densities, volume, mass, line identities and total powers.
The fixed plasma uses packed converged ionic fractions with no normalization
or re-solve. BF coefficients are computed with unchanged pinned Verner V95
subshell cross sections at static line-energy nodes. FF is an explicitly
opt-in grey diagnostic at the geometric mean of each original band, **not**
frequency-resolved integration or an accurate thick broadband prediction.
The physical driver excludes BB and scattering-out; static BB at explicit
energy nodes is supported from declared noninverted level populations and
explicit transition/width data with ion-density bounds. No inference of
excited level densities from ionic fractions. Velocity-dependent synthesis,
frequency convergence and physical BB blending belong to M12.12.3/4.

#### Qualification

| Gate | Status |
|---|---|
| Analytic uniform slab, tau=0 to 2000, emission and boundary closure | PASS |
| Ordered source/extinction reversal, prescribed source function and screen once | PASS |
| BF/BB/scattering-out mechanism partition; no heating claim | PASS |
| Unknown opacity/source/foreground, positive partial source | PASS |
| Mixed-level clipped footprints, refinement, vacuum and unresolved opacity | PASS |
| Static explicit BB line-center/width and ion-bound checks | PASS |
| Pinned native BF and native/reference BVH parity | PASS |
| 33+3 bridge, support and no double counting | PASS |
| Manufactured 64 and 512-row adapter end-to-end; tampered shard rejected | PASS |
| Original physical 64/512 raw emission SHA verification and six axial BF-only/grey-FF observer runs | PASS — workstation |
| Velocity-dependent full profiles and accurate broad-band transfer | DEFERRED |

Twelve focused unittest cases pass with a newly built unchanged native
backend. Manufactured end-to-end fixture uses synthetic hydrogen-only plasma
and synthetic powers (not a physical BHW result). It mimics only input shape
and authentication contract. Workstation output maps are independently
audited by qualification/amr/qualify_m12_12_2.py.

#### Scope and subsequent development

Actual 512-leaf input has only level-zero leaves within its retained box;
mixed-level adaptive gate is manufactured. No full simulation or globally
self-consistent 3D transfer, physical BB population coupling, scattering
redistribution, photon-count detector output, frequency convergence, or
new scaling claims. Following scoped workstation acceptance, M12.12.3 adds
velocity-sensitive transfer on common observer paths.

#### Accepted workstation record

12/12 tests, two physical models, six views each, 36 channels; maximum relative closure 9.2172e-16 / 5.2398e-16. Frozen compact evidence: `frozen-references/v0.6.12-M12.12.2/`. Raw maps audited on workstation; not included in compact archive.


### Velocity-dependent line synthesis, absorption, continuum and blending

**Accepted: 12/12 focused tests and physical workstation window gate PASS.**
M12.12.2 is accepted and frozen without rerunning M12.12.1/2. Its original
compact receipt is preserved with exact report and manifest identities.
The 12 workstation tests, 64/512 cell results (six directions each), 36
channels, zero missing volume in the qualified scope and maximum
relative energy closure 9.2172e-16 / 5.2398e-16 were independently
checked at report level. The original raw map hashes were audited on
the workstation; the compact receipt does not contain those raw maps.
The manifest matches the supplied candidate (1667 entries), not an
independent workstation source scan.

#### Velocity-resolved sources and common paths

For fixed atom/ion identity with rest energy E0 and bulk velocity v, use
the first-order Doppler center E_c = E0(1 + v dot n / c), where n points
toward the observer, so positive projection blueshifts. The Gaussian
Doppler b is sqrt(2 k_B T/m + b_turb^2), with turbulent b a 1/e width,
not one-dimensional RMS (b_turb = sqrt(2) sigma_turb). The energy
standard deviation is E0 b/(sqrt(2)c). The integrated power in any
finite bin is the Gaussian CDF difference times the exclusive
M12.12.1 line power; no renormalization. Below/above-window tails and
known intrinsic power with unresolved placement are separate ledgers.
Unsupported velocity or width is not silently replaced by a static
profile. The nonrelativistic domain is |v|, b <= 0.01 c. The normalized
energy profile conserves the supplied angle-integrated energy; no
Doppler boosting or relativistic emissivity transformation is claimed.

Each emission line and independent continuum source is a separate
tracer on the *same* energy boundaries, direction, mesh and ordered
observer segments. Coefficients are repeated across tracers, not
summed repeatedly: every tracer sees the same total extinction.
The combined spectrum is the sum of the individually transported
tracers; this treats overlapping line emission and absorption without
serially applying overlapping emission profiles. The boundary spectrum
is inserted once, not once per line. Exact grid/direction identity is
validated by SpectralExtinction. Mechanism-separated energy ledgers
reuse the M12.12.2 formal integration. Unknown opacity retains its
conservative bound; strict completeness propagates independently.
Memory is bounded by a four-million cell/tracer/group entry cap and
existing projected subray/output budgets. No new native spectral march.

#### Continuum and opacity

Free-free sources use the same pinned Sutherland Gaunt table and
nonrelativistic e-ion model as M12.12.1, integrated independently over
the actual energy groups (no grey band redistribution). Known partial
contributions remain partial. Charge is derived from the immutable
local population, T above 1e8 K is unavailable in this branch, and
no free-bound, two-photon, relativistic or other continuum is fabricated.

BB opacity uses explicit noninverted lower/upper populations, ion
density bounds, pinned transition identities and Voigt broadening.
The code validates duplicate transitions and resolves Gaussian cores
with a bounded refinement grid. Midpoint opacity is a group
approximation; saturated cores, Voigt wings, and within-bin emitted
profile/opacity covariance require further frequency-convergence
qualification. V95 BF is evaluated at threshold-aligned stationary
group nodes. In this milestone continuum BF/FF are stationary-frame
approximations; only line positions and widths use bulk velocity.
Scattering-out is not thermal absorption, BB removal has no resonant
redistribution, and no BB-induced population update is asserted.

Finite-window EW uses sum[(1 - I/I_cont) dE], or the corresponding
positive wavelength interval HC(1/E_lo - 1/E_hi). The continuum
control must be on exactly the same window, path/footprints and
observer direction; it excludes BB and line emissivity. Absorption
is positive, emission negative. Unavailable or zero continuum is
explicitly undefined; no extrapolated EW or tails.

#### Scoped physical workstation pilot

Original legacy64 retained box has **no velocities**; use explicit static
control. Original native512 stage retains raw AthenaPK-derived
BlackHoleWeather member velocities in km/s, authenticated by the exact
stage receipt and shard SHA, row IDs and coordinates. No default
invented velocity or rescan. Explicit turbulent b defaults to zero;
no implicit use of uncertain subgrid dispersion.

Three finite windows, two signed x directions per model:
S II doublet (1.80–1.90 eV), O VIII 18.97 A (635–675 eV), and Fe K six
qualified selected Fe XXV/XXVI lines (6500–7100 eV). The O VIII window
includes a pinned positive ground-level CHIANTI transition with the
explicit all-ion ground-level population approximation; other windows
are BF only. Other discrete lines are not included; this is a selected
window pilot, not a complete 33-line observed spectrum. All 33 line
identities are checked in a manufactured independent-tracer regression.
There is no incident physical background in these runs; local FF is
the continuum control. Actual foreground/incident use is exercised in
manufactured tests. The physical driver authenticates both frozen
milestone identities, then uses retained intrinsic powers and local ionic
state without re-solving or rebuilding the accepted emissivity tables.
A partial physical result must be recorded as such, never promoted
silently to a complete qualification.

#### Qualification

| Focused gate | Status |
|---|---|
| Exact Gaussian source bin/tail and thermal/turbulent b | PASS |
| Moving sign, line identity, all 33 distinct tracers | PASS |
| Common-path blending and boundary inserted once | PASS |
| Ordered emission, foreground and extinction partition | PASS |
| Explicit moving Voigt/Gaussian BB and ion-density bounds | PASS |
| Core-grid refinement, finite-window EW and selected fixture convergence | PASS |
| Unknown velocity/source/opacity and strict versus known support | PASS |
| Reintegrated constant-Gaunt fixture, temperature-cap support and hash | PASS |
| Native velocity stage provenance and tamper rejection; native window adapter with pinned BF, manufactured FF/BB and reference/native geometry parity | PASS |
| Actual legacy static and native velocity-dependent finite windows | PASS — workstation |

M12.12.4 remains separate: PPV/PV, analytic moments, angular/aperture
sampling, instrument response, independent spatial and frequency
convergence. No full native simulation, globally coupled diffuse PIE,
scattering redistribution, or modified thermal/ionic populations.

#### Accepted workstation record

All 12 windows complete; 1668/1696 groups, zero tails/unresolved, maximum direct closure 7.446674216402627e-16 / 1.0907808363793659e-15. Frozen compact report and manifest identities in `frozen-references/v0.6.12-M12.12.3/`. Raw windows audited on workstation.


### PPV/PV, analytic moments, sampling and conservative response

**v0.6.12 scoped freeze: 13/13 focused tests, 3/3 centroid regression tests, both physical runs and corrected workstation audit PASS.**

M12.12.3 is accepted and frozen. The original workstation compact receipt,
manifest and two report byte identities are preserved under
`frozen-references/v0.6.12-M12.12.3/`. All 1,685 source entries matched.
Twelve selected physical windows were complete (1,668/1,696 groups in
legacy64/native512), with maximum direct energy closure 7.45e-16/1.09e-15
and zero reported unresolved or outside-window line power. The compact
reports were independently checked; raw NPZ products were checked on the
workstation. No M12.12.1, M12.12.2 or M12.12.3 qualification is rerun.

#### Product convention

Reuse the fixed-state, direction-dependent spectral sources and exact
ordered observer segments from M12.12.3. The two sky dimensions are
vertical, horizontal in ascending transverse Cartesian axes; the third
axis of a single line product is recession velocity in km/s:

$$
v_{\rm rec}=c(1-E/E_0).
$$

Positive recession velocity redshifts. Values are bin- and pixel-integrated
directional energy (erg/s/sr), not surface brightness or isotropic
luminosity. Reverse the energy bins for each identified line to retain
ascending velocity. A PPV is the **individual local emission tracer**,
not continuum-subtracted blended flux or resonant redistribution. PV
cuts are exact integrated spatial marginals (not per-width densities).
The field-integrated profile equals either PV marginal, and its velocity
integral equals the spatial moment-0 sum. Continuum and the boundary
source are combined exactly once for energy spectra; optional far-field
flux is directional power divided by distance squared. Unknown spectra
retain the nonnegative known lower contribution and an independent
completeness mask, not imputed zero or renormalized profiles.

#### Analytic and grouped moments

For each line and exact clipped axial pixel, let P_i be the accepted
angle-integrated local power in the pixel divided by 4pi, u_i the
recession velocity, and sigma_i=b_i/sqrt(2). Accumulate additive intrinsic
moments separately:

$$
L=\sum_i P_i,\quad M=\sum_i P_i u_i,\quad
Q=\sum_i P_i u_i^2,\quad S=\sum_i P_i\sigma_i^2.
$$

The full intrinsic centroid is M/L and the full dispersion is the
square root of (Q+S)/L - (M/L)^2 (computed locally with a stable
centered variance). A complete zero-power centroid/dispersion is
undefined. Full moments are not the moments after attenuation.
The Gaussian integral in each finite selected energy bin, the two
out-of-window tails, and known unresolved power remain separate,
with full power conservation. Validate the supplied velocity, thermal
width and rest-line identities against the actual grouped source, not
merely total power.

For attenuated finite grouped PPV, compute moments of the explicitly
piecewise-uniform distribution within each velocity channel: first
moment uses bin center, second includes width squared / 12. The model
is not an exact sub-bin reconstruction and cannot extrapolate
unobserved spectral tails. Full intrinsic analytic versus grouped
intrinsic moment parity is tested in broad windows with zero
representable tails; differences in centroid and standard deviation
are bounded by the maximum velocity bin width. For partial support
centroid and dispersion are undefined, not lower bounds.

#### Independent spatial, frequency and directional sampling

* Axial observer footprints: exact clipped subrays, no pre-averaging
  of opacity. Compare 2x2 and 4x4 at the SAME energy boundaries, sum
  the fine pixels into the coarse pixels. Compare a rectangular
  aperture aligned with a subset of the 4x4 grid against a separately
  retraced exact clipped aperture. Fractional pixel overlap on
  post-processed maps assumes uniform brightness in each pixel; use
  retracing for exact non-aligned pre-response apertures.
* Frequency: fix the 4x4 observer grid, insert midpoints in the base
  threshold- and BB-core-aligned grid, recompute source and extinction,
  and conservatively regroup to precisely the original boundaries.
  Measure component-wise relative L1 spectral error both on the field-integrated spectrum and on the entire spatial/spectral cube
  sum(abs(fine_regrouped-coarse))/sum(abs(coarse)), with zero/zero
  defined as zero. Tolerance 0.5% for the scoped pair; a larger
  difference reports PARTIAL rather than adjusting the tolerance.
  Pair agreement is not global frequency convergence.
* Angular: six axial directions (equal 4pi/6 solid-angle weights) are
  explicit coarse quadrature diagnostics. Two antipodal oblique
  directions +/- (1,2,3)/sqrt(14) use centered orthographic projected
  bounds, ordered rays, and bounded 2x/4x subpixel midpoint quadrature
  on a 4x4 map. Keep the actual sampled volume, signed volume error,
  directional powers and change under footprint refinement; no
  volume rescaling. Oblique estimates are not added to the six
  directions with ad-hoc weights. Report weighted luminosity estimate,
  directional min/max and angular completeness; no demonstrated
  angular convergence of the physical integral.

#### Conservative idealized response

Use nonnegative Gaussian bin-transfer probabilities integrated over a
uniform input bin. Zero width uses exact overlap. Apply energy LSF,
horizontal PSF, then vertical PSF to pixel/bin-integrated powers; no
periodic wrapping or renormalization. The two low/high energy losses
are computed first, then horizontal losses from retained energy, then
vertical losses from retained energy AND horizontal field. These
losses are disjoint, so retained + all six side losses equals original
power independently for each component. Retain strict mask propagation
through any numerically positive transfer coefficient. The final
rectangular aperture is measured after response; its complement is
separate from off-grid losses. This is idealized energy redistribution,
not a calibrated effective area, photon response or Poisson count
model. Physical pilot uses PSF sigma 0.3 fine pixel width and LSF sigma
one base energy group width, not an instrument-specific choice.

#### Focused qualification

| Gate | Status |
|---|---|
| PPV/PV identity, marginals, moments and absolute flux conventions | PASS |
| Exact full intrinsic moments, finite-window tails, mismatched velocity rejection | PASS |
| Thin intrinsic grouped moment convergence | PASS |
| Strict unknown support and zero-power moment semantics | PASS |
| Axial nested maps, retraced aperture parity | PASS |
| Nonuniform rebin, response disjoint losses, aperture and mask checks | PASS |
| Oblique finite footprint refinement without renormalization | PASS |
| Angular weights and incomplete sample handling | PASS |
| Native/reference axial and oblique product parity | PASS |
| Native manufactured window integration with pinned BF and synthetic Gaunt table; independent manufactured raw-product audit | PASS |
| Actual legacy64 and native512 three-window products with separate spatial/frequency checks, O VIII angular diagnostics | PASS workstation |

Physical workstation uses the original authenticated intrinsic and
native velocity stage. Legacy64 is explicit static control. Selected
S II doublet, O VIII and Fe K windows retain the same fixed-state
model and O VIII ground-level BB approximation as M12.12.3. Both
input identities and old original-line powers are checked. One +x view
per window gets full PPV, 2x2/4x4 spatial refinement, independent
nested frequency pair, response and aperture. O VIII adds six axial
and two oblique direction diagnostics. All raw output files remain
on workstation; a new audit verifies raw hashes and independently
recomputes marginals, moments, grouped convergence and response
ledgers. The compact review contains source scan, test log, physical
reports and angular JSON, not raw arrays.

This adds new observables, not a new ionization/thermal solution, native
spectral march, all-line physical opacity, diffuse scattering or
broadband angular/frequency convergence. M12.12.5 remains bounded
manufactured diffuse/source-term feasibility; M12.12.6 is scalability
and scoped release.

#### Final workstation acceptance


**Accepted and frozen (2026-12-27).** Original physical 64/512-cell reports and angular
receipts are byte-identical in both submissions. Original source scan
1,704 entries and corrected 1,706-entry manifest match. Thirteen focused
tests, three centroid regression tests and the corrected independent
raw-product workstation audit PASS.

The correction uses abs(sum(P v)/sum(P) - stored centroid) <= 2e-12
times sum(P abs(v))/sum(P); zero-power centroids remain undefined.
Power, dispersion, spatial, frequency, and response gates are unchanged.
No physical runs were repeated. Both compact receipts are preserved,
including the initial audit failure for provenance.

| Metric | legacy64 | strong8 |
|---|---:|---:|
| Cells | 64 | 512 |
| Windows | 3 | 3 |
| Max relative spatial L1 | 2.6133357664e-17 | 1.0161838549e-16 |
| Max relative frequency L1 | 5.9427714225e-06 | 2.6348857375e-05 |
| Max audited response closure | 4.2024428612e-16 | 4.9842921600e-16 |
| Max scaled centroid difference | 1.9121457054e-16 | 1.0248785184e-15 |

Actual raw NPZ files are retained on workstation, not this compact receipt.
Six axial directions and two antipodal oblique directions are diagnostic
sampling only, not a demonstrated converged angular quadrature. The
instrument operator is idealized. No new local PIE, diffuse feedback or
resonant redistribution claims are made.


### Bounded diffuse/source-term feasibility

**v0.6.12 scoped freeze: 10/10 focused tests and five manufactured audit cases PASS locally and on workstation.**

M12.12.1–M12.12.4 remain accepted. The M12.12.4 frozen 1,719-entry
manifest was checked before development; no previous scientific campaign
was run. No external atomic data or BHW/superwind simulation are needed
for this milestone. The existing static scattering-slab interface and
direct observer/PIE machinery are unchanged.

#### Conservative axial source operator

The opt-in module is chianti_tools.rt.diffuse_source, exported through
chianti_tools.rt. AxialDiffuseOperator constructs six signed Cartesian
directions with weights 4 pi / 6. Unique transverse leaf faces and domain
faces partition each projection into disjoint rectangular tubes. A
midpoint axial ray trace through a tube is exact for its interior ordering.
Vacuum holes contribute zero opacity/emissivity. For a direction, tube
area times positive leaf chord length is the actual sampled material volume.
The sum equals each leaf volume separately for all six directions; no
volume rescaling. The coarse angular quadrature is not angular convergence.

The implementation uses group-integrated powers (erg/s), with a prescribed
nonnegative emissivity q in erg/s/cm^3/group. The initial independent
source P_i = q_i V_i. A boundary intensity in erg/s/cm^2/sr/group is
uniform across each inward face, and is used only in order zero.
For a tube of area A crossing cell i over length ds, the directional
source share is P_i A ds / (6 V_i). Boundary power is I_in A (4 pi/6).
The two supplied nonnegative coefficients a and s in cm^-1 are exclusively
true removal by absorption and explicitly declared same-group elastic
scattering, respectively. They are not inferred from BB or BF line tables.

For each segment and group, define optical depth and escape factor:

$$
\tau=(a+s)\Delta l, \qquad
\phi=\frac{1-e^{-\tau}}{\tau},\qquad \phi(0)=1.
$$

For incoming tube power U and its cell source share E, the formal solution
and collision power are

$$
U_{\rm out}=U e^{-\tau}+E\phi,
\qquad
D=U(1-e^{-\tau})+E(1-\phi).
$$

Partition D by a/(a+s) and s/(a+s); a+s=0 produces no collision.
Small-depth loss factors use expm1 and a series; thick attenuation is
evaluated with a log-product when needed. The implementation checks
finite representability and positive tube/source support. Cell transport
ledgers account for all incoming, outgoing, source, absorbed and scattered
powers. They close at a 2e-12 relative tolerance. Summing across directions
and spatial tubes produces cell powers and escaping directional power
(integrated over its assigned solid angle, not per sr).

#### Finite source iteration

The source expansion starts from independent local emissivity and the
boundary incident field. Later generations contain only the previous
elastic collision power in each cell and group, emitted isotropically.
No additional primary or boundary power is introduced. Groups do not
exchange energy. This is a finite Neumann expansion in the specified
discrete geometry, not an accelerated Lambda solver.

After N transported generations, per group:

$$
P_{\rm primary}+P_{\rm boundary}
= P_{\rm escape}^{(N)}+P_{\rm abs}^{(N)}+P_{\rm pending}^{(N)}.
$$

The last term is the next, *untransported* source generation. Cumulative
scattering event power is diagnostic only, may exceed external input,
and is never added to the external energy budget. The absorbed quantity
is a manufactured true-absorption diagnostic, not an applied gas heating
rate. No term is fed to the equilibrium or thermal solver.

The stopping rule compares pending total to tolerance times original
external input, independently for each group. Zero-input fully supported
groups have zero pending fraction. BOUNDED_TOLERANCE means the residual
power budget meets the requested tolerance on this coarse fixed operator.
BOUNDED_TRUNCATION is valid finite-order accounting but does not imply
that the unresolved diffuse contribution is negligible. Unknown groups
are entirely NaN in all power outputs; their completeness and convergence
flags are false, and the overall status is INCOMPLETE_SUPPORT. No
unsupported coefficient or emission is silently treated as zero.

The default controls are six axial directions, 8192 tubes, 200000
segments, 64 MiB estimated working storage, 64 transport orders and
1e-8 residual-power tolerance. The tube geometry can grow as the product
of unique transverse faces. Bounds reject expensive cases prior to or
during assembly; the memory estimate is not measured RSS and excludes
existing mesh/interpreter allocations. No scalable physical campaign or
native C++ implementation is implied.

#### API

Example of manufactured isotropic elastic scattering in a unit cube:

```python
from chianti_tools.rt import (
    LeafMesh, CellField, ObserverSources,
    AxialDiffuseOperator, bounded_diffuse_source,
)

mesh = LeafMesh.uniform([0, 0, 0], [1, 1, 1], [1, 1, 1])
src = ObserverSources(mesh, ("g0",), [[1.0]], [[True]], "manufactured")
geo = AxialDiffuseOperator(mesh)
result = bounded_diffuse_source(
    geo, src, CellField(mesh, [[0.0]]), CellField(mesh, [[3.0]]),
    max_orders=7, tolerance=1e-12,
)
# BOUNDED_TRUNCATION; explicitly retain pending_cell_power.
```

Return arrays preserve input cell and group order. Primary escape is a
subset of total escape, never an additional term; the caller must not sum
them. Each history row contains emitted, boundary, escaped, absorbed and
pending power. The next row's emitted power equals the previous pending
power. A boundary row after the first must be zero.

#### Qualification

The focused tests require independent closed-form one-cell absorption and
elastic geometric-series solutions, two-cell dense linear algebra,
mixed absorption/scattering, boundary exactly once, independent energy
groups, adaptive and vacuum geometry, zero-power/unknown support,
unchanged inputs, and resource/validation limits.

The audit additionally reconstructs all five per-order ledger columns
and cumulative budgets without a physical checkpoint. In the two unit-cell
dense reference, the encounter matrix H has diagonal 1-phi_i and off-diagonal
phi_j(1-exp(-tau_i))/6 for adjacent cells. The isotropic elastic operator
is K_ij=(s_i/(a_i+s_i)) H_ij. The full emitted vector is independently
computed as (I-K)^(-1) P. Compare absorption, cumulative elastic event
power and total escape with the bounded expansion.

| Fixture | Orders | Max cumulative relative closure |
|---|---:|---:|
| Transparent/thin/thick true absorption | 1 | 1.1102230e-16 |
| Elastic deliberate truncation | 7 | 6.9388939e-17 |
| Elastic residual tolerance | 73 | 4.0450053e-16 |
| Two-cell dense reference | 45 | 9.1035311e-17 |
| Adaptive two-group boundary | 36 | 5.0529596e-16 |

Seven-order elastic pending fraction 0.06952043158255287 matches the
analytic geometric series; pure elastic absorption is identically zero.
At 73 orders the residual fraction is 8.41176397083024e-13. Two-cell
relative escaped-power difference from the dense reference is
5.657307745846409e-14. The adaptive fixture has nine leaves, 32 tubes,
64 segments and independent group pending fractions 5.293041e-19 and
7.086746e-12 (requested tolerance 1e-11).

#### Scope boundary

These are manufactured source-term feasibility tests only. No claim of
physical electron or resonance scattering, polarization, frequency
redistribution, diffuse recombination transfer, angular convergence,
global native 3D PIE, gas energy feedback, calibrated instrument response,
or production-scale performance. The currently qualified direct observer
products are unchanged. M12.12.6 is the scalable observer integration and
scoped release gate.

#### Final workstation acceptance


**Accepted and frozen — manufactured bounded diffuse/source-term feasibility.**
The workstation source scan reports 1,727 entries; the submitted manifest
matches the delivered candidate and every entry has been independently
checked against the private source tree. The previous M12.12.4 manifest
and acceptance hashes also match. Ten focused tests and five manufactured
cases PASS. The submitted group-wise external input, escaped, absorbed,
and pending power ledgers were independently checked without replaying
any scientific campaign.

| Case | Orders | Status | Max cumulative relative closure |
|---|---:|---|---:|
| Transparent/thin/thick | 1 | BOUNDED_TOLERANCE | 1.1102230e-16 |
| Elastic finite truncation | 7 | BOUNDED_TRUNCATION | 6.9388939e-17 |
| Elastic tolerance | 73 | BOUNDED_TOLERANCE | 4.0450053e-16 |
| Two-cell dense reference | 45 | BOUNDED_TOLERANCE | 9.1035311e-17 |
| Adaptive two-group boundary | 36 | BOUNDED_TOLERANCE | 5.0529596e-16 |

The deliberate seven-order test retains 0.06952043158 of the initial
input as pending power. At 73 orders the remaining fraction is
8.41176397e-13; both elastic cases have zero true absorption.
Two-cell escaped-power relative discrepancy is 5.65730775e-14.
Adaptive pending fractions are 5.29304103e-19 and 7.08674555e-12.
The largest reported local, generation and cumulative closure errors
are below the 2e-12 gate. All results reproduce the local reported
values. The exact workstation evidence is retained in this directory.

The opt-in six-axial-direction operator is only manufactured feasibility.
Neither globally self-consistent diffuse PIE, resonant redistribution,
angular convergence, nor production-scale diffuse transport is claimed.
No direct observer or PIE input, implementation or previous frozen
reference was modified. M12.12.6 remains the scoped scalable observer
integration and release gate.


### Bounded native direct observer integration

The opt-in `chianti_tools.rt.stream_observer_map` operator integrates a fixed
local emissivity and a fixed extinction field along exact Cartesian axial
observer paths. It accepts the existing `ObserverSources` and
`ObserverExtinction` types or direction-matched `SpectralSources` and
`SpectralExtinction`. Build the native C++17/OpenMP RT library before use.
The existing observer interfaces remain unchanged.

Within each pixel, transverse leaf faces subdivide the footprint into
rectangles; a midpoint ray has exact piecewise-constant leaf ordering
throughout its rectangle. Batched native path tracing and the formal
solution accumulate area-weighted directional powers. In each cell, with
total extinction depth `tau`, the boundary/local incoming intensity is
transmitted by `exp(-tau)` and the independent source is multiplied by
`-expm1(-tau)/tau` (unity at zero depth). BF, selected BB and scattering-out
removal are separately accounted; the latter is not thermal deposition.
No source component duplicates the incident continuum.

```python
from chianti_tools.rt import LeafIndex, stream_observer_map

result = stream_observer_map(
    LeafIndex(mesh), sources, extinction, h_edges_cm, v_edges_cm,
    axis=0, sign=1, library="path/to/libctrt.so",
    threads=2, ray_batch=32, max_bytes=128 * 1024**2,
    retain_maps=True,
)
```

The inputs above are constructed using the existing observer interfaces.
Returned known powers, strict support masks and mechanism-resolved ledgers
retain boundary and local source identities separately. For spectral
inputs the map axes are vertical pixel, horizontal pixel, boundary/local,
component and energy group. Pass this map to `line_ppv` or `field_spectrum`
as appropriate. Set `retain_maps=False` for a field-integrated ledger
without a spatial cube. The caller-owned mesh, Python index, source and
opacity fields remain in memory; the budget is an estimate of operator-owned
arrays/index and bounded native ray workspace, not a whole-process RSS limit.
An infeasible budget or unsupported input raises an error rather than
silently reducing coverage.

The native path is currently limited to exact axial direct transport.
It does not support a foreground screen, sampled oblique directions,
frequency redistribution, diffuse reinjection, thermal deposition
by scattering-out, or updates of ionic populations. Use established
observer interfaces for previously qualified foreground and oblique
diagnostics. Neither this operator nor a passing prescribed-grey scaling
test establishes full-native 3D radiative transfer.
