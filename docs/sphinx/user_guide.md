# chianti-tools user guide

`chianti-tools` reads raw CHIANTI atomic data, solves compact n-level atoms,
computes collisionally excited line (CEL) and recombination-line (RL)
emissivities, and provides PyNeb/pyEQUIB-style diagnostics, validation examples,
extinction utilities, X-ray helpers, and classical ICF post-processing.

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

The `chianti_tools.rc` module uses AtomNeb/rc2atomneb-style ASCII/TEXT
recombination data.  Download it with:

```python
ct.download_rc()
# or
rc.download_rc()
```

The large Storey et al. (2017) O II recombination-line file `OIIlines_ABC` is optional and is not downloaded by the normal `download_rc()` call.  This keeps the standard recombination-data download lightweight.  Download the O II file explicitly when you need the SSB17 O II ORL data:

```python
ct.download_rc_oii()
# or
rc.download_rc_oii()
```

By default, the file is written to `rc_data/rc_o_iii_SSB17/OIIlines_ABC`.  The source file is the CDS/VizieR VI/150 table at `https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC`.  The reader prefers the full `OIIlines_ABC` file over any short `OIIlines_ABC.txt` parser-test fixture; if the full file is missing in an interactive session, it can prompt to download it with `download_rc_oii()`.

### 1.4 Datapath file and environment variables

Downloaded data roots are saved in the package `datapath` file so later imports
can find them automatically.  The default locations are:

```text
chianti-tools/chianti
chianti-tools/rc_data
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

The generic script writes `diagnostic_grid_plot.png`, `diagnostic_grid_plot.eps`,
`diagnostic_grid_overlay.png`, and `diagnostic_grid_overlay.eps` (see
{numref}`fig-diagnostic-grid-plot` and {numref}`fig-diagnostic-grid-overlay`).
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

Oxygen one-zone photoionization-equilibrium fractions for O I--O IX from `examples/o_pie_ion_fractions_plot.py`. The top panel shows the ion fractions versus `log U` for `T_e=10000 K`, `n_e=1000 cm^-3`, and `T_{\rm eff}=100000 K`. The bottom panel shows the same ion fractions versus `T_{\rm eff}` for `T_e=10000 K`, `n_e=1000 cm^-3`, and `log U=-3`.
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

The script writes `extinction_law_plot.png` and `extinction_law_plot.eps`
(see {numref}`fig-extinction-law-plot`).

```{figure} ../generated/extinction_law_plot.png
:name: fig-extinction-law-plot
:width: 82%

Selected extinction laws plotted as `X(lambda) = A(lambda) / E(B-V)` by `examples/extinction_law_plot.py`.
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

### BlackHoleWeather multiresolution export (M11.1, v0.5.0)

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

### Unified SMR/AMR cells (M11.2, v0.5.1)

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

### Global AMR leaf-cell geometry and conservation (M11.3, v0.5.2)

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

### Simulation readers and physical plasma state (M10.1–M10.2)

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

### CIE volumetric line emissivity (M10.3)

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

### Emission maps and luminosities (M10.4)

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
### Velocity-resolved synthetic observations (M10.5)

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

### Advanced viewing geometry and IFU diagnostics (M10.6)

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

### Instrumental response and detector sampling (M10.7)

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

### FITS/WCS synthetic observations (M10.8)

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

### Spatial region selection (M10.9)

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

### Physical plasma filtering (M10.10)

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


### M10.11 — Region-aware scientific validation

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

### Conservative multiresolution projection (M11.4, v0.5.3)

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

### Chunk-based and out-of-core processing (M11.5, v0.5.4)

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

### Multiresolution PV, PPV and IFU synthesis (M11.6, v0.5.5)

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
### Multiphase plasma filtering and temperature support (M11.7, v0.5.6)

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

### Multi-line CIE caching and optimization (M11.8, v0.5.7)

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



### Native AMR synthesis acceleration and publication figures (M11.9, v0.5.8)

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

### M11.10 (v0.5.9): emissivity-weighted phase diagrams and kinematics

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


### M11.11 (v0.5.10): BlackHoleWeather scientific closure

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

### M12.1 — Atomic data and native RT foundation (v0.6.0)

The corrected v0.5.10 release is the frozen CIE reference. M12 develops a
standalone C++17/OpenMP RT library, with post-processing of existing
simulation snapshots as the first application. M12.1 provides an explicit
atomic-data coverage audit, charge-state layout and supplied plasma/radiation
interfaces, and a native ABI. It **does not yet solve RT, PIE or thermal
balance**. Existing CIE and nebular PIE functions are unchanged.

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp rt OPENMP=1
python examples/rt_state_example.py
python qualification/rt/audit_m12_1.py --out m12_1_audit.json
```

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

The audit flags missing exact rates without substitution: for the ten
priority elements, 20 RR transitions are missing (Si, S, Fe). Verner total
and subshell fits also have potentially large transition discrepancies.
The optional `--chianti-root` records rate-file coverage and compares
legacy-fit CIE fractions at CHIANTI table nodes; it does not independently
calculate all CHIANTI rates. The production rate-selection policy remains
open. See `qualification/rt/M12_1_STATUS.md` for the audit and limitations.

The opt-in library is not yet bundled as a qualified runtime binary in
portable wheels. To link it from standalone C++ (no Athena or Python):

```bash
make -C src/chianti_tools/cpp rt-static OPENMP=0
c++ -std=c++17 -I src/chianti_tools/cpp examples/rt_native_example.cpp \
    src/chianti_tools/cpp/libctrt.a -o /tmp/ct_rt_example
/tmp/ct_rt_example
```

## 9. Validation and Benchmarks

Long benchmark interpretation is kept in `docs/validation_report.md`.  The user
guide only lists how to run each optional example.

### 9.1 ChiantiPy benchmark

Requires ChiantiPy and a full uncleaned CHIANTI tree:

```bash
export XUVTOP=/path/to/full/CHIANTI_11.0.2_database
python examples/benchmark_chiantipy.py
```

### 9.2 PyNeb benchmark

The PyNeb benchmark compares selected ionic quantities and emissivity-style outputs against PyNeb using the configured atomic data. It is useful for checking conventions and for identifying differences caused by using different collision strengths or transition probabilities.

```bash
export XUVTOP=/path/to/CHIANTI_database
python examples/benchmark_pyneb.py
```

### 9.3 pyEQUIB benchmark

The pyEQUIB benchmark is intended for AtomNeb-style validation. Point the example at the pyEQUIB AtomNeb data directory so that the comparison uses the same external files expected by that package.

```bash
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
```

### 9.4 AtomDB/APEC benchmark

The AtomDB/APEC benchmark is optional and requires a local AtomDB/PyAtomDB installation. It compares CHIANTI line-only X-ray coefficients with APEC/CIE line-list or band-integrated products without making AtomDB a core dependency.

```bash
export ATOMDB=/path/to/atomdb
python examples/benchmark_atomdb.py
```

### 9.5 XSTAR wavelength benchmark

The XSTAR benchmark uses bundled CSV line lists to check wavelength and transition identification for selected O VII and O VIII lines. It is not an absolute emissivity benchmark because the XSTAR output used here is model-context dependent rather than a local coefficient table.

```bash
python examples/benchmark_xstar.py
```

### 9.6 Cloudy line-ratio benchmark

The Cloudy benchmark compares robust line ratios, such as [O III] ratios and H alpha/H beta, against bundled Cloudy output tables. Differences should be interpreted in the context of Cloudy's model physics and the CHIANTI version embedded in the Cloudy run.

```bash
python examples/benchmark_cloudy.py
```

### 9.7 Validation caveats: atomic-data differences

External packages use different atomic databases and physical assumptions.
Benchmarks validate line-ratio scale, wavelength matching, unit conventions, and
bookkeeping; exact equality is not always expected.

## 10. Observational Line Tables

The first observation-table workflow supports real CDS/VizieR emission-line lists such as `table4.dat` from Danehkar (2021, ApJS, 257, 58).  The reader keeps the original observational information, but it also adds analysis-friendly fields such as CHIANTI-style ion names, compact line labels, line classifications, and blend flags.  The output is a lightweight `LineTable`, which behaves like a list of dictionaries and therefore does not require pandas.

### 10.1 Reading a CDS/VizieR line table

Use `read_line_table(..., format="cds")` for the pipe-delimited `table4.dat` file.  The parser normalizes columns such as `F(lambda)`, `I(lambda)`, wavelength, ion label, multiplet, lower/upper terms, and statistical weights.

```python
import chianti_tools as ct

tab = ct.read_line_table("table4.dat", format="cds", readme="ReadMe")
print(len(tab))
print(tab.object_names[:5])
```

Each row contains original columns and derived columns.  For example, `[O III] 5006.84` is converted into `ion="o_iii"`, `line_label="O3_5007A"`, and `line_kind="CEL"`.  Hydrogen rows such as `H 4` are treated as H I lines and become labels such as `H1_4861A`.

### 10.2 Selecting one object

Large CDS tables often contain many nebulae or several apertures for the same nebula.  Use `select_object(...)` to work on one object before computing ratios or abundances.

```python
pb6 = ct.select_object(tab, name="PB 6")
# or
pb6 = ct.select_object(tab, png="PNG278.8+04.9")
```

The selected table remains a `LineTable`, so it can be passed directly to the line-intensity and line-ratio helpers.

### 10.3 Compact line labels

Compact labels make observational tables easier to connect to existing CHIANTI-style calculations.  The label parser is intentionally simple and covers common optical and infrared line notation.

```python
ct.parse_line_label("O3_5007A")
ct.parse_line_label("Ne3_15.5um")
ct.make_line_label("[N II]", 6583.50)
ct.make_line_label("H 4", 4861.33)
```

The parser returns the element, ion stage, CHIANTI-style ion name, wavelength, and unit.  The generated labels are useful when extracting intensities or writing compact ratio expressions.

### 10.4 Line intensities and ratios from tables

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

### 10.5 Blend handling

The CDS table marks blended rows with `*`.  The reader records these rows with `is_blend=True` and stores `blend_parent_index` when the blend belongs to the previous measured line.  This prevents blank blended components from being accidentally treated as independent measurements.

```python
for row in pb6:
    if row["is_blend"]:
        print(row["line_label"], "is blended with row", row["blend_parent_index"])
```

Future abundance-table helpers can use these blend flags to combine or skip blended features consistently.

## 11. Examples

### 11.1 Basic examples

These examples cover data setup, root discovery, direct CHIANTI readers, AtomNeb-compatible collision data, and simple wavelength discovery. They are good first checks after installing the package or changing the local CHIANTI data path.

```bash
python examples/download_data.py
python examples/roots_and_available_data.py
python examples/read_o3.py
python examples/atomneb_compatible_omij.py
python examples/cel_wavelengths.py
```

### 11.2 Diagnostic and abundance examples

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

### 11.3 Recombination-line examples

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

### 11.4 Extinction examples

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


### 11.5 Plotting examples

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

### 11.6 Benchmark examples

Benchmark examples are optional QA scripts for users who have the corresponding external packages or data installed. They are not required for normal `chianti-tools` calculations, but they help validate units, wavelength matching, and expected atomic-data differences.

```bash
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
python examples/benchmark_atomdb.py
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

## 12. API Reference Summary

### 12.1 chianti_tools top-level CEL API

The top-level namespace exposes the user-facing CEL reader, solver, diagnostic, wavelength-matching, and grid helpers. Very low-level parser and container utilities are intentionally kept internal or module-scoped so the public namespace remains focused on analysis workflows.

```text
read_elj, read_aij, read_omij
calc_populations, calc_crit_density, calc_emissivity
calc_temperature, calc_density, calc_abundance, print_ionic
get_wavelengths, get_energies, match_wavelength, match_wave_ratio
list_diagnostics, get_diagnostic, list_lines, get_line
calc_cross_temden, calc_emissivity_grid, calc_ratio_grid
```

### 12.2 chianti_tools.rc

The `rc` module contains recombination-data readers, emissivity and abundance calculators, and wavelength/energy discovery utilities for supported recombination ions. Most user scripts should call these high-level functions rather than reading the raw rc tables directly.

```text
H I, He I, He II, and heavy-element recombination emissivities and abundances;
RL wavelength and energy helpers; generic calc_emiss_rl/calc_abund_rl dispatchers.
```

Common wavelength/energy helper names include `get_h_i_wavelengths`, `available_h_i_wavelengths`, `get_h_i_energies`, `available_h_i_energies`, `get_he_i_wavelengths`, `available_he_i_wavelengths`, `get_he_i_energies`, `available_he_i_energies`, `get_he_ii_wavelengths`, `available_he_ii_wavelengths`, `get_he_ii_energies`, `available_he_ii_energies`, `get_rl_wavelengths`, `available_rl_wavelengths`, `get_rl_energies`, and `available_rl_energies`. The `available_*` forms are aliases of the corresponding `get_*` forms.

### 12.3 chianti_tools.obs

The `obs` module contains lightweight observational emission-line-table helpers.  They are designed to read real CDS/VizieR line lists, normalize columns, parse line labels, select objects, and compute line ratios before calling the existing diagnostic and abundance functions.

```text
LineTable, read_line_table, read_cds_line_table, select_object
parse_line_label, make_line_label, classify_line
get_line_intensity, calc_line_ratio_from_table
```

### 12.4 chianti_tools.ext

The `ext` module groups reddening laws, `c(Hbeta)` estimators, and dereddening helpers. The API distinguishes relative H beta-normalized intensities from absolute observed fluxes because the correction formula differs by a factor of `1 + f(lambda)`.

```text
Extinction laws, c(Hβ) from Balmer decrement, c(Hβ) from radio/Hβ, and
relative/absolute dereddening helpers.
```

`ext.c_hbeta_from_radio(...)` is an alias for `ext.c_hbeta_from_radio_hbeta(...)`. `ext.deredden_intensity(...)` is an alias-style convenience wrapper around `ext.apply_extinction_correction(...)`, whose `relative=True` mode is for Hβ-normalized line intensities and whose `relative=False` mode is for absolute observed fluxes. Use `ext.list_ext_laws()` to list the supported public extinction-law names. `GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, and `LMC` are the public laws; duplicate `IRAF_*` aliases are intentionally omitted from the public API. The public `SMC` and `LMC` curves are the smooth chianti-tools SMC/LMC-style curves, not the jagged pyEQUIB/IRAF tabulated SMC/LMC variants.

### 12.5 chianti_tools.icf

The `icf` module performs classical PN ionization-correction post-processing after ionic abundances have been measured. It returns structured result objects so scripts can report both the corrected abundance and the selected ICF branch.

```text
Classical PN ICF helpers, total elemental abundances, abundance ratios, and ADFs.
```

### 12.6 chianti_tools.xray

The `xray` module provides lightweight utilities for line-window selection, band integration, CHIANTI line coefficients, optional AtomDB/APEC comparisons, and volume-emissivity scaling. These helpers are designed for post-processing and validation rather than replacing a full X-ray plasma-code backend.

```text
X-ray wavelength/energy conversion, line-window masks, band parsing, band sums,
binned-spectrum integration, CHIANTI and AtomDB/APEC volume-emissivity scaling,
transition matching, and coronal direct-excitation fallback helpers.
```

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

The package intentionally keeps heavy optional comparisons in `examples/` and `docs/validation/`.  ChiantiPy, PyNeb, pyEQUIB, AtomDB/PyAtomDB, XSTAR, and Cloudy are not required by the core package.  Their benchmark examples validate units, line matching, and physical scale against external tools while keeping the installed package lightweight.

## Appendix B. Full versus Minimal Data Philosophy

`chianti-tools` only needs a compact subset of CHIANTI files for the current CEL calculations: level files, radiative transition files, and collision-strength files such as `.elvlc`, `.wgfa`, `.scups`, and `.splups`.  A cleaned/minimal database is therefore enough for most `chianti-tools` CEL examples and diagnostics.

Some external tools need a full uncleaned CHIANTI database.  In particular, `examples/benchmark_chiantipy.py` requires a full ChiantiPy-compatible database through `XUVTOP`, including auxiliary files such as ionization-potential and abundance tables.  Do not point ChiantiPy at a cleaned/minimal `chianti-tools` database unless those extra files are still present.

The saved `datapath` file is used only to remember local CHIANTI and `rc_data` roots for convenience.  Examples should not normally call `ct.set_root(...)` or `rc.set_rc_root(...)` unless the user intentionally wants to override the saved data paths for that Python process.



### Compiled Monte Carlo diagnostic entry points

The public Python API uses `error_method="mc"`.  When `diag_solver="cpp_fast"` is selected, the optional C++ backend uses `ct_solve_temperature_mc` and `ct_solve_density_mc` internally.  When `diag_solver="f90_fast"` is selected, the optional Fortran90 backend uses `ct_f90_solve_temperature_mc` and `ct_f90_solve_density_mc` internally.


In v0.2.05, coupled cross Te--ne Monte Carlo diagnostics use compiled backend loops when `diag_solver="cpp"`, `diag_solver="cpp_fast"`, `diag_solver="f90"`, or `diag_solver="f90_fast"` is selected.  The C++ symbol is `ct_solve_cross_temden_mc`; the Fortran90 symbol is `ct_f90_solve_cross_temden_mc`.  The pure-Python `diag_solver="equib"` path remains the reference/debug implementation.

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


### M12.2 — SEDs and radiation sources (v0.6.1)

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
sed = rt.SED.from_shape("pg1211_spectrum.dat", format="nu_nuFnu",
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
atomic quadrature and native cross-section kernels are described in M12.3 below.
The point source returns the M12.1 `RadiationField` convention using
$Q_g/(4\pi r^2)$; singular source positions raise rather than silently soften.
Thin $U=Q_{\rm H}/(4\pi r^2n_{\rm H}c)$ and $\xi=L_{1-1000\,\rm Ryd}/(n_{\rm H}r^2)$
use explicit hydrogen density; thresholds and xi band are configurable.
These are not attenuated radiation, equilibrium solutions, or native transport.
Python handles source preparation once per source; per-cell spectral RT and
atomic rates are introduced in M12.3; transport remains future work. For large snapshots use bounded
chunks rather than constructing an all-cell radiation array.

Run `examples/rt_sed_example.py` or `qualification/rt/qualify_m12_2.py --sed-dir /path/to/sed`.
Actual astrophysical spectra remain private qualification references; the public
package contains synthetic tests. Missing CHIANTI rate coverage remains open
for M12.3–M12.4; no legacy SED-dependent PIE tables are production atomic data.

### M12.3 — Native opacity and spectral rates (v0.6.2)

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
sed = rt.SED.from_shape("pg1211_spectrum.dat", format="nu_nuFnu",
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

```bash
python qualification/rt/restore_chianti_rates.py --chianti-root ./chianti \
    --out chianti_rate_inventory.json
python qualification/rt/restore_chianti_rates.py --chianti-root ./chianti \
    --source-root /path/to/full/chianti --out restore_plan.json
python qualification/rt/restore_chianti_rates.py --chianti-root ./chianti \
    --source-root /path/to/full/chianti --apply --out restored_rates.json
```

The restore operation copies only missing files; it checks version and existing
bytes before any copy and refuses conflicts. Full ChiantiPy comparisons require
an uncleaned external database, not merely the restored subset. The optional
`qualification/rt/compare_chianti_rates.py` evaluates available DI+EA/RR/DR
rates using external ChiantiPy and records failures/unsupported entries rather
than converting them to zeros. The modern rate diagnostics remain unqualified
locally because the full CHIANTI database and ChiantiPy are unavailable. No
modern coefficient is silently substituted into the frozen CIE or PIE solver.
See `qualification/rt/M12_3_STATUS.md` and `examples/rt_spectral_example.py`.


### CHIANTI Zenodo download migration

CHIANTI downloads now use version-specific Zenodo records (concept DOI [10.5281/zenodo.25104155](https://doi.org/10.5281/zenodo.25104155)). The `latest` alias queries Zenodo concept record 25104155 dynamically; explicit versions and major aliases remain pinned. The default is qualified CHIANTI `11.0.2`; request `latest` explicitly to discover newer, unqualified releases. Archive size and checksum are verified against the REST API before extraction. The complete database is preserved by default (`clean=False`); `clean=True` explicitly opts into reduction. Older version aliases such as `10.1` and `6.01` remain supported.

### M12.4 — Fixed-temperature combined equilibrium (v0.6.3 candidate)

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

See `qualification/rt/M12_4_STATUS.md` for numerical and external qualification commands. The candidate does not establish production atomic-rate parity, complete Auger coverage, or self-consistent secondary feedback. Existing M11 CIE and M12.3 spectral algorithms are unchanged.

### M12.4 electron-rate provider comparison

Prepare a source-independent `ElectronRateTable` once per temperature grid and reuse it for all cells. Both `LegacyElectronRates` and `ChiantiElectronRates` use the same bounded interpolation and native equilibrium solver. CHIANTI 11.0.2 is the intended production default after raw-fit parity qualification; no implicit provider selection or unqualified raw-rate acceptance is added here.

```python
legacy = rt.LegacyElectronRates("atomic")
print(legacy.coverage(layout))
# Complete legacy RR coverage is required unless an explicit supplement is supplied.
legacy_table = legacy.prepare_table(layout, temperatures, rr_supplement=rates)
```

The optional `rr_supplement` fills only missing exact RR stages from a named evaluated `ElectronRateTable` (not the already available legacy fits). The resulting provenance records the four source hashes, missing fits and supplement identity. This hybrid is not a fully independent legacy database. Historical missing DR fits raise by default; `missing_dr="historical_zero"` explicitly reproduces their omission. The old fit-based CIE solver is unchanged; these fits are not newly validated over an extended temperature range.

The provisional raw DI reader now defaults to nonnegative spline evaluation (`di_negative="clip"`) and reports negative samples and integrated DI changes in `di_diagnostics`. The `signed_reference` option is for parity diagnosis only; `error` retains strict rejection. The physical parity gate remains unchanged at 1% above 1e-80 cm3/s. See `qualification/rt/qualify_m12_4_rates.py --di-negative clip` and `qualification/rt/compare_m12_4_providers.py`. The latter compares CIE, stellar and AGN equilibrium using identical spectral fields and measures prepared-table lookup separately from preparation and solve time. No source-dependent coefficients are cached. Independent supplementary RR data, modern DR validation, broader temperature coverage and self-consistent secondary feedback remain unfinished.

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

### M12.4h: Energy-dependent secondary-electron deposition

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

The zero and single-channel policies are explicit diagnostic approximations. Group cross sections are constant at midpoints; deposited energy per electron is approximated by a linear endpoint function integrated using photon and energy moments. Channel powers at 14 x nodes are reused in feedback. The output-size limit defaults to 256 MiB; process bounded batches and account separately for temporary arrays. The primary energy ledger includes H I, He I, He II, heat, excitation and unresolved power; Ly-alpha is reported separately but not added again. Shell binding/relaxation power remains unresolved. See `examples/rt_fs10_equilibrium_example.py` and `qualification/rt/qualify_m12_4h.py`. Original data and source files remain private/external pending redistribution permission. No change to existing defaults or native kernels.

M12.4h local actual-data qualification passed 19/19 gates. The C-reference scaled absolute error is at most 4.057e-7; the 2048-base-group primary-power error relative to 4096 base groups is at most 6.688e-6 in the fixed-plasma spectral test. Complete split regression covers 826 unique tests (798 passed, 28 expected skips). Workstation qualification and external physical validation remain pending.

### M12.4i.1 — KM93 Auger energy metadata

`rt.AugerProbabilities("atomic/auger/table2").records[(Z,q,s)]` exposes an immutable `rt.AugerRecord` with `threshold_eV` (original Lotz vacancy threshold), `auger_energy_eV` (mean total Auger kinetic energy per vacancy, excluding the primary electron), `epsilon_milli` (signed integer), and `epsilon` (dimensionless discrepancy). `q=st-1`, and `s=1..7` is the original jj-resolved vacancy. The existing `rows` mapping and branching are unchanged. The `corrected_auger_energy_eV` property is the unclipped KM93 equation (7) diagnostic, EA − epsilon × I; 29 of 1090 records give negative values, so it is not automatically applied to physical energy budgets. Individual electron spectra remain unavailable. The original CDS ReadMe and table3 are retained privately; table3 is parsed by the subsequent M12.4i.2 reader. See `atomic/auger/README.md` and `qualification/rt/qualify_m12_4i1.py`.

### M12.4i.2: KM93 fluorescence yields

`rt.FluorescenceYields("atomic/auger/table3")` reads all 30-character CDS records. `records[(Z,q,s,delta,line_id)]` gives an immutable `FluorescenceRecord`; `by_vacancy[(Z,q,s)]` retains tuples in source order. The emitting charge is `q+1+delta`, not the final cascade charge. `mean_photon_number(Z,q,s)` sums original decimal photon yields, and `mean_energy_eV(Z,q,s)` sums yield times photon energy. Yields may exceed unity; do not normalize or divide by 10000. Absent vacancy keys raise `KeyError`. The 1440 fluorescence vacancies include 385 absent from table2; 35 table2 vacancies are absent from table3. No implicit zero or inner join is used. These are approximate photon energies, not precision spectroscopy or a deposited heat model.

```python
from chianti_tools import rt
fl = rt.FluorescenceYields("atomic/auger/table3")
print(fl.mean_photon_number(26, 0, 1))
print(fl.mean_energy_eV(26, 0, 1))
```

### M12.4i.3: Ionic potential and fluorescence energy kernels

`rt.IonizationPotentials(chianti_root)` reads the CHIANTI 11.0.2 ground-state `ip/chianti.ip` file, converting wavenumbers from cm^-1 to eV with hc/e. Initial charge is stage minus one. Missing ionization potentials raise. A transition from charge q to u requires the sum of successive ionization potentials between q and u; the adjacent and nonadjacent photo-transition cross sections are multiplied by this energy. Fluorescence uses the mean photon energy sum of KM93 table3 (yield times photon energy, without normalization), with exactly the existing Auger mapping weights (1:2 for p-shell fine structure). Both energy kernels have units eV cm^2. Verner threshold energy is contracted independently; primary kinetic power uses the accepted optional radiation energy moment. Native M12.3 contraction routines are reused, with no new native ABI or equilibrium changes.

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

Both missing-data defaults are strict (`raise`). The explicit `single` fallback uses single ionization for missing multi-electron branching; `partial` returns only known fluorescence, without inferring that unknown yields physically vanish. Missing Auger, missing fluorescence, and union cross sections/event rates are distinct; overlap is counted once in the union. Single-electron ions have a physical zero fluorescence contribution after ionization to the bare nucleus. The `vacancies` mapping retains active keys `(Z,q,n,l,shell)`, weights and expected energies; missing fluorescence and incomplete per-vacancy remainders are `None`. The signed difference `binding - ionic potential - known fluorescence` is not Auger kinetic energy or heat. Negative differences are retained. Neither fluorescence transport nor an Auger energy prescription is implemented. The 10-element and H–Zn kernel audits and supplied-state stellar/AGN/hard/dark checks are numerical, not independent cascade validation or H–Zn equilibrium qualification. See `examples/rt_relaxation_energy_example.py` and `qualification/rt/qualify_m12_4i3.py`.


### M12.4i.4: Explicit Auger-energy prescriptions

`rt.AugerEnergyKernels.prepare(data, auger, relaxation, prescription="tabulated", invalid="raise")` selects mean kinetic energies per vacancy. The alternative `km93_corrected` uses the signed KM93 equation (7), while `energy_balance` uses the Verner threshold minus CHIANTI ionic potential and known KM93 fluorescence energies (a mixed-source approximation assuming no remaining excitation for Auger-producing vacancies). All require complete data and nonnegative candidate and residual energies. The mean multiplicity is the expectation of ejected electrons minus one. Positive energy with zero Auger multiplicity is rejected. For a one-electron ion, the candidate is zero. There is no clipping or automatic fallback; even small negative residuals are retained and rejected. `invalid="partial"` explicitly excludes rejected components from the accepted kinetic kernel, while retaining the per-vacancy signed diagnostics, rejected event rates and rejected binding power. Missing power is unknown rather than physical zero. `volume_rates` returns accepted Auger kinetic power, not heat; the residual is signed. No change to the established charge branching or FS10 deposition. Individual electron spectra and deposition remain pending.

```python
kinetic = rt.AugerEnergyKernels.prepare(
    data, auger, kernels,
    prescription="energy_balance", invalid="partial",
)
result = kinetic.volume_rates(state, field, threads=8)
print(result.auger_power, result.rejected_events)
```

### M12.4i.5: Mean-energy Auger-electron FS10 deposition

The opt-in `rt.FS10AugerKernels` interface couples accepted M12.4i.4 kinetic power to the M12.4h FS10 model. For each accepted original fine-structure vacancy, define the expected Auger multiplicity $N_A=\sum_j (j-1)P_j$ and mean energy $K_A=E_A/N_A$ when $E_A>0$. The mean-electron approximation deposits $N_A D_c(K_A,x)$ eV per absorption in channel $c$, where $D_c$ is the FS10 deposited energy per electron. The mean multiplicity is not an integer event count; the unknown true electron spectrum is not reconstructed. Evaluate each component before applying its statistical weight, then contract with the photon-group cross section and local ion densities. The kinetic energies are independent of incident photon energy once a vacancy is formed. Rejected or missing components do not enter deposition; signed atomic discrepancies and rejected absorption event/binding budgets are preserved. FS10 boundary and reference-mixture assumptions remain unchanged.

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

### M12.4i.6: Intrinsic fluorescence-line photon and energy emissivities

`rt.FluorescenceLineKernels` exposes the original Kaastra & Mewe (1993; KM93, A&AS 97, 443) Table 3 fluorescence records using the same Verner & Yakovlev (1995; V95) subshell cross sections, threshold-aligned photon groups and statistical fine-structure weights as the M12.4i.3 relaxation-energy ledger. For initial ionic charge $q$, original vacancy $v$, and V95 subshell $s$, the cell-local vacancy-production rate and emitted line powers are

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
# Optional check against the accepted M12.4i.3 relaxation kernel:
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

```bash
# Supplied-state example, no raw CHIANTI rates needed:
SED=qualification/private/sed_reference
python examples/rt_fluorescence_lines_example.py \
    --sed "$SED/pg1211_spectrum.dat" --threads 8 \
    --out-prefix fluorescence_supplied
# Use a converged fixed-temperature coupled state instead:
python examples/rt_fluorescence_lines_example.py \
    --state equilibrium --chianti-root ./chianti \
    --sed "$SED/pg1211_spectrum.dat" --threads 8 \
    --prescription energy_balance --out-prefix fluorescence_equilibrium
```

The optional output prefix produces a CSV line table, binned NPZ spectrum and JSON provenance. The private full qualifier checks raw-table line contractions, known-power closure, coverage, spectral-bin budgets, thread and batch parity, group convergence, source hashes and agreement with the accepted relaxation ledger and coupled states. A restricted `--atomic-only` mode checks the original KM93/V95 tables and supplied-state SEDs without raw CHIANTI; it is not full workstation qualification. Table 3 and other external atomic data remain private pending redistribution review.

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

## M12.5a — GF2012 ion-by-ion cooling (v0.6.4 candidate)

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

`rt.inventory_thermal_data("atomic")` audits the 30 elemental files, original ReadMe, and the 101-by-101 XSTAR `atomic/compton/coheat.dat` grid. The signed Compton kernel is only preserved and structurally checked in M12.5a. No Compton heating/cooling, FS10 net thermal function, root search or transport is implemented in this milestone.

```bash
python examples/rt_gf2012_cooling_example.py --cooling-root atomic/cooling
python qualification/rt/qualify_m12_5a.py --atomic-root atomic --out m12_5a.json
```

Original external data remain private pending redistribution review; the reader and synthetic tests require no bundled proprietary numerical data. See the dedicated atomic READMEs and `qualification/rt/M12_5_STATUS.md` for the roadmap and qualification scope.

## M12.5b — Fixed-temperature FS10 heating and GF2012 cooling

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

```bash
python qualification/rt/qualify_m12_5b.py --archive-only --out m12_5b-local.json
python qualification/rt/qualify_m12_5b.py --chianti-root ./chianti --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_5b.json
```

## M12.5c — Thomson and XSTAR Compton exchange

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

The wrapper preserves the original M12.5b result in `base`, adds only Compton exchange, and recomputes instantaneous thermal times from the same thermal energy. Existing APIs and defaults are unchanged. GF2012 strict bounds still apply; no thermal root, Comptonization, radiative transfer, complete thermal physics, or relativistic plasma-equilibrium qualification is provided.

The historical superwind calculation clips both axes, uses trapezoidal integration on the original SED samples, and interpolates precomputed positive and negative powers in log temperature. Its net agrees on identical nodes with the signed contraction. The new quadrature instead integrates the declared SED interpolant. These are distinct numerical models; the sparse AGN SED produces significant quadrature differences. Do not interpret the historical comparison as full Athena++ hydro or XSTAR executable parity.

```bash
python examples/rt_compton_example.py --backend xstar --sed "$SED/pg1211_spectrum.dat" --outside clip
python qualification/rt/qualify_m12_5c.py --out m12_5c-local.json
python qualification/rt/qualify_m12_5c.py --chianti-root ./chianti --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_5c.json
```

The local mode checks the original table, SEDs and archived states, independent interpolation and spectral quadrature, Thomson/KN limits, grouped approximation, historical net contraction, scaling and ledger. Full mode additionally replays M12.5b and executes the new wrapper on a newly converged AGN state. External data and private evidence remain excluded from distributions.

## M12.5d — Initial coupled thermal-equilibrium root solver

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

```bash
python examples/rt_thermal_equilibrium_example.py --chianti-root ./chianti --sed "$SED/pg1211_spectrum.dat" --outside clip --threads 8 --out thermal_equilibrium.json
python qualification/rt/qualify_m12_5d.py --out m12_5d-local.json
python qualification/rt/qualify_m12_5d.py --chianti-root ./chianti --rate-comparison "$REF" --sed-dir "$SED" --threads 8 --out m12_5d.json
```

Local qualification checks analytic roots, nonconvergence contracts, provenance and the actual PG1211 XSTAR Compton-only zero-exchange temperature against adaptive quadrature and a Brent root. A separate synthetic regression uses the actual coupled solver with a manufactured cooling root. Full mode adds new CHIANTI 11.0.2 ionization/thermal roots at fixed density and radiation, an independent outer Brent calculation (same ionization physics but scalar original-table cooling and adaptive Compton exchange), and density/radiation similarity. The numerical tests do not establish complete physical thermal balance. The 1e4–1e6 K diagnostic bracket is not an exhaustive root survey.

### M12.5e — Finite thermal scans and isochoric stability

`rt.scan_thermal_equilibrium` accepts the same fixed single-cell inputs as
`rt.solve_thermal_equilibrium`, with `n_temperature=81` logarithmically spaced
samples by default. It returns ordered `ThermalRoot` objects, scan samples,
failed evaluations, unresolved intervals and near-zero same-sign extremum
candidate intervals. Sign changes are refined using the unchanged M12.5d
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

M12.5d is workstation accepted (935 tests, 19/19 gates). M12.5e local
qualification tests three manufactured roots and the actual AGN Compton-only
root. Full CHIANTI scans and independent coupled slopes require workstation
qualification. No existing physics kernel or default is modified.

### M12.5f — Modern CHIANTI process-resolved electron cooling (partial)

`rt.ChiantiCooling` is an independent opt-in CHIANTI 11.0.2 provider for electron-impact excitation cooling, direct ionization (DI), and excitation-autoionization (EA). It does not replace or augment the aggregate GF2012 cooling table. The latter already contains overlapping processes. M12.5g will address RR/DR, free-free and CX thermal accounting. Do not use this partial modern ledger as a complete thermal equilibrium model.

For level fractions $p_l$, excitation/de-excitation rate coefficients $q_{lu},q_{ul}$ (cm³ s⁻¹) and internally consistent level energy differences $\Delta E_{ul}$ (erg), the net electron energy loss coefficient is

$$
\Lambda_{\rm CEL}(T,n_e)=\sum_{u>l}(p_lq_{lu}-p_uq_{ul})\Delta E_{ul}.
$$

At stationary electron-only collisional-radiative equilibrium this equals $\sum_{u>l}p_u A_{ul}\Delta E_{ul}/n_e$. The low-density ground-state limit is $\sum_u q_{0u}\Delta E_{u0}$, with an explicit radiative relaxation path requirement. The solver uses all represented radiative transitions, including theoretical negative-wavelength lines and zero-wavelength two-photon decays (count the total decay energy once). It uses the same level energy differences for detailed balance and energy closure. There is no external pumping, proton excitation, trapping or collisional coupling to other charge states. Known autoionization files, nonpositive radiative level identifiers, collision-connected levels at/above the ionization threshold, inverted energy order and unsupported or missing CEL records are rejected in strict mode; the explicit `missing="partial"` mode omits the affected stage and retains its reason. These omissions are unknown cooling, not physical zero. The dedicated strict SCUPS reader validates each record and does not confuse negative type-6 log-strength knots with record terminators; independent mathematical descaling uses cubic splines, the six Burgess–Tully inverse scalings, endpoint hold outside stored scaled knots and nonnegative clipping for non-logarithmic strengths. This is not a claim of full ChiantiPy executable parity or complete bound-state coverage.

The DI/EA split reuses the accepted M12.4f raw-rate prescription (full knots, local PCHIP, strict nonnegative DI, split-24 quadrature, nonrelativistic temperature window 100–1e8 K). For the initial ground-state threshold approximation,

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

Qualification: 13 new synthetic tests and 8/8 restricted numerical gates; full workstation mode checks the full 2605-file rate inventory, actual CEL coverage and source hashes, DI+EA parity, independent scalar and dense level calculations, temperature holdouts, and an archived M12.5e AGN state plus same-rate CIE diagnostics compared separately with GF2012. Use `--require-complete-cel` to make any omitted CEL stage fail qualification. No actual full CHIANTI data were available locally; actual coverage, physical validity, full thermal roots with the modern model and complete cooling physics remain pending. M12.5e workstation accepted (945 tests, 19/19 gates).

### M12.5f.1: Opt-in CHIANTI bound-network compatibility

The M12.5f workstation run passed 958 regressions and 20/20 restricted gates, but represented only 23 of 102 bound CEL stages. 55 stages failed the original energy-order check and 17 failed the autoionization-model check. This is not a missing-luminosity estimate. `CompatibleChiantiCooling` first prepares the original `ChiantiCooling` table, preserving every represented stage and all DI/EA coefficients exactly, then attempts recovery only for omitted stages. The original class and GF2012 thermal APIs remain unchanged.

Recovery reads the CHIANTI modern fixed-width ELVLC layout, checks the original reader against those fields, and uses a consistent observed-with-theoretical-fallback energy map. If bound spontaneous transitions would run uphill, a complete theoretical map may be selected only if bound membership is unchanged and the radiative inversions disappear. Collision pairs are oriented by the selected energies (the SCUPS fit energy remains unchanged); a spontaneous A coefficient is never reversed. Bound levels below the ground-state ionization threshold are retained unless explicitly identified as autoionizing. All incident/exiting excluded channels are recorded; no excluded excitation is added to CEL or EA. This is a restricted electron-only bound submodel, not a full coupled autoionization/cascade solution. An explicit `exclude_inverted_radiative=True` option drops residual inverted radiative records only in partial mode, and is not recommended as a default physical model. Invalid/duplicate SCUPS records remain rejected with offending headers; metastable ground-excitation traps remain invalid in ground-state low-density mode. Fixed-density evaluation is available as before.

```python
provider = rt.CompatibleChiantiCooling('./chianti')
table = provider.prepare_table(layout, temperature_grid, missing='partial')
rates = table.volume_rates(state)
print(table.recovery_audit)  # original failure, retained IDs, exclusions, energy basis
print(rates.missing_cel)    # omitted stages
print(rates.partial_cel)    # represented but incomplete extracted networks
```

Use `qualification/rt/qualify_m12_5f1.py` to replay the baseline and audit the pinned CHIANTI database. The actual coverage gate requires a net gain and representation of all eight dominant metal stages in the archived AGN state; partial masks remain explicit. Numerical gates check the original 23-stage replay, identical DI/EA and preserved coefficients, independent ground-coefficient sums, sparse population/energy references including large Fe models, sampled table holdouts and PIE/CIE contraction. Local synthetic tests do not establish actual recovered coverage. Do not add this partial ledger to GF2012 or use it as a production thermal balance model. Isobaric stability, complete CEL/autoionization, RR/DR, free-free and signed CX energy accounting remain outside this scope.
### M12.5f.2: Robust stationary populations and generalized metastable cooling

M12.5f.1 returned 968 passing tests, but its default recovery passed only 18/20 numerical gates (80/102 represented bound stages). Explicit inverted-radiative exclusion recovered 86/102 stages (40 flagged partial networks), all eight dominant AGN metal stages, and passed 19/20 gates. Fourteen of 46 finite-density checks still failed. Both original workstation archives and the failed gates are preserved unchanged. Exclusion remains an explicit opt-in; it is not a repair of radiative atomic data.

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

The full qualifier requires both explicit opt-in flags and replays the archived exclusion state, preserves the 86 represented models, tests all 46 previous finite-density cases including the 14 failures, and tests independently evaluated metastable coefficients and their approach to the finite-density limit at three temperatures. It also audits S X degenerate logarithmic scaling (type 4, c=1) and S XIV duplicate collision pairs, preserving original headers and knot blocks without repair. Fe I remains missing. No real database recovery count is asserted before the workstation run. The GF2012 aggregate remains the thermal-equilibrium reference; never add overlapping modern cooling to it. RR/DR, free-free and signed CX thermal accounting remain M12.5g tasks.


## M12.5f.2a — Independent stationary reference closure (private candidate)

M12.5f.2 workstation returned 984 regression passes, 26/28 gates, 99/102 represented bound stages and 13 recovered metastable models. All 59 production calculations completed, but the independent Fe XX reference failed during positive state reduction (359 retained levels; original 375). The original reference already selected the unique reachable closed class. The exact Fe XX graph is not yet available locally. A manufactured network demonstrates that an intermediate positive effective rate can underflow to zero during linear GTH reduction. The new independent reference preserves row-oriented class selection, retains the linear reference where valid, and retries in log space using logaddexp and logsumexp, preserving absent edges as negative infinity. It reconstructs exact zeros for transient/unreachable states, validates original event fluxes, and rejects ambiguous recurrent classes. No production kernel, atomic input, or numerical tolerance is changed. Targeted Fe XX replay records graph indices and original level IDs, original-reference outcome, both population vectors and cooling coefficients; full replay retains all 28 gates and requires the same 59 finite-density cases, 39 metastable comparisons and 99 represented stages. Five new tests, 97 focused passes, 10/10 local gates. Actual Fe XX closure and 989-test full regression pending. S X, S XIV and Fe I remain omitted; GF2012 stays the separate thermal reference.

```bash
python qualification/rt/qualify_m12_5f2a_fexx.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_5f2a-fexx.json
python qualification/rt/qualify_m12_5f2a.py --chianti-root ./chianti --rate-comparison "$REF" --exclude-inverted-radiative --generalized-metastable --out m12_5f2a.json
```


## M12.5g — Modern thermal-loss ledger (private workstation candidate)

M12.5f.2a accepted: 989 regression tests, 28/28 integrated gates, 7/7 targeted Fe XX gates. Preserve returned evidence. M12.5g adds opt-in RR and DR kinetic-energy moments, central Mao RR factors with explicit derivative fallback, Sutherland and Itoh integrated free-free factors with explicit boundary masks, and a signed CX ground-state potential-energy ledger. Total recombination overrides are explicitly omitted or diagnosed; no binding-energy double counting or additive GF2012 cooling. The accepted CEL/DI/EA kernels and scientific defaults remain unchanged. Actual continuum local qualification: 8/8; 15 new tests passed. Full 20-gate actual-data qualification and cumulative 1004-test regression remain pending. S X, S XIV and Fe I remain omitted. No modern thermal root or spectral continuum synthesis is claimed.

Run `python qualification/rt/qualify_m12_5g.py --out m12_5g-local.json` for local qualification, then `python qualification/rt/qualify_m12_5g.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_5g.json` for full qualification. Run `python -m pytest -q tests/test_m12_5g.py` and the full regression. Return JSON and logs even on failure.

## M12.5g.1 — Recombination thermal-moment reference closure (private candidate)

The M12.5g workstation returned 1004 regression passes (39.79 s), 112 focused passes (13.66 s), 8/8 local and 19/20 integrated gates (195.35 s). Only `derivative_moments` failed, at 2.560725704301162e-4 against 1e-6. The archived actual thermal powers and original failed qualification are preserved. The production thermal and continuum kernels are unchanged. The original fixed-step (h=1e-4) derivative is retained for diagnostic replay; the new reference evaluates the raw RR/DR fit in 70-digit Decimal arithmetic and compares five-point derivatives at h=1e-8 and 5e-9. Independent DR resonance sums, independent rate evaluations, reference convergence and all 194 fit/3686 temperature cases are required. Per-ion/process/fit/temperature localization and a binary64 step sweep are recorded. The 1e-6 scaled moment tolerance and 1e-300 scale guard are unchanged; convergence and resonance sum errors must be below 1e-8, and rate error below 1e-8 with a 1e-280 rate guard. Parsing shares the qualified raw fit reader; numerical evaluation is independent. A manufactured DR resonance at E/T=600 reproduces a 2.55e-4 old-reference discrepancy, not proof of the actual failing ion. The high-precision reference agrees with production at binary64 output precision. The full qualifier additionally requires all 74 per-ion Mao records to exactly match the central parameters and replays all archived process powers within 1e-10. Seven new regression tests; 119 combined focused tests passed in 21.00 s; 8/8 actual-continuum gates. Expected full regression 1011. Actual full-data reference closure remains pending. GF2012 stays separate and accepted; no new thermal root or low-temperature extrapolation. M12.5h follows successful actual-data qualification.

Run `python qualification/rt/qualify_m12_5g1_recombination.py --chianti-root ./chianti --out m12_5g1-recombination.json` before `python qualification/rt/qualify_m12_5g1.py --chianti-root ./chianti --rate-comparison "$REF" --out m12_5g1.json`. The original qualifier remains available for reproduction. Local mode: `python qualification/rt/qualify_m12_5g1.py --out m12_5g1-local.json`.
## M12.5h — Opt-in low-temperature atomic cooling diagnostics (private candidate)

M12.5g.1 is accepted: 1011 regression passes (38.82 s), 119 focused passes (13.46 s), 8/8 local and 20/20 integrated gates (191.95 s), all 3686 RR/DR reference rows. Mg XII type-1 DR at 20000 K caused the old fixed-step scaled discrepancy 2.560725704301162e-4; corrected discrepancy is zero at binary64 output precision. The worst corrected discrepancy is 1.4104720575656123e-11 (Si XIV DR). All archived thermal powers replay exactly. Preserve both M12.5g and M12.5g.1 evidence.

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

```bash
python -m pytest -q tests/test_m12_5h.py
python qualification/rt/qualify_m12_5h.py --out m12_5h-local.json
python qualification/rt/qualify_m12_5h.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5h.json
```

Return the full JSON and logs even when gates fail. GF2012 remains the accepted thermal-root reference. M12.5i will compare modern cooling with independent references before the integrated freeze.


## M12.5i.1 — Same-population warm CIE cooling curves (private candidate)

M12.5h accepted: 1022 tests, 25/25 full gates, 130 focused tests and 9/9 local gates. The original workstation evidence is archived unchanged. M12.5i.1 adds `rt.compare_cooling`, `rt.read_superwind_abundance` and `rt.superwind_cie_fractions`. Compare GF2012 and the partial modern CEL/DI/EA/RR/DR/free-free coefficient per electron and H nucleus on the identical packed charge fractions and composition. Published GF2012 CIE columns for ten or thirty elements are separate references; the mixed ten-stage-network plus published extra-element reference is also explicitly distinguished. The archived superwind CIE tables are interpolated linearly in log temperature, reversing bound-electron order to charge order. No extrapolation. The modern CIE population option uses the accepted full split-24 rate provider and total-recombination replacement. The modern ledger remains low-density, TR moments omitted, Mao with derivative fallback and Sutherland clipping recorded; no CX heat, no new thermal roots. The 81-node 1e4–1e8 K comparison uses ISM, GASS10 and Gnat compositions. Local reference-only results and manufactured tests do not qualify the actual modern curves. The example `examples/rt_compare_cooling_curves.py` writes CSV, JSON, PNG, EPS and PDF. Full workstation qualifier `qualification/rt/qualify_m12_5i1.py` requires the original CHIANTI database. Athena++ snapshot replay and cold curves are deferred. Preserve the simulation archive separately and clean the private tree only after M12.5j.

## M12.5i.1a — Cross-platform stationary-population robustness (private candidate)

M12.5i.1 passed 13/13 actual-data CIE comparison gates on CHIANTI 11.0.2 (469.83 s); the warm thermal replay error was 1.577e-15. Preserve the original returned archive and regression/portability transcripts under `qualification/private/m12_5/m12_5i1/workstation_final/`. On EL8 (GLIBC 2.28, Python 3.14.6, NumPy 2.4.6, SciPy 1.18.0, MKL 2025), imported RT and Fortran shared libraries initially required GLIBC 2.29. Local rebuilds resolved those failures; building the optional synthesis backend produced 25/25 synthesis passes. After rebuilding Fortran, the regression was 1018 passed, one failed, nine skipped; the synthesis build addresses those skips. The remaining 996-level manufactured reversible network selected `sparse_jump` and had maximum relative population error 1.5116494833655736e-8, exceeding the unchanged 1e-10 test tolerance.

`rt.stationary_level_populations` now tries `reversible_log` on a unique reachable closed class with at least 128 levels. Aggregate duplicate positive rates, require reciprocal edge structure, propagate relative log populations along a spanning tree, and certify the absolute log detailed-balance mismatch on every edge (<=1e-12). Use extended precision where available and normalize by subtracting the maximum log population. Reject a candidate if any positive population becomes unrepresentable in binary64 or the original event-flux checks fail. No population floor, clipping, rate adjustment or relaxed regression tolerance. Nonreversible networks and small classes retain the existing sparse jump-chain solver and bounded positive-elimination fallback. The certificate is numerical, not proof of exact reversibility. This is a stationary-solver change, not a change to any cooling formula, atomic file, native ABI or equilibrium kernel.

Ten new tests cover the original stiff network, permutations, duplicate edges, nonreversible and inconsistent cycles, one-way rates, transient/unreachable nodes, subnormal rates, small-class behavior and unrepresentable populations. Local manufactured qualification is 10/10, with maximum relative error 2.215363478830196e-16 for the 996-level case. The full actual-data replay (18 gates) reruns M12.5f.2a (28 gates), M12.5g.1 (20), M12.5h (25), M12.5i.1 (13), and compares finite/metastable coefficients, thermal ledgers, masks and six CIE curves to the archived results. Actual CHIANTI and corrected EL8 replay remain pending; the full regression target is 1038 tests. The cooling-curve legend is now opaque for EPS compatibility.

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
python -m pytest -q tests/test_m12_5f2.py tests/test_m12_5f2a.py tests/test_m12_5i1a.py tests/test_m12_5i1.py tests/test_docs_math.py
python qualification/rt/qualify_m12_5i1a.py --out m12_5i1a-local.json
python qualification/rt/qualify_m12_5i1a.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5i1a.json --replay-dir m12_5i1a-replay
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

No native rebuild is required for this Python-only overlay on the workstation whose native libraries have already been rebuilt. Portable overlays exclude shared libraries and objects. Keep all earlier evidence and original inputs; no private-tree cleanup until M12.5j.


## M12.5i.2 — Matched-population PIE cooling (private candidate)

M12.5i.1a passed 42 focused tests, 10/10 manufactured gates and 18/18 actual-data replay gates (3676.313 s). The final full regression was reported successful by the user; the returned archive contains an older failed regression log, preserved without alteration. See `qualification/private/m12_5/m12_5i1a/workstation_final/REGRESSION_NOTE.md`. Reserve exhaustive predecessor replays for M12.5j.

`rt.prescribed_pie_field` and `rt.compare_pie_cooling` compare GF2012 and modern partial electron cooling on identical stationary ionic populations, composition and prescribed temperature. Five 41-node curves (10^4–10^8 K, nH=100 cm^-3, superwind ISM abundances): dark without CX, dark with CX, 1 Myr Starburst99 at 10 pc, PG1211+143 at 1000 pc, and PG1211+143 at 1 Mpc with photons below 1 keV removed without renormalization. An additional AGN anchor uses the historical composition and exact archived temperature 22283.507485 K. One shared warm cooling table and 1201-node electron-rate table are prepared for all cases. No thermal root or transport is solved.

GF2012 published CIE columns are contextual references only. The modern ledger contains CEL, DI, EA, RR, DR and free-free; retain missing/partial CEL, total-recombination omissions, Mao fallback and Sutherland boundary masks. Photon absorption is separated into primary electron, Auger electron, ionic potential, known fluorescence and signed relaxation remainder. FS10 heat, secondary ionization, excitation and unresolved energy are separate; Ly-alpha is a subset of excitation. Charge-exchange potential energy is not heat. Compton is excluded. Partial net heating is primary plus Auger heat minus cooling, not a complete thermal balance.

Twelve new tests pass locally; 11/11 local gates use original GF2012, SED, Verner, KM93 and FS10 files with a manufactured electron model. The historical GF2012 AGN power is independently recovered to 8.81e-16 relative error. Full actual-CHIANTI curves and 26 targeted gates require workstation verification. No predecessor qualification is executed by this qualifier. Regression target: 1050 tests. No native rebuild required on a configured workstation.

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
python -m pytest -q tests/test_m12_5i2.py tests/test_docs_math.py
python qualification/rt/qualify_m12_5i2.py --out m12_5i2-local.json
python qualification/rt/qualify_m12_5i2.py --chianti-root ./chianti \
    --rate-comparison "$REF" --out m12_5i2.json --out-dir m12_5i2-curves \
    --threads 8 --batch-size 4
python -m pytest -q -o addopts='' -o faulthandler_timeout=60
```

The example `examples/rt_compare_pie_cooling.py` writes numerical JSON/CSV and PNG/EPS/PDF curves, with progress after each temperature batch. Preserve original evidence and external Athena++ simulation archives. M12.5i.3 proceeds to the Athena++ EOS and cooling normalization audit after acceptance. Cleanup of the private tree remains deferred until M12.5j.

## M12.5i.3 — Historical Athena++ normalization and EOS audit (private)

M12.5i.2 is accepted: 33 focused tests, 11/11 local gates, 26/26 actual-data gates, and 1050/1050 full regression tests (59.05 s, no skips); targeted PIE qualification 817.09 s. The returned evidence is preserved verbatim in `qualification/private/m12_5/m12_5i2/workstation_final/`.

The source-specific reference module `chianti_tools.rt.superwind_audit` and `qualification/rt/qualify_m12_5i3.py` independently reconstruct the original May 20 Athena++ spherical benchmark diagnostics. The source SHA-256 is `ee98f2c6742b4a293188aad94f49a005f3ea2b909afcaa57667def97d34b8816`. Verify the exact benchmark source, atomic tables, fixed stellar SED, run manifests and input hashes. All 115 paired primitive/UOV snapshots (230 HDF5 files, 235520 radial cell states) have passed 17/17 historical audit gates locally. Record SHA-256 of each HDF5 file. Fifteen new manufactured tests and 48/48 combined focused tests pass. Full regression target: 1065 tests. No native rebuild or actual-CHIANTI calculation is required by this qualifier. This is a deliberately narrow, uniform spherical 1D hydrodynamical reference reader; general snapshot ingestion belongs to M12.5i.4.

Use pc, Myr, Msun, with rho unit 6.768109984e-23 g cm^-3, velocity unit 97779.222168 cm s^-1, pressure unit 6.470838545e-13 erg cm^-3. Temperature is T = mu m_p P/(k_B rho). Fixed CIE EOS: mu=0.61 and ne=rho/(1.16 m_p). NEI: reverse primitive scalar bound-electron ordering, normalize by element, sum charge contributions of the ten evolved elements; sum nuclei over all 30 abundance entries. Apply mu=1/[X_H(nuclei/H+ne/H)] and its input bounds. Distinguish fixed EOS electrons from ionic charge-balance electrons. GF2012 CIE interpolates a pre-summed aggregate; NEI interpolates each ionic coefficient on printed nodes and uses published elemental CIE columns for the 20 unevolved elements. Preserve both historical and actual printed-knot aggregate interpolations: historical uniform first log interval produces up to 43.81% local difference in active CIE cells. Reconstructed cooling coefficient maximum error is 7.127e-7; cooling power 6.448e-7; electron density 1.452e-7. Spherical shell volumes use exact radial faces, and wedge volumes use original input angles rather than rounded HDF5 angular coordinates. Full-sphere power is a symmetry extrapolation, not emitted spectral luminosity.

At the strict 1e4 K cooling cutoff, float32 outputs cannot resolve the exact active branch within relative 1e-6. Record this explicit uncertainty mask and verify active coefficients conditionally. No cutoff mismatches outside the band. Final NEI-only diagnostic cooling is 9.980112e42 erg/s; 99.98356% comes from cutoff-ambiguous cells. The original cooling update caps energy loss at 0.1 of available energy above the floor and can repair internal energy. Stored diagnostic cooling does not measure actual applied loss.

**Known historical RT source discrepancy:** `LocalPhotoheatingRateCgs()` applies `RTRadiationFieldFactor()*RTPhotoheatingScale()`, but the NEI branch of `ApplyPhotoheating()` omits both factors before the heating cap (0.01 of internal energy in the benchmark). Original run source and snapshots remain unmodified. At the final RT state the stored attenuated diagnostic integrates to 1.020008e42 erg/s, whereas the unattenuated source request evaluated on the same state is 4.226128e46 erg/s (41432.3 times greater). Neither is a measured applied source-step energy. Historical fixed stellar spectrum quadrature gives 9.233306e41 erg/s over 1–100000 eV and 3.881286e41 erg/s above 13.605693 eV, including endpoint extension above the original spectrum's 136.25 eV upper edge. The stored heating diagnostic is 1.1047 times the configured-band luminosity. These data do not qualify photon or energy conservation. Keep the RT model as a historical plasma/attenuation reference, not a self-consistent heating benchmark. An independently versioned Athena++ correction and rerun are needed before any coupled heating validation; do not overwrite historical evidence. M12.6/v0.6.5 photon-conserving transport is a separate development task (roadmap milestone M12.6).

Run the targeted audit with the separately preserved benchmark and runs directories (NumPy and h5py required). No expensive historical CHIANTI replay:

```bash
export PYTHONPATH="$PWD/src"
BENCH="../superwind-1d-benchmark"
RUNS="$BENCH/runs"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i3.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i3.json --out-dir m12_5i3-audit
python -m pytest -q -o addopts='' tests/test_m12_5i3.py \
  tests/test_m12_5i2.py tests/test_m12_5i1a.py tests/test_m12_5i1.py tests/test_docs_math.py
```

Expected 17/17 audit gates and 48 focused tests. Local evidence is under `qualification/private/m12_5/m12_5i3/local/`. The separate audit-results archive includes per-cell final CSV and integrated time history; do not duplicate large simulation HDF5 files in the software tree. Next: M12.5i.4 (snapshot reconstruction), i.5 (matched radial cooling), i.6 (integrated comparison), j (exhaustive freeze), private-tree cleanup, M12.6 photon-conserving radial RT1D. Full suite on the workstation and documentation rendering remain independent delivery checks.



## M12.5i.4 — Spherical HDF5 plasma-state reconstruction (private)

M12.5i.3 accepted: 17/17 actual-data gates and 1065 tests passed (79.69 s). Preserve returned evidence verbatim. M12.5i.4 introduces `rt.SuperwindState`, `rt.read_superwind_state(prim_file, uov_file, input_file, abundance_file)` and `rt.reconstruct_superwind_state(snapshot, config, abundance)`. This is a source-specific reader for the audited uniform spherical 1D benchmark, not a generic Athena++ reader. NEI fractions use primitive passive scalars in reversed bound-electron order, checked against normalized UOV fractions; CIE uses archived UOV fractions (not a fresh ionization solve). Retain all 30 original abundances, historical EOS electron density and ten-element ionic charge-balanced electron density separately. Modern `PlasmaState` uses the actual hydro temperature, ten-element abundances and normalized charge-order populations. No clipping or extrapolation. Radial faces are the stored HDF5 faces, full sphere volumes are exact for those faces, input wedge angles use original input precision. Arrays are read-only. `snapshot.select(mask)` returns a nonempty selected `PlasmaState`. `snapshot.integrals(wedge=True)` computes instantaneous mass, ideal-gas thermal energy and kinetic energy, not an applied source budget. Stored RT fields are diagnostics, not a reconstructed spectral radiation field.

The warm mask covers 10000–1e8 K inclusive; cold_range covers 100–10000 K excluding the upper endpoint; outside is its disjoint complement with warm. The cold_exact_node mask additionally requires exact agreement with the previously qualified cold diagnostic nodes (warm has precedence at 10000 K). Cold range membership does not authorize interpolation or extrapolation. Preserve the separate relative 1e-6 historical floor ambiguity band, even for adiabatic states; for historical cooling-enabled statistics only, exclude adiabatic states. No actual cold-node evaluation is performed here. M12.5i.5 must explicitly handle the floor ambiguity rather than silently substitute a temperature.

All 115 snapshot pairs (230 original hashes), 235520 cells, 14/14 targeted gates passed locally. Warm 101432, cold_range 134088, outside 0, cold_exact_node 0, floor_ambiguous 145454 (all models); no atomic database needed. Thirteen new regression tests and 61 combined focused tests pass. Full regression target 1078 tests. All final-state NPZ exports and state inventory are reproducible from external snapshots. Do not duplicate HDF5 in software updates. Preserve M12.5i.3 RT and applied-energy limitations. Do not repeat previous expensive qualifications for this incremental milestone.

```bash
export PYTHONPATH="$PWD/src"
BENCH="$PWD/../superwind-1d-benchmark"
RUNS="$BENCH/runs"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i4.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i4.json --out-dir m12_5i4-states
```

Expected 14/14 gates. Next M12.5i.5 matched-state radial cooling, M12.5i.6 integrated qualification, M12.5j exhaustive freeze and private tree cleanup.

## M12.5i.5 — Matched-state radial cooling and integrated powers (private)

M12.5i.4 accepted on EL8: 14/14 actual-data gates, 61 focused tests and 1078/1078 full regression tests (79.08 s, no skips). Preserve `artifacts-v0.6.4-m12.5i4.tar.gz` verbatim under `qualification/private/m12_5/m12_5i4/workstation_final/`; extracted final-state NPZ arrays remain external rather than duplicated in the source tree.

New APIs: `rt.radial_temperature_selection(snapshot, policy)`, `rt.integrate_radial_power(power, volume, evaluated)`, `rt.historical_radial_cooling(snapshot, historical, config)` and `rt.compare_superwind_cooling(snapshot, gf, historical, config, modern=None)`. The input is the accepted `SuperwindState`; `gf` is the original `GnatFerlandCooling`, `historical` is `superwind_audit.HistoricalCooling`, and optional `modern` is a tuple of the shared low-density warm `RobustChiantiCooling` prepared table, `RecombinationThermalLosses` provider, and `ChiantiContinuumLosses` provider. The example `examples/rt_compare_superwind_cooling.py` shows the complete workflow. No new equilibrium or RT solve is performed. Historical CIE retains the aggregate uniform-log interpolation, fixed historical electrons, all 30 elements and conditional active branch within the float32 floor uncertainty; the historical printed-knot counterfactual only changes that interpolation. Historical NEI already uses printed knots, priority ionic populations and 20 published CIE extras. Stored and reconstructed historical powers are retained on the full domain and on each selected subset; they are not actual applied source-step energies.

For the matched comparison, both prescriptions use the same ten-element ionic populations, abundance per H, and charge-consistent electron density. The GF2012 coefficient is $\Lambda_{\mathrm{GF}}=\sum_{Z,q} A_Z f_{Z,q}\Lambda_{Z,q}$; the partial modern coefficient includes CEL, DI, EA, RR, DR and electron-ion free-free only. Both volumetric powers are $\mathcal{C}=n_en_{\mathrm H}\Lambda$. Do not add GF2012 to the modern ledger. Published ten- and thirty-element CIE columns and the hybrid matched ten plus published extra-element GF2012 are contextual comparisons, not modern PIE contributions. Compare coefficient ratios even if the electron density vanishes; no division by a zero volumetric power. Do not infer CX thermal loss, complete heating or spectral luminosity. Preserve all previously qualified CEL omissions/partial networks, TR thermal-moment omissions, Mao and Sutherland masks.

Two explicit policies: `strict_warm` evaluates the supplied temperature in $10^4\le T\le10^8$ K, and `floor_boundary` also evaluates every floor-ambiguous state within relative $10^{-6}$ of $10^4$ K at exactly $10^4$ K, including ambiguous warm states. Only the evaluation temperature changes; the original hydro state is never mutated. No clipping of other temperatures, cold interpolation, or extrapolation. Unevaluated cell arrays are IEEE NaN, not physical zero. Integrate only evaluated contributions $L_k(<r_{i+1/2})=\sum_{j\le i,\,j\ \mathrm{evaluated}} \mathcal C_{k,j}V_j$, using exact full-sphere shell volumes. The cumulative sum can remain constant through a missing cell; it is only an evaluated-subset sum. Always report cell, volume and mass coverage. Zero of an empty sum does not imply physical zero. The adiabatic model may have hypothetical post-processed cooling while its stored cooling remains disabled. Do not interpret any integrated power as applied energy or emitted spectral luminosity. M12.5i.3 RT heating and CIE interpolation caveats remain in force.

Actual local GF2012 qualification: 15/15 gates, all 115 paired snapshots (235520 radial cell states), strict warm 101432 states, floor boundary 229386 states, 145454 temperature substitutions (largest 0.0087764 K). The 6134 remaining excluded states occur in five intermediate production NEI snapshots (one cell each) and three final smoke snapshots (2043 each); all five final production states have full boundary coverage. Sixteen manufactured regression tests and 77 combined focused tests pass; full regression target 1094. Local independent ionic GF2012 power error 8.0281e-15, historical integrated parity 3.9213e-16, printed-knot direct error 7.1041e-15, cumulative integral error 4.0792e-15. Full CHIANTI curves require workstation qualification, not inferred from historical CIE or PIE population-weighted curves. One shared CEL/DI/EA table uses the accepted 801-node warm base grid plus the exact AGN anchor (802 unique nodes; separately rounded decade subgrid knots are not reinserted); direct RR/DR and Gaunt factors are calculated at the union of both policies' exact temperatures once per snapshot. Do not solve a new ionization balance or rerun expensive historical qualifiers. The full qualifier adds eight gates for atomic inventories, actual source hashes, modern API and integrated contractions, coverage masks and a single exact historical AGN thermal anchor. It does not rerun four earlier milestones.

```bash
export PYTHONPATH="$PWD/src"
BENCH="$PWD/../superwind-1d-benchmark"
RUNS="$BENCH/runs"
REF="$PWD/qualification/private/m12_3/workstation/chianti_rate_comparison.json"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i5.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --out m12_5i5-local.json --out-dir m12_5i5-gf-reference
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8 \
  python -u qualification/rt/qualify_m12_5i5.py \
  --benchmark-root "$BENCH" --runs-root "$RUNS" \
  --chianti-root ./chianti --rate-comparison "$REF" \
  --out m12_5i5.json --out-dir m12_5i5-radial
```

Expected 15/15 local GF2012 gates and 23/23 full radial cooling gates. Use `--no-plots` for rapid numerical qualification without figures; default generates PNG, EPS and PDF. The example has `--final-only` for exploratory final states, not formal all-time qualification. All-time integrated JSON and CSV retain individual process, elemental and ionic budgets (CSV contains total/process columns); final radial CSV for production and smoke, production NPZ arrays with ionic/process powers and masks, cumulative power and coverage plots. The prefix `full_` in radial CSV denotes original full-domain historical diagnostics; `power_` denotes evaluated-subset volumetric powers (erg cm^-3 s^-1), `coefficient_` denotes coefficients (erg cm^3 s^-1), `cumulative_` denotes cumulative evaluated power (erg/s), except explicit coverage columns. IEEE NaN denotes unevaluated radial cells. The separate local numerical-results archive holds generated arrays and figures, not the source ZIP. Keep original HDF5 separate. The reference archive contains the returned M12.5i.4 evidence once, verbatim. Next M12.5i.6 integrated cooling comparison, M12.5j exhaustive freeze and private-tree cleanup, M12.6 photon-conserving radial transfer. Full regression and actual modern data gates are workstation acceptance steps.

## M12.5i.6 — Integrated cooling-comparison qualification (private)

M12.5i.5 accepted on EL8: 23/23 actual-data gates, 15/15 GF2012-only gates, 77 focused tests and 1094/1094 full regression tests (79.83 s, no failures or skips); full actual-data radial qualification took 456.71 s. M12.5i.6 is an offline numerical evidence integration, not a new atomic-physics solve. The original six returned M12.5i.1–i.5 workstation archives are pinned by SHA-256 (including i.1a). The earlier i.1/i.1a regression transcripts were stale; their successful scientific gate records remain valid, and subsequent clean full regressions at i.2–i.5 provide later evidence. The newest radial archive is deliberately external to the cumulative source ZIP (approximately 78 MiB); preserve the exact original archive, not a regenerated tarball. The `workstation_final` directory contains the compact i.5 gate JSON/logs and a reference manifest for that external archive. The integrated qualifier takes the directory of all six original returned archives. They are not replaced by derived results.

The integrated qualifier checks 17 gates: predecessor and archive integrity, latest full regression evidence, identical recorded CHIANTI inventory (672 files), identical GF2012 inventory (30 tables) and abundance data, 230 snapshot hashes and ten input hashes, CIE/PIE ionic/element/process contraction, common-grid dark CIE parity, atomic omission/partial masks, radial JSON identity, all-time state and historical-power parity, 230 policy-history contractions and CSV records, radial atomic masks, coverage, ten final NPZ/CSV profiles with independent volume contraction and matching i.4 states, high-temperature diagnostic replay, and completion. Optional actual-file rehashing (`--benchmark-root`, `--runs-root`, `--chianti-root`) requires no coefficient or equilibrium calculation. Missing or changed input archives fail closed. The acceptance tolerance for this offline exported-array consistency check is relative $10^{-10}$, with exact zero and NaN-mask agreement; it does not relax any solver tolerances. Local result: 17/17 gates, 53 benchmark source/data files, 230 actual HDF5 files and ten actual inputs rehashed; the 672 CHIANTI hashes agree between the earlier actual-data ledgers, but the full database was not available for live-file rehashing locally. Maximum relative errors: CIE/PIE ledger contraction 6.327e-16, dark CIE common-grid replay 1.5635e-14, history ledger contraction 6.0500e-14, final radial NPZ/CSV and volume contraction 1.6905e-11; history CSV and prior state/power parity exactly zero. Nine new tests, 86 combined focused tests passed, 1103 total collected. No production kernels changed.

At $10^8$ K the ISM dark case has modern/GF2012=1.203874; modern electron-ion free-free alone is 1.177419 times the entire GF2012 coefficient, and 97.8025% of the modern ledger. H and He contribute 93.6391% of the signed total excess. Per-ion GF2012 total vs modern free-free (erg cm3/s): H II 1.3700e-23 vs 1.63898149e-23; He III 5.6200e-23 vs 6.81347100e-23. This identifies fully stripped H and He as the principal source of the high-temperature difference in this composition, but GF2012 has no separate process-level continuum export here. Dividing the GF2012 total by the modern free-free prefactor yields a total-equivalent Gaunt factor, not a measured GF2012 Gaunt factor. Do not claim a specific historical continuum formula error. The final NEI and NEI+PIE integrated cooling deficits are mainly oxygen and neon contributions; the final RT deficit is mainly oxygen and hydrogen. Signed differences are relative to the entire matched GF2012 cooling, not individual element ratios. The final CIE agreement hides cancellation, especially carbon (+7.016 percentage points), hydrogen (-3.680) and sulfur (-2.892). All five production final states have complete floor-boundary coverage; across all snapshots 101432 strict and 229386 boundary states are evaluated, with 6134 unevaluated states. The M12.5i.3 cutoff, CIE interpolation, RT heating and wedge precision limitations remain in force. These are partial low-density electron thermal losses, not emitted spectral luminosities or applied capped source energies. No photon conservation or new thermal root is asserted.

```bash
# EVIDENCE must contain the six original artifacts-v0.6.4-m12.5i*.tar.gz files.
EVIDENCE="$PWD"
BENCH="$PWD/../superwind-1d-benchmark"
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python -u qualification/rt/qualify_m12_5i6.py \
  --evidence-dir "$EVIDENCE" --benchmark-root "$BENCH" \
  --runs-root "$BENCH/runs" --chianti-root ./chianti \
  --out m12_5i6.json --out-dir m12_5i6-integrated
```

Expected 17/17 integrated-evidence gates. Optional `--no-plots` skips only figure generation. Outputs: JSON acceptance record (observed and expected archive hashes, gates, metrics, verified live-file counts, final element/ion differences, high-temperature diagnostic), final comparison and ionic-difference CSV files, consolidated CIE and PIE coefficient/ratio figures, radial evolution ratios and elemental difference figures in PNG/EPS/PDF. Preserve original archives separately; the expensive historical scientific replays are deferred to M12.5j. M12.5i.6 does not claim to rerun the preceding 111 gates. Full regression and live CHIANTI hash verification remain workstation acceptance steps.

## M12.5j — Final scientific qualification and private v0.6.4 freeze (candidate)

M12.5i.6 is accepted: 17/17 integrated gates, 86 focused tests, 1103 full regression passes in 79.57 s, zero failures or skips and all 965 live input files verified. The returned original archive is preserved. M12.5j adds an independent staged freeze driver (`qualification/rt/qualify_m12_5j.py`) and twelve regression tests; expected complete count 1115. No production kernels, atomic data, solver defaults or existing tolerances are changed. The private candidate source and historical archive manifests pin the reconstructed input bytes; three failed historical candidates remain explicitly superseded. The large i.5 radial archive remains external.

The final qualification runs preflight, native C++17/OpenMP and Fortran build, exact full regression, scientific replay, host wheel/source installation and documentation rendering. The replay uses the accepted original qualifiers; c includes b and i.1a includes f.2a/g.1/h/i.1, so those expensive children are not run again separately. Independent PIE and radial replay comparisons preserve exact masks and compare significant cooling/heating at 1e-8 and population row L1 at 1e-7, with the prior 1e-10 exported-array closure criterion unchanged. The existing physical tolerances are not relaxed. Full scientific replay requires CHIANTI 11.0.2 and original Athena++ benchmark/run data. No new Athena++ simulations are needed. Independent parent qualifiers still prepare their own atomic tables; caching is deferred to M12.5k. Stages have hash-bound receipts and can be run separately; a final PASS requires all six passing stages, verified live inputs and unchanged source/native libraries. The host distribution and documentation checks do not authorize publication or guarantee all platforms. Documentation builds existing generated assets without rerunning data-dependent examples.

```bash
BENCH="$PWD/../superwind-1d-benchmark"
python -u qualification/rt/qualify_m12_5j.py --stage all \
    --out-dir m12_5j-freeze --evidence-dir "$PWD" \
    --chianti-root ./chianti --benchmark-root "$BENCH" \
    --runs-root "$BENCH/runs" --threads 8
```

See `qualification/rt/M12_5J_FREEZE.md` for prerequisites, individual stages, reproducibility and evidence collection. A candidate preflight is not a completed scientific freeze. After workstation acceptance, clean the private tree, retaining immutable evidence externally. The agreed next development version is v0.6.5 M12.5k (fully tabulated six-process modern cooling, persistent cache, NumPy and native C++17/OpenMP, total-only optimization and GF2012 performance benchmarks). M12.6/v0.6.6 is photon-conserving radial RT1D; M12.7/v0.6.7 is coupled radial ionization and thermal RT. Modern direct physics is the reference, not forced agreement with GF2012.

## v0.6.5 — M12.5k.1 (private development candidate, 2026-12-15)

M12.5j is accepted for v0.6.4: six stage receipts, 1115 passing tests with zero failures/skips, scientific replay 3302.42 s, warning-strict Sphinx and both LaTeX documents, host wheel and sdist installation. Publication remains unauthorized. Both documentation-only amendments preserved the unchanged native and scientific evidence. The original amended manifest is `571a4c246a521df3c7b8411b756f59e6f4db92a55e96d20d0c0e32c6127aba77`; all 1614 entries were recovered and independently hashed. The immutable v0.6.4 tree and original evidence archives are separate from this active tree. See `qualification/private/m12_5j_frozen/cleanup.json` and `M12_5K1_STATUS.md` in `qualification/rt/`.

M12.5k.1 adds `rt.prepare_modern_cooling_nodes(chianti_root)` returning `ModernCoolingNodes`. Default grid: 801 warm log-temperature nodes (1e4–1e8 K), ten elements (H, He, C, N, O, Ne, Mg, Si, S, Fe), 112 ascending-charge stages, six processes (CEL, DI, EA, RR, DR, ff), float64 coefficients in erg cm^3 s^-1 per electron and ion. Coefficient storage is 4,306,176 bytes (4.11 MiB), excluding masks and metadata. Reuses the accepted RobustChiantiCooling partial bound-network, inverted-radiative exclusion, generalized metastable, total-recombination omission, Mao fallback and clipped Sutherland policies. All masks and raw atomic source hashes are retained; no extrapolation or invented coefficients. Node arrays are owned/read-only and reject invalid shapes, nonfinite/negative coefficients, invalid log grid and inconsistent zero/mask contracts.

```python
from chianti_tools import rt
nodes = rt.prepare_modern_cooling_nodes('/path/to/chianti11')
print(nodes.coefficients.shape)  # (801, 112, 6)
print(nodes.processes)  # ('cel', 'di', 'ea', 'rr', 'dr', 'ff')
```

The qualification driver checks actual CHIANTI data and six frozen abundance-weighted CIE curves at 81 nominally matching nodes (temperature rounding allowance 5e-14; no interpolation). The initial numeric target is 1e-12 with a per-row/process negligible coefficient floor. Actual-data execution remains pending; 15 new and 38 combined local focused tests passed; 1130 collected, full local regression interrupted by the execution limit with no final result. All five native libraries rebuilt locally. The NPZ produced by qualification is evidence only, not a supported cache. Off-grid interpolation, grid refinement, persistent cache loading, runtime NumPy/native contraction, performance benchmarking, radial replay and thermal API are k.2–k.9, not implemented yet. There is no finite-density, arbitrary cold interpolation, photon conservation, new Athena++ run or public release claim.


## v0.6.5 — M12.5k.2 (private development candidate, 2026-12-15)

M12.5k.1 is accepted according to the returned workstation results recorded in the December 15 conversation: 8/8 scientific gates, 38 focused passes, 1130 full passes without skips/failures, 446.53 s node preparation. The reported maximum ionic/process/total frozen-node replay errors are 7.2653e-14, 7.0421e-15 and 2.2980e-15. Original k.1 evidence remains an external immutable prerequisite; this reconstruction has not rerun that qualification. Earlier pending statuses below are historical.

M12.5k.2 adds `rt.interpolate_modern_cooling_nodes(nodes, temperature_K, method="log_log")`, `rt.modern_cooling_guard_temperatures(nodes)`, and `rt.merge_modern_cooling_nodes(*tables)`. The immutable result retains all six processes, the original 112-stage layout, units, atomic hashes and static/dynamic masks. Linear-linear, log-linear and log-log are selectable; exact nodes copy bit-for-bit, two positive endpoints use logarithmic coefficients for log-log, and zero endpoints fall back to log-linear without an artificial coefficient floor. Extrapolation is rejected. Direct guard nodes bracket the H/He Mao and Fe XXVII Sutherland coverage boundaries; in a narrow interval with changed masks, use the correct policy branch's endpoint, not a blend. Wider unguarded cross-policy queries raise. See `qualification/rt/M12_5K2_STATUS.md` for guard preparation, merge and usage.

The new qualifier `qualification/rt/qualify_m12_5k2.py` reuses original k.1 evidence, evaluates 201/401/801/1601/3201 base grids with direct guards, and compares three interpolation methods against 812 independent direct temperatures and ten frozen final radial exports. Four verified resumable blocks cover 3220 new temperatures. Off-grid direct comparison is distinct from the partly interpolated archived radial reference. The proposed numerical gates are 0.1% significant total and integrated radial cooling, 0.5% significant ionic and abundance-weighted process cooling, exact node and mask reconstruction, zero preservation and no negative coefficients or extrapolation. The smallest passing guarded table is selected; no passing candidate means no selected export. The explicit negligible-term denominator is 1e-12 of the reference channel peak (minimum 1e-300), with all-zero channels required to stay zero. No coefficient floor is applied. The 34 new tests and 72 combined focused tests pass locally (focused 1.13 s). The complete local regression reports 1136 passed, 28 skipped, zero failed in 59.25 s; the workstation target is 1164 without skips. All five native libraries built. Both LaTeX documents rendered through the accepted DVI/PS/PDF workflow. The static Sphinx API reference was regenerated; strict HTML rendering was not executed because Sphinx is unavailable in this environment. Actual CHIANTI convergence and grid selection remain pending. M12.5k.3 persistent cache and k.4–k.9 runtime/performance qualification remain planned. No changes to predecessor direct kernels and no public release authorization.

## v0.6.5 — M12.5k.3 (private development candidate, 2026-12-15)

M12.5k.2 accepted: 12/12 live gates, 1164 regression passes; selected 801 base + 8 guard nodes, policy-aware log-log. M12.5k.3 adds `rt.import_modern_cooling_evidence`, `rt.save_modern_cooling_cache`, `rt.load_modern_cooling_cache` and `rt.verify_modern_cooling_atomic_sources`. The schema-1 compressed NPZ retains the exact qualified 809 × 112 × 6 binary64 coefficients and all six masks, with canonical metadata, independent pinned array hashes, 672 atomic hashes, core kernel hashes, and evidence provenance. Default loading requires live CHIANTI verification; explicit `verify=False` is offline inspection only. No silent rebuild, arbitrary table acceptance or physics changes. Atomic same-directory replacement is validated before commit. Actual accepted export round-tripped bit-for-bit locally; 11 offline gates and 2833 interpolation queries passed. 29 new and 101 combined focused tests passed; native builds successful; full local regression interrupted, workstation target 1193. Live 13-gate qualification pending. See `qualification/rt/M12_5K3_STATUS.md`.

```python
from chianti_tools import rt
nodes = rt.import_modern_cooling_evidence('artifacts-v0.6.5-m12.5k2.tar.gz')
rt.save_modern_cooling_cache(nodes, 'modern_cooling_chianti11.0.2_warm_801.npz')
nodes = rt.load_modern_cooling_cache('modern_cooling_chianti11.0.2_warm_801.npz', chianti_root='/path/to/chianti11')
```

## v0.6.5 — M12.5k.4 (private development candidate, 2026-12-15)

M12.5k.3 accepted: 13/13 live gates, 1193 full regression passes; fully verified cache loading median 0.62241 s. The accepted 809-node table is unchanged. M12.5k.4 adds `rt.ModernCoolingEvaluation` and `rt.evaluate_modern_cooling_table`. A supplied `rt.PlasmaState` is processed in bounded chunks (default 1024), using the existing policy-aware interpolator, charge-neutral electron density and vectorized ionic contraction. Process and total cooling are in erg cm^-3 s^-1; no equilibrium solve, extrapolation, external EOS electron density or artificial zero filling. All outputs are read-only, with static masks and atomic provenance; dynamic mask output may be explicitly omitted without changing the calculation. No total-only optimization or native runtime contraction yet. Local 31 new and 132 combined focused tests passed. Actual-cache offline qualification: 10/10 gates, 1766 scalar-reference comparisons including archived CIE/PIE populations, maximum relative parity error 2.5321e-15. Full local regression interrupted after 23%; workstation target 1224 tests. Live source rehash and ten original radial records remain pending. No predecessor scientific qualifier repeated. See `qualification/rt/M12_5K4_STATUS.md` for commands, evidence and limitations.

```python
from chianti_tools import rt
nodes = rt.load_modern_cooling_cache(cache_path, chianti_root=chianti_root)
result = rt.evaluate_modern_cooling_table(nodes, plasma, chunk_size=1024)
print(result.total_cooling, result.process_cooling)
# Optional: return_dynamic_masks=False reduces output storage only.
```



## v0.6.5 — M12.5k.5 (private development candidate, 2026-12-15)

M12.5k.4 accepted: 13/13 live gates and 1224 full regression passes. M12.5k.5 adds an additive native cooling ABI in libctrt (C++17/OpenMP) and explicit `backend="native"`, `threads` and `library` options to `rt.evaluate_modern_cooling_table`. NumPy remains the default. The fused cell loop uses six process accumulators, retains atomic masks and charge-neutral density, preserves structural zeros and guarded interpolation, and uses no chunk-sized coefficient buffer. Native cutoffs are prepared from the exact accepted NumPy binary64 policy predicates; no direct physics or cache schema changed. Local 32 new tests and 164 focused tests passed. Actual-cache offline qualifier passed 16 gates, including 809 bit-identical nodes, 800 off-grid coefficient comparisons (maximum relative error 1.1523e-13), 1766 contraction states, 100000-cell comparison, and thread-count/serial parity. Standalone serial C++ ABI example passed. Live atomic/radial qualification and full workstation regression target of 1256 remain pending. See `qualification/rt/M12_5K5_STATUS.md` for commands and limitations. No earlier scientific replay or public release authorization.

```python
result = rt.evaluate_modern_cooling_table(
    nodes, plasma, backend="native", threads=8,
    return_dynamic_masks=False)
```



## v0.6.5 — M12.5k.6 (private development candidate, 2026-12-15)

M12.5k.5 accepted: 19/19 live gates and 1256 full regression passes after restoring the original frozen README. M12.5k.6 adds an owned native prepared table with precomputed logarithmic coefficients and interval metadata, and exact total-only evaluation. Six process contributions are still independently interpolated and accumulated in the accepted order; no pre-summed approximation is enabled. The cache schema, direct physics and six-process numerical reference are unchanged. Load and verify the accepted 809-node cache once, prepare once, and reuse the handle across supplied plasma states. Total cooling is in erg cm^-3 s^-1 and electron density in cm^-3. Static masks and provenance remain attached; dynamic masks and process outputs are omitted. Use the six-process API for those diagnostics.

```python
from chianti_tools import rt
nodes = rt.load_modern_cooling_cache(cache_path, chianti_root=chianti_root)
with rt.prepare_modern_cooling_total(nodes, method="log_log") as table:
    result = table.evaluate(plasma, threads=8)
    print(result.total_cooling, result.electron_density_cm3)
```

Local evidence: 40 new tests, 205 focused passes including frozen-source integrity, full regression 1268 passed and 28 skipped (64.80 s), and 25/25 offline actual-cache gates. Exact native total and electron density were bit-identical to the six-process reference on tested states. Matched warmed 100000-cell eight-thread median speedup 2.35x; fixed owned native table 10340728 bytes; numerical outputs 16 instead of 64 bytes per cell. The diagnostic pre-summed study reused 812 archived direct temperatures (maximum ionic total error 0.05661% versus direct); it is not a production option. Live atomic and radial checks and 1296-test workstation regression remain pending. No predecessor scientific replay or public release authorization. See `qualification/rt/M12_5K6_STATUS.md`.



## v0.6.5 — M12.5k.7 (private benchmark candidate, 2026-12-15)

M12.5k.6 accepted (28/28 scientific gates, 1296 regression passes). The additive qualification benchmark compares GF2012 full and total-only NumPy adapters, modern NumPy, native six-process and prepared native total-only evaluation on identical supplied plasma states. No production cooling kernels or atomic data changed. Initialization, warmed runtime, memory, numerical parity and physical differences are recorded separately. GF2012 has no qualified native path here. Local final benchmark: 20/20 offline gates, 115 timing rows, 60 memory rows, maximum relative parity error 1.58e-14. Full local regression: 1300 passed, 28 skipped; workstation target 1328. Full live matrix and radial checks pending. See `qualification/rt/M12_5K7_STATUS.md` for commands and limitations.

## v0.6.5 — M12.5k.8 (private radial replay candidate, 2026-12-15)

M12.5k.7 is accepted (24/24 workstation gates, 1331 regression passes, full one-million-cell matrix). M12.5k.8 adds the actual archived Athena++ superwind radial replay qualifier, reusing the 809-node log-log coefficient cache and a single native prepared total-only handle. All five production and five smoke runs (115 paired snapshots, 235520 cells) are replayed with both strict-warm and floor-boundary policies. Same-state NumPy, native six-process, prepared serial/OpenMP and matched GF2012 comparisons retain the original hydro/ionic state, separate historical diagnostics, exact spherical volumes and explicit excluded-cell masks. Final integrated powers match accepted M12.5k.7 evidence within 3.34e-16; maximum all-time numerical error 1.52e-14. Local 17/17 offline gates and 10 new unittest cases passed; live CHIANTI identity and full workstation regression remain pending. No earlier scientific qualifier rerun or production physics changes. Athena++ is the preferred integration target; FLASH/MAIHEM is deferred, AthenaPK/AthenaK are future 3D GPU targets. See `qualification/rt/M12_5K8_STATUS.md` for commands and limitations.

## v0.6.5 — M12.5k.9 (private native thermal interface candidate, 2026-12-15)

M12.5k.8 is accepted (19/19 live gates, 1341 full regression passes, 14 subtests and all 115 actual snapshot pairs). M12.5k.9 adds an independent C++17 thermal ABI and move-only RAII table owner, pinned SHA-256 native 809-node bundle loader, cell and batched rates and source steps, constant supplied heating and heat capacity, adaptive backward Euler with step doubling, explicit floor energy ledger, strict warm-domain failure statuses, shared immutable table/thread-safe evaluation and standalone native example. Fixed density and ionic populations; no EOS, ionization, RT or hydro evolution. Local 18/18 offline gates and 14 new unittest tests passed; 160 sampled actual superwind states gave exact initial-rate parity, identical serial/OpenMP records, maximum energy-ledger error 1.423e-14 and max final-temperature difference 1.034e-5 versus refined steps. Stable stiff linear manufactured equilibrium tested at dt/tau=1000. Live atomic provenance and full regression pending; actual Athena++ integration and GPU port not claimed. Athena++ is the priority; FLASH deferred. See `qualification/rt/M12_5K9_STATUS.md`.
 
### Prescribed-opacity radial photon transport (M12.6b)

Import `SphericalShellGrid` and `transport_photons` from
`chianti_tools.rt.radial_transport`. Supply nonnegative strictly increasing
radial faces (cm), shell-major absorption coefficients (cm^-1), and incident
group photon luminosities (photons/s). The result contains face luminosities,
shell absorbed rates and optical depths, with group-wise photon closure.
Flux at zero radius is undefined. No missing opacity fallback, energy
deposition or ionization evolution is implied. See the standalone
`examples/rt_radial_prescribed_opacity.py` example.


## M12.6c — Cell-local ionic opacity (2026-12-15)

M12.6a/b workstation qualification is accepted (23/23 and 13/13 gates;
15 focused tests); its receipts and source manifest are preserved. M12.5
remains frozen. New M12.6c implementation and local qualification: 19/19
focused unittest tests, 26/26 gates, 2048 shells, 112 ionic stages, maximum
opacity discrepancy 1.932e-15 and group photon closure 3.431e-14.
Workstation M12.6c acceptance remains pending.

Use `PreparedIonicOpacity` from `chianti_tools.rt.radial_opacity` with the
accepted Verner atomic files, a fixed ion layout and energy grid. Choose
`align_thresholds=True` before binning the incident SED on the returned grid.
Supply cell-local density and ionic fractions with a shared abundance vector
using `PlasmaState`. The native OpenMP or NumPy opacity contraction feeds
the existing photon-conserving radial march. No ionization or heating
calculation is introduced. See `examples/rt_radial_ionic_opacity.py` and
`qualification/rt/M12_6C_STATUS.md`. Next: M12.6d.


## M12.6d — Species-resolved absorption and primary photoionization (2026-12-15)

M12.6c workstation evidence accepted (26/26 gates, 19 tests); prior
science unchanged. New M12.6d local result: 21/21 focused tests and
25/25 gates. 2048 radial cells, 112 ion stages; maximum global group
photon closure 3.453e-14 and gamma scaled error 1.057e-15. Workstation
acceptance pending.

Use `evaluate_primary_photoionization` from
`chianti_tools.rt.radial_photoionization` with the prepared ionic
opacity, shell grid, prescribed plasma and grouped source. It partitions
absorbed photons by species opacity, reports integrated species rates,
volumetric primary events and per-target gamma using exact shell-average
direct flux including the transparent limit. Zero population does not
force the test-particle gamma to zero. Optional group-resolved absorption
has an allocation cap; default avoids the full species cube. No energy
deposition, Auger/secondary branching or ion evolution yet. The new
partition is NumPy and uses the accepted native/NumPy opacity backend.
See `qualification/rt/M12_6D_STATUS.md` and
`examples/rt_radial_primary_photoionization.py`. Next M12.6e.


## M12.6e — Frequency-group energy ledger and deposition (2026-12-15)

M12.6d workstation evidence accepted (25/25 gates, 21 tests).
New opt-in `PreparedRadialEnergy` from
`chianti_tools.rt.radial_energy` propagates photon and energy moments
independently, partitions absorbed power by species, and uses the actual
energy moment for primary kinetic/binding energy. Modes: primary
(hybrid/subshell, unresolved electron and binding budgets); fs10
(subshell primary deposition); detailed (subshell, accepted KM93,
CHIANTI IP and FS10 primary/Auger deposition). Known fluorescence,
ionic potential, secondary channels, excitation and signed unresolved
budgets are distinct. Ly-alpha is a subset of excitation. Zero
placeholders in unevaluated channels are not physical zero claims.
No net thermal solve or diffuse transfer.

19 focused tests and 19 local gates passed, 2048 shells, 112 ions.
Full CHIANTI-backed detailed atomic adapter qualification pending
workstation (5 detailed gates plus full completion). Local receipt
explicitly local_pass=true, pass=false. See
`qualification/rt/M12_6E_STATUS.md` and
`examples/rt_radial_energy.py`. Next M12.6f after full acceptance.


## M12.6f — Energy-grid and radial-grid convergence (2026-12-15)

M12.6e workstation qualification is accepted (24/24 gates and 19 focused
tests). Its exact receipt and immutable source manifest are retained;
no earlier science is repeated. New opt-in convergence utilities:
`chianti_tools.rt.radial_convergence` and
`qualification/rt/qualify_m12_6f.py`.

The study uses common diagnostic energy bands, threshold-aligned
logarithmic grids, independent pointwise continuum quadrature and an
independent analytic optical-depth integral for affine radial ionic
densities. Rates, energy budgets, transmitted spectra and mean photon
energy are compared on common bands and nested diagnostic shells.
The maximum channel-scaled error targets are 0.5% in energy and 0.1%
in radius, with a 1e-8 global significance floor. A passing candidate
requires two finer passing candidates. FS10 and detailed deposition
use separately refined grouped references. The actual group count
includes all inserted edges. Nominal 30 is a threshold-aligned base
grid, not the historical unaligned 30-bin implementation.

Scope: prescribed populations, controlled soft/hard spectra and
affine radial profiles; no hydro convergence, ionization iteration,
or universal grid guarantee. The accepted M12.5 cooling and M12.6a–e
runtime implementations are unchanged. See
`qualification/rt/M12_6F_STATUS.md` for measured results and
workstation qualification instructions. Next M12.6g only after
M12.6f acceptance.

### M12.6g — Native radial transport (candidate; workstation acceptance pending)

M12.6f is accepted on the workstation (37/37 qualification gates, 20
focused tests); its scientific convergence results are inherited unchanged.
M12.6g adds a separate C++17 radial C ABI (`ct_rt_radial.hpp`), OpenMP
parallelism across independent energy groups and a Python opt-in adapter
(`chianti_tools.rt.radial_native`). Shells remain causal; photon and energy
luminosities are marched independently using fixed group opacity.
The accepted NumPy reference and all previous physics kernels are unchanged.
Build with `make -f Makefile.radial rt-radial OPENMP=1` in
`src/chianti_tools/cpp` (serial and static variants also available).
The legacy Makefile and its targets are unchanged; rebuilding with the
legacy `rt` target alone omits the new ABI. Full diagnostics are optional;
reduced output contains only escape, absorbed fraction and closure per
group. Species absorption, secondary deposition, time-dependent ionization,
hydrodynamic coupling and GPU execution are not newly native-qualified.
See `qualification/rt/M12_6G_STATUS.md` for the new qualification.
M12.6h (actual archived superwind RT post-processing) follows acceptance.

### M12.6h — Archived Athena++ superwind RT replay (candidate)

M12.6g is workstation accepted (20/20 tests, 25/25 gates). M12.6h adds
`chianti_tools.rt.superwind_rt` and the archive-specific qualifier:
fixed archived stellar spectrum without endpoint extrapolation, actual
2,048-shell geometry, unchanged prescribed populations, native direct
photon/energy replay and final-profile FS10/detailed deposition. The
five model families share an explicit post-processing illumination;
this is not the historical source-step evolution. The new replay-only
deposition tail guard records negligible dropped deposition power as
unresolved, while direct absorption is unchanged. No accepted science
kernel or prior qualification is modified or repeated. Local fallback
uses accepted final-profile NPZ evidence; full raw HDF5 and CHIANTI
detailed evaluation require workstation qualification. See
`qualification/rt/M12_6H_STATUS.md`. M12.6i follows H acceptance.
