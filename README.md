# chianti-tools

**Tools for Plasma Diagnostics, Spectral Synthesis, and Photoionization Modeling Using the CHIANTI Atomic Database**

[![PyPI](https://img.shields.io/pypi/v/chianti-tools.svg)](https://pypi.org/project/chianti-tools/)
[![Python versions](https://img.shields.io/pypi/pyversions/chianti-tools.svg)](https://pypi.org/project/chianti-tools/)
[![Conda-forge version](https://anaconda.org/conda-forge/chianti-tools/badges/version.svg)](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview)
[![Conda-forge platforms](https://anaconda.org/conda-forge/chianti-tools/badges/platforms.svg)](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview)
[![Conda-forge downloads](https://anaconda.org/conda-forge/chianti-tools/badges/downloads.svg)](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview)
[![Documentation](https://readthedocs.org/projects/chianti-tools/badge/?version=latest)](https://chianti-tools.readthedocs.io/en/latest/)
[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

[Documentation](https://chianti-tools.readthedocs.io/en/latest/) · [PyPI](https://pypi.org/project/chianti-tools/) · [Conda-forge](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview) · [Conda-forge feedstock](https://github.com/conda-forge/chianti-tools-feedstock) · [Source repository](https://github.com/chianti-tools/chianti-tools)

## Capabilities

- **Plasma diagnostics:** atomic level populations, collisionally excited and recombination-line emissivities, electron temperature and density diagnostics, ionic and elemental abundances, extinction, and ionization correction factors.
- **Spectral synthesis:** UV, optical, and X-ray emission and selected absorption spectra, line luminosities, synthetic maps, velocity profiles and moments, PV/PPV cubes, FITS/WCS products, and idealized instrumental response.
- **Ionization and thermal modeling:** collisional and photoionization equilibrium (CIE/PIE), explicit spectral energy distributions (SEDs), ionizing radiation fields, atomic opacities, radiative heating and cooling, and opt-in thermal equilibrium calculations.
- **Radiative transfer:** spherical 1D and bounded 3D frequency-dependent direct transport, bound-free and selected bound-bound opacity, continuum and line attenuation, and coupled fixed-temperature opacity–ionization feedback on qualified pathways.
- **HD/MHD simulation post-processing:** conservative uniform, adaptive and native AMR geometry, Athena++/AthenaK/AthenaPK readers (including BlackHoleWeather's AthenaPK-derived RHDF data), hybrid PIE+CIE workflows, and distributed MPI/OpenMP implementations with checkpoint/restart support on selected pathways.

The package supports both optically thin and partially optically thick hybrid PIE+CIE post-processing through frequency-dependent direct attenuation and bounded opacity–ionization feedback. It does not yet establish globally self-consistent, full-native 3D transfer. The adaptive BlackHoleWeather 33-line reference uses a prescribed radiation field, while coupled native PIE has been qualified on controlled 512–4096-leaf subdomains. Diffuse radiation, resonant redistribution, fully coupled moving-line feedback, and full native-scale thermal or hydrodynamic feedback remain outside the integrated scientific qualification.

An optional native axial observer batch operator integrates ordered direct emission and extinction with bounded ray workspaces, component-resolved ledgers and field-only or spatial outputs. It shares group opacity across line and continuum tracers; it does not include foreground screens, diffuse reinjection or population feedback.

The core package is lightweight; additional data and optional dependencies are required for some workflows. Experimental pathways have explicit scope and data-coverage limitations. Public distributions do not bundle private workstation evidence or frozen population checkpoints. The restored supplementary atomic-data candidate retains the original source-specific terms; redistribution clearance remains pending.

## v0.6.14 scientific status

The M12.14.5 scoped application freeze accepts the 4096-cell fixed-temperature BlackHoleWeather pilot using a frozen coarse shielding field, including 512 exact retained cells and 3584 new solutions. See [scientific acceptance](docs/M12.14.5-acceptance.md) and [public/private qualification boundary](qualification/PRIVATE_EVIDENCE.md). General coupled diffuse RT–PIE and hydrodynamic feedback are not qualified.

## Installation

Python 3.10 or newer is required; CPython 3.10–3.13 are the release qualification targets. NumPy (>=1.22) and SciPy (>=1.14.1) are core runtime dependencies and are installed automatically by pip. Python 3.9 is no longer supported.

### Install from PyPI

Published portable wheels are available via [PyPI](https://pypi.org/project/chianti-tools/):

```bash
python -m pip install chianti-tools
chianti-tools doctor --json
```

### Install from Conda-forge

Published Conda packages are available from [conda-forge](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview):

```bash
conda install -c conda-forge chianti-tools
chianti-tools doctor --json
```

### Platform support

| Platform | Native / PyPI qualification | Conda-forge |
|---|---|---|
| Linux x86-64 | Accepted | Available (`linux-64`) |
| Linux ARM64 (`aarch64`) | Accepted | Available (`linux-aarch64`) |
| macOS Apple Silicon | Accepted | Available (`osx-arm64`) |
| macOS Intel | Accepted | Available (`osx-64`) |
| Windows x86-64 (MinGW UCRT64) | Accepted | Available (`win-64`) |

The native/PyPI column refers to previously accepted platform qualification,
not a fresh five-platform qualification of v0.6.14. Conda-forge lists v0.6.10
on all five platforms as of 2026-12-29; the channel version may differ from
the latest source or PyPI version. See the [release qualification notes](qualification/release/README.md),
[Conda package files](https://anaconda.org/channels/conda-forge/packages/chianti-tools/overview), [feedstock](https://github.com/conda-forge/chianti-tools-feedstock),
and [Conda packaging](docs/developer/conda_packaging.md).

### Install from source

From a source checkout:

```bash
pip install .
```

Source builds require GNU Make, a C++17 compiler, and GNU Fortran. On Linux
install GCC/GFortran (e.g. `sudo apt install build-essential gfortran`);
on macOS use Clang and GNU Fortran (e.g. Homebrew GCC); on Windows use
MinGW-w64 UCRT64 Make/GCC/GFortran and native CPython. Set
`CHIANTI_TOOLS_DLL_DIRS` to the UCRT64 bin directory if needed for local
DLL dependencies.

The default `CHIANTI_TOOLS_NATIVE=required` builds all three ctypes libraries
in a temporary source-only staging tree and fails if compilation fails.
`CHIANTI_TOOLS_NATIVE=off` explicitly builds Python-only. Both legacy truthy
skip variables remain supported; conflicting settings are rejected.
`CHIANTI_TOOLS_NATIVE_JOBS` (default 2), `CHIANTI_TOOLS_MAKE`, and the existing
compiler/flag environment variables are supported.

Local wheels use `py3-none-<host platform>` (no CPython ABI dependency);
Python-only wheels use `py3-none-any`. These locally built native wheels are not repaired portable release wheels; the published PyPI wheels are repaired by the release workflow. External CHIANTI/RC
databases are not bundled. This candidate installs the restored supplementary atomic-data inventory from `atomic/` (see its README and hash manifest). Review individual data rights before public distribution.

Check compiled backend status with:

```python
import chianti_tools as ct
print(ct.compiled_backend_status())
```

A compiled backend is considered usable only if its shared library exists, loads on the current machine, and exposes all required symbols. This catches stale `.so` files copied from another computer or built for an incompatible compiler/runtime.

### Native runtime diagnostics

```bash
chianti-tools doctor
chianti-tools doctor --json
# From an uninstalled source checkout:
PYTHONPATH=src python -m chianti_tools.cli doctor
```

Doctor checks all three backends without accessing or downloading atomic data.
It exits 0 when all three are usable, 1 otherwise. The
`compiled_backend_status()` dictionary retains the `cpp` and `f90` keys
and adds `pie`. Status distinguishes file discovery, OS loading, and missing
required symbols; `usable` requires all three. Older PIE libraries may still
work for individual features that only require a subset of modern exports.

| Backend | Linux | macOS | Windows |
| --- | --- | --- | --- |
| C++ CEL | libctcel.so | libctcel.dylib | ctcel.dll |
| C++ PIE | libctpie.so | libctpie.dylib | ctpie.dll |
| Fortran CEL | libctcel_f90.so | libctcel_f90.dylib | ctcel_f90.dll |

The installed package root and source backend directories are searched using
host-native names. Existing CEL `ctpop` names and PIE `pieicf_hheo` names
remain supported; PIE also retains its working-directory fallback.
Environment overrides are `CHIANTI_TOOLS_CEL_CPP_LIB`,
`CHIANTI_TOOLS_CEL_F90_LIB`, and `CHIANTI_TOOLS_PIE_CPP_LIB` (legacy aliases
`CHIANTI_TOOLS_CPP_LIB`, `CHIANTI_TOOLS_F90_LIB`, and
`CHIANTI_TOOLS_PIE_LIB`). A primary variable takes precedence over its alias;
a nonexistent environment path falls back to normal discovery. An explicitly
passed PIE library path remains strict. Set overrides before the first
native call; CEL wrappers retain their previously loaded handles.

On Windows, dependency directories are registered through
`os.add_dll_directory`: the selected library directory, package/backend and
vendored library directories, Python/Conda runtime directories, and
`MINGW_PREFIX/bin` if configured. Additional directories may be supplied in
`CHIANTI_TOOLS_DLL_DIRS` (semicolon-separated on Windows). Use only trusted
directories. Runtime loading does not modify PATH.

Native libraries use the existing GNU Make toolchain. The optional AMR and RT libraries are built separately; public distribution qualification is version-specific.

### Pure-Python opt-out install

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

```cmd
REM Command Prompt
set CHIANTI_TOOLS_NATIVE=off
pip install --no-binary chianti-tools chianti-tools
```

A skipped-backend install still supports pure-Python functionality such as recombination-line emissivities and abundances, vectorized RL MC, ICF/ADF sample propagation, table utilities, extinction helpers, and He I temperature diagnostics. It does not provide `diag_solver="cpp_fast"`, `diag_solver="f90_fast"`, `pop_solver="cpp_fast"`, or `pop_solver="f90_fast"`; explicit requests for those compiled solvers raise a clear error.

Prebuilt wheels, when available, are installed as-is by pip. The skip variable affects source builds; it does not remove compiled libraries from a wheel that already contains them.




For development (PEP 660 strict editable link tree, including generated
native libraries; existing source Python edits are live):

```bash
pip install -e ".[dev]"
```

Reinstall after changing C++/Fortran sources or adding Python modules.
Do not delete the editable link tree under `build/` while using this install.
For source-tree native regression tests, run the qualification scripts
rather than relying on editable installation (the test suite intentionally
imports the source tree). For installed-package qualification run
`python qualification/packaging/qualify_packaging.py <new-output-directory>`.
Set `SOURCE_DATE_EPOCH` to a fixed Unix timestamp for reproducible archives;
the qualification script does so automatically.

Optional plotting examples use Matplotlib:

```bash
pip install chianti-tools[plot]
```

## Data setup

`chianti-tools` works with raw CHIANTI directory trees.  Core CEL calculations only require the level, transition, and collision-strength files used by the n-level solver:

| CHIANTI layout | Level file | A-value file | Collision file |
|---|---|---|---|
| CHIANTI 6/7 | `.elvlc` | `.wgfa` | `.splups` |
| CHIANTI 8/9/10/11 | `.elvlc` | `.wgfa` | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.elvlc` | `.wgfa` | `.splups` |

Download or update CHIANTI data from Python:

```python
import chianti_tools as ct

ct.download_chianti()  # qualified CHIANTI 11.0.2, full tree
ct.download_chianti("10", overwrite=True)
ct.update_chianti()  # reinstall qualified 11.0.2
```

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

Downloaded roots are saved in the package `datapath` file.  For scripts, CI, and batch jobs, disable interactive download prompts with:

```bash
export CHIANTI_TOOLS_NO_PROMPT=1
```

You can also override roots explicitly:

```python
ct.set_root("/path/to/chianti")
rc.set_rc_root("/path/to/rc_data")
```

A cleaned/minimal CHIANTI tree is enough for `chianti-tools` CEL calculations.  ChiantiPy benchmarks require a full, uncleaned CHIANTI tree through `XUVTOP`.

Cleaned CHIANTI downloads retain `chianti/abundance/` and all nested abundance tables and references (v0.5.7 onward). Previously removed files must be restored from the original database. Use an explicit mixture for synthetic observations.


### Supplementary atomic and recombination-line data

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

## Quick start

```python
import chianti_tools as ct
from chianti_tools import rc, synth, rt
print(ct.__version__)
print(ct.compiled_backend_status())
```

See the [user guide](docs/user_guide.md) for line calculations, data setup, examples and scientific workflows. See [scientific scope](docs/scientific_scope.md) for coverage and numerical limitations, and [atomic data inventory](atomic/README.md) for data provenance and external inputs.

### Astronomical line labels and saved hybrid products

The package uses conventional display labels for the 33 selected BHW lines
while preserving the original identifiers and actual transition wavelengths in
data products. For instance:

```python
from chianti_tools.synth import format_line_label, format_line_text

print(format_line_label("OIII_5007"))  # [O III] 5007
print(format_line_label("HeII4686"))   # He II 4686
print(format_line_label("Halpha"))     # Hα 6563
```

Use `format_line_text` for titles containing scientific-scope qualifiers.
Unknown identifiers remain unchanged. General ion/wavelength plotting continues
to retain the supplied numerical wavelength; named labels use conventional
wavelengths, not revised atomic data. See
[replotting saved BHW products](examples/README-bhw-plot-labels.md) for
display-only hybrid maps, selected-line profiles and PPV moments.

### BlackHoleWeather hybrid PIE+CIE with MPI

See [the Uniform 64³ eight-rank example](examples/bhw_uniform64/README.md)
for snapshot-to-selected-line maps, spectra and PPV cubes, using the accepted
optically thin reference inputs. The direct-input workflow rebuilds geometry and rate/radiation inputs from the
original local snapshot and scientific data, without historical archives.
All 33 selected-line coefficients are generated locally from CHIANTI and
verified Cloudy C25 supplementary atomic data. The original input SED is in
[examples/sed](examples/sed/README.md); specify its ionizing luminosity
explicitly in addition to the snapshot and databases.

## Documentation and development

- [User guide](docs/user_guide.md) and [Sphinx/API documentation](https://chianti-tools.readthedocs.io/en/latest/)
- [Documentation build instructions](docs/README.md)
- [Development history](docs/development_history.md) and [changelog](CHANGELOG.md)
- [Contributing](CONTRIBUTING.md) and [release tooling](qualification/release/README.md)

Run the public source-tree regression tests with the test and science dependencies installed. The optional native RT library is required for the RT numerical regression tests; it is not built by the default CEL/PIE make target or bundled in the default wheels. For Linux with GNU compilers:

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
python -m pytest -v tests
```

Use the appropriate compiler/OpenMP flags on other platforms (or `OPENMP=0` for a serial RT build). The native RT tests deliberately fail if a required library cannot load. The original-data FS10 radial replay test uses the restored tables in `atomic/sec/x_int_tables/`; it reports an explicit skip if they are absent, and partial or invalid tables remain errors. Synthetic tests of FS10 deposition remain available. Acquire external data according to their source terms. The private numerical freezes and historical workstation evidence are maintained separately from the public package.

## License

The software is GPL-3.0-only. External atomic data retain their own source and redistribution terms; see the data inventory.

### Frequency-dependent RT benchmark examples (v0.6.10)

See [integrated RT applications](docs/sphinx/amr_integrated_rt.md) and Python wrappers in [examples](examples). External BHW and Athena++ superwind simulation outputs and strict replay receipts are not shipped in the public distribution; contact the author for access. This is scoped direct RT, not complete native-scale self-consistent PIE or diffuse/resonant transfer.
