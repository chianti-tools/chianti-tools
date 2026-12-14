# chianti-tools

## v0.6.5 — M12.5k.5 (private development candidate, 2026-12-15)

M12.5k.4 accepted: 13/13 live gates and 1224 full regression passes. M12.5k.5 adds an additive native cooling ABI in libctrt (C++17/OpenMP) and explicit `backend="native"`, `threads` and `library` options to `rt.evaluate_modern_cooling_table`. NumPy remains the default. The fused cell loop uses six process accumulators, retains atomic masks and charge-neutral density, preserves structural zeros and guarded interpolation, and uses no chunk-sized coefficient buffer. Native cutoffs are prepared from the exact accepted NumPy binary64 policy predicates; no direct physics or cache schema changed. Local 32 new tests and 164 focused tests passed. Actual-cache offline qualifier passed 16 gates, including 809 bit-identical nodes, 800 off-grid coefficient comparisons (maximum relative error 1.1523e-13), 1766 contraction states, 100000-cell comparison, and thread-count/serial parity. Standalone serial C++ ABI example passed. Live atomic/radial qualification and full workstation regression target of 1256 remain pending. See `qualification/rt/M12_5K5_STATUS.md` for commands and limitations. No earlier scientific replay or public release authorization.

```python
result = rt.evaluate_modern_cooling_table(
    nodes, plasma, backend="native", threads=8,
    return_dynamic_masks=False)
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

## v0.6.5 — M12.5k.3 (private development candidate, 2026-12-15)

M12.5k.2 accepted: 12/12 live gates, 1164 regression passes; selected 801 base + 8 guard nodes, policy-aware log-log. M12.5k.3 adds `rt.import_modern_cooling_evidence`, `rt.save_modern_cooling_cache`, `rt.load_modern_cooling_cache` and `rt.verify_modern_cooling_atomic_sources`. The schema-1 compressed NPZ retains the exact qualified 809 × 112 × 6 binary64 coefficients and all six masks, with canonical metadata, independent pinned array hashes, 672 atomic hashes, core kernel hashes, and evidence provenance. Default loading requires live CHIANTI verification; explicit `verify=False` is offline inspection only. No silent rebuild, arbitrary table acceptance or physics changes. Atomic same-directory replacement is validated before commit. Actual accepted export round-tripped bit-for-bit locally; 11 offline gates and 2833 interpolation queries passed. 29 new and 101 combined focused tests passed; native builds successful; full local regression interrupted, workstation target 1193. Live 13-gate qualification pending. See `qualification/rt/M12_5K3_STATUS.md`.

```python
from chianti_tools import rt
nodes = rt.import_modern_cooling_evidence('artifacts-v0.6.5-m12.5k2.tar.gz')
rt.save_modern_cooling_cache(nodes, 'modern_cooling_chianti11.0.2_warm_801.npz')
nodes = rt.load_modern_cooling_cache('modern_cooling_chianti11.0.2_warm_801.npz', chianti_root='/path/to/chianti11')
```

## v0.6.5 — M12.5k.2 (private development candidate, 2026-12-15)

M12.5k.1 is accepted according to the returned workstation results recorded in the December 15 conversation: 8/8 scientific gates, 38 focused passes, 1130 full passes without skips/failures, 446.53 s node preparation. The reported maximum ionic/process/total frozen-node replay errors are 7.2653e-14, 7.0421e-15 and 2.2980e-15. Original k.1 evidence remains an external immutable prerequisite; this reconstruction has not rerun that qualification. Earlier pending statuses below are historical.

M12.5k.2 adds `rt.interpolate_modern_cooling_nodes(nodes, temperature_K, method="log_log")`, `rt.modern_cooling_guard_temperatures(nodes)`, and `rt.merge_modern_cooling_nodes(*tables)`. The immutable result retains all six processes, the original 112-stage layout, units, atomic hashes and static/dynamic masks. Linear-linear, log-linear and log-log are selectable; exact nodes copy bit-for-bit, two positive endpoints use logarithmic coefficients for log-log, and zero endpoints fall back to log-linear without an artificial coefficient floor. Extrapolation is rejected. Direct guard nodes bracket the H/He Mao and Fe XXVII Sutherland coverage boundaries; in a narrow interval with changed masks, use the correct policy branch's endpoint, not a blend. Wider unguarded cross-policy queries raise. See `qualification/rt/M12_5K2_STATUS.md` for guard preparation, merge and usage.

The new qualifier `qualification/rt/qualify_m12_5k2.py` reuses original k.1 evidence, evaluates 201/401/801/1601/3201 base grids with direct guards, and compares three interpolation methods against 812 independent direct temperatures and ten frozen final radial exports. Four verified resumable blocks cover 3220 new temperatures. Off-grid direct comparison is distinct from the partly interpolated archived radial reference. The proposed numerical gates are 0.1% significant total and integrated radial cooling, 0.5% significant ionic and abundance-weighted process cooling, exact node and mask reconstruction, zero preservation and no negative coefficients or extrapolation. The smallest passing guarded table is selected; no passing candidate means no selected export. The explicit negligible-term denominator is 1e-12 of the reference channel peak (minimum 1e-300), with all-zero channels required to stay zero. No coefficient floor is applied. The 34 new tests and 72 combined focused tests pass locally (focused 1.13 s). The complete local regression reports 1136 passed, 28 skipped, zero failed in 59.25 s; the workstation target is 1164 without skips. All five native libraries built. Both LaTeX documents rendered through the accepted DVI/PS/PDF workflow. The static Sphinx API reference was regenerated; strict HTML rendering was not executed because Sphinx is unavailable in this environment. Actual CHIANTI convergence and grid selection remain pending. M12.5k.3 persistent cache and k.4–k.9 runtime/performance qualification remain planned. No changes to predecessor direct kernels and no public release authorization.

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


[![PyPI](https://img.shields.io/pypi/v/chianti-tools.svg)](https://pypi.org/project/chianti-tools/)
[![Documentation](https://readthedocs.org/projects/chianti-tools/badge/?version=latest)](https://chianti-tools.readthedocs.io/en/latest/)

[Documentation](https://chianti-tools.readthedocs.io/en/latest/) · [PyPI](https://pypi.org/project/chianti-tools/)

`chianti-tools` is a lightweight Python toolkit for reading raw CHIANTI atomic data and computing nebular/plasma line diagnostics.  It focuses on direct, transparent calculations with optional validation examples against established tools such as ChiantiPy, PyNeb, pyEQUIB, AtomDB/APEC, XSTAR, and Cloudy.

The full workflow guide is in [`docs/user_guide.md`](docs/user_guide.md).  This README covers installation, data setup, plasma diagnostics and synthetic observations.

## Installation

Python 3.10 or newer is required; CPython 3.10–3.13 are the release qualification targets. Python 3.9 is no longer supported.

### Install from PyPI

Published portable wheels are available via [PyPI](https://pypi.org/project/chianti-tools/):

```bash
python -m pip install chianti-tools
chianti-tools doctor --json
```

### Conda-forge (in preparation)

The proposed [Conda recipe](conda/recipe/recipe.yaml) builds the released PyPI
source distribution using conda-forge C++ and Fortran compilers and GNU Make.

| Target | Conda status |
| --- | --- |
| linux-64 | Recipe prepared; qualification pending |
| linux-aarch64 | Recipe prepared; qualification pending |
| osx-64 | Recipe prepared; qualification pending |
| osx-arm64 | Recipe prepared; qualification pending |
| win-64 | Not supported; use PyPI |

See [Conda packaging](docs/developer/conda_packaging.md). Public conda-forge
installation will be documented after feedstock approval and availability.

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
databases are not bundled; only the existing compact atomic/ rate-fit
tables are installed with the package.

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

Native Linux x86-64 (M3.1) and both macOS architectures (M3.2) are qualified.
Windows x86-64 (M3.3) is qualified with MinGW-w64 UCRT64 and native CPython.
Linux ARM64 (M3.4) is accepted for packaging with one explicitly authorized
exception for seven reproducible NumPy coupled MC values; strict science
comparison remains failed for those values. See `qualification/native/M3_4_ACCEPT_WITH_EXCEPTION.md`.
Default macOS, Windows and Linux ARM64 builds disable FP contraction to preserve frozen
scientific rounding semantics. Wheel/source-install build hooks and
distribution packaging are separate milestones.

The v0.3.130 five-platform native closure workflow consolidates all native
qualification runs and checks their common commit and workflow provenance.
See `qualification/native/M3_5_ACCEPT.md`; all five platform runs were accepted
with the previously authorized ARM64 NumPy exception.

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

Recombination-line calculations use AtomNeb/rc2atomneb-style `rc_data` tables:

```python
from chianti_tools import rc

ct.download_rc()
# or
rc.download_rc()
```

The full Storey et al. (2017) O II recombination-line file `OIIlines_ABC` is large and optional. It is not downloaded by `download_rc()`. Download it explicitly when you need the SSB17 O II ORL workflow:

```python
ct.download_rc_oii()
# or
rc.download_rc_oii()
```

This downloads the file from the CDS/VizieR VI/150 catalogue into `rc_data/rc_o_iii_SSB17/OIIlines_ABC`. The source file is available at `https://cdsarc.cds.unistra.fr/ftp/VI/150/DataFiles/OIIlines_ABC`. The downloader also builds a compact `OIIlines_ABC_ORL_b` cache containing Case-B optical lines.  The default `SSB17` source uses this fast cache when available; use `o_ii_source="SSB17_full"` to force the full `OIIlines_ABC` table.  The short `OIIlines_ABC.txt` file is only a parser-test fixture.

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

## Main capabilities

- Read CHIANTI `.elvlc`, `.wgfa`, `.scups`, and `.splups` data directly.
- Solve compact n-level statistical-equilibrium systems for CEL work.
- Compute CEL emissivities, critical densities, temperatures, densities, and ionic abundances.
- Use wavelength-based line selection, for example `wave="5007"` or `wave_ratio="4363/(5007+4959)"`.
- Use built-in diagnostic and line-list registries for common nebular CELs.
- Compute recombination-line emissivities and abundances from AtomNeb/rc2atomneb-style `rc_data` tables.
- Estimate reddening/extinction from Balmer decrements or radio--Hβ comparisons using compact public laws (`GAL`, `GAL2`, `CCM`, `JBK`, `FM`, `SMC`, `LMC`).
- Apply classical planetary-nebula ICF recipes and abundance-discrepancy helpers.
- Read real observational emission-line tables, select objects, parse compact line labels, and compute line ratios.
- Use compact X-ray helper functions for line/band emissivity checks and CHIANTI/AtomDB-style comparisons.
- Run optional validation examples without making external packages required dependencies.

## Plasma diagnostics

### CEL emissivity

This computes the [O III] 5007 Angstrom emissivity coefficient at one electron temperature and density.  The wavelength shortcut avoids manual upper/lower-level strings for common lines.

```python
import chianti_tools as ct

j5007 = ct.calc_emissivity(
    "o_iii",
    temperature=10000.0,
    density=5000.0,
    wave="5007",
    level_num=5,
    pop_solver="cpp_fast",  # compiled abundance MC loop; summary-only when keep_samples=False
)
```

### Temperature and density diagnostics

Named diagnostics use the built-in registry and are usually the most compact interface for common nebular ratios.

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
`pop_solver="auto"` uses the validated C++ fast backend for MC abundance work; explicit compiled solver requests raise an error if the backend is missing or incompatible.

Recommended solver choices: for deterministic single diagnostics,
`diag_solver="equib"` is usually sufficient; for Monte Carlo uncertainty
propagation, `diag_solver="cpp_fast"` is recommended and is the default MC
solver when no diagnostic solver is specified; and the Fortran90 backend is
retained as an independent compiled validation backend.

```python
Te_fast = ct.calc_temperature(
    diagnostic="[O III] 4363/(5007+4959)",
    line_flux_ratio=0.01,
    density=1000.0,
    diag_solver="equib",
    pop_solver="numpy",
)
```

### Recombination-line emissivity

Recombination-line helpers live in `chianti_tools.rc` and interpolate the installed `rc_data` tables.

```python
from chianti_tools import rc

hbeta = rc.calc_emiss_h_i_rl(10000.0, 1000.0, wavelength=4861.33)
heii4686 = rc.calc_emiss_he_ii_rl(10000.0, 1000.0, wavelength=4686.0)
```

### Reddening and ICF helpers

`chianti_tools.icf` also supports Monte Carlo propagation for derived quantities after ionic abundances have already been measured.  Use `calc_adf_mc`, `calc_element_abundance_mc`, and `calc_total_abundances_mc` with `DiagnosticResult` objects from CEL/RL abundance MC runs; the derived ADFs, ICFs, and total abundances are propagated with NumPy sample arrays and do not require C++/Fortran backends.

```python
from chianti_tools import icf
adf_o2 = icf.calc_adf_mc(o2_orl_result, o2_cel_result, ci=90, keep_samples=True)
totals = icf.calc_total_abundances_mc({
    "He+": he1_result,
    "He++": he2_result,
    "O+": o1_cel_result,
    "O++": o2_cel_result,
    "N+": n1_cel_result,
}, elements=("He", "O", "N", "N/O"), ci=90, keep_samples=True)
```


The `ext` and `icf` modules provide common post-processing steps used in nebular abundance work.

```python
from chianti_tools import ext, icf

c_hb = ext.c_hbeta_from_balmer(observed_ratio=4.0, intrinsic_ratio=2.86)

totals = icf.calc_total_abundances({
    "He+": 0.105,
    "He++": 0.004,
    "O+": 1.2e-5,
    "O++": 3.5e-4,
    "N+": 2.4e-6,
    "Ne++": 7.0e-5,
})
```

### Observational line table

The observation-table helpers can read CDS/VizieR `table4.dat`-style emission-line lists, normalize line metadata, and compute ratios from dereddened intensities.

```python
tab = ct.read_line_table("table4.dat", format="cds")
pb6 = ct.select_object(tab, name="PB 6")
ratio = ct.calc_line_ratio_from_table(
    pb6, ion="o_iii", wave_ratio="4363/(5007+4959)"
)
```

### X-ray helper functions

The X-ray helpers are intended for compact CHIANTI/AtomDB-style line and band checks rather than full plasma modeling.

```python
from chianti_tools import xray

coeff = xray.chianti_coeff_for_pairs_with_coronal_fallback(
    "o_viii",
    temperature=3.0e6,
    density=1.0,
    pairs=[(1, 2), (1, 3)],
)
```

See the X-ray section of [`docs/user_guide.md`](docs/user_guide.md) for line-window, band-coefficient, and comparison helper details.

### PB 6 MCMC benchmark

`examples/pb6_mcmc_physical_conditions.py` benchmarks real observational Monte Carlo diagnostics against Danehkar (2021, ApJS, 257, 58) `table6.dat`. It samples individual `table4.dat` line intensities before forming diagnostic ratios, uses `diag_solver="cpp_fast"` by default, and compares [N II], [O III], [S II], [Ar IV], and [Cl III] Te/ne results with the published asymmetric intervals. The package-wide MC defaults are `sample_distribution="normal"` and `ci=68`; use `--sample-distribution uniform --ci 90` to mimic the paper convention. Use `--nsample 1000` for quick tests and `--nsample 10000` for final validation. The required `table4.dat` and `table6.dat` files are not included in the package; they can be downloaded from the CDS/VizieR data record at `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`.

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

`ct.calc_abundance(...)` supports `error_method="mc"` with `line_flux=(value, err)`, `hbeta_flux=(value, err)`, `sample_distribution="normal"` or `"uniform"`, and `ci=68` or `90`.  Temperature and density inputs may be `DiagnosticResult` objects so their samples are propagated into the abundance calculation.  Observed line tables can use `chianti_tools.obs.calc_cel_ionic_abundance_from_table(...)` to select a CEL line and propagate table intensity errors.  For multi-line workflows, `chianti_tools.obs.calc_cel_ionic_abundances_from_table(...)` reuses H beta and per-ion CHIANTI atomic data across repeated lines such as [O III] 4959/5007 and [S II] 6716/6731.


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


The examples include `examples/orl_abundance_monte_carlo.py`, a synthetic ORL abundance Monte Carlo workflow using `rc.calc_abund_rl(...)`.
For real-data ORL validation, `examples/pb6_mcmc_orl_ionic_abundances.py` reads the PB 6 line intensities from Danehkar (2021) `table4.dat` and compares line-by-line ORL ionic abundances with `table12.dat`. By default it uses the paper-style Table 10 ORL assumptions for PB 6: Te(He I)=5580+/-1110 K and Ne([S II])=1800+/-400 cm^-3 for both He and heavy-element recombination lines. Use `--condition-mode table7-table8` for the older table7/table8 ORL diagnostic sensitivity mode. This example is intentionally separate from the CEL benchmark; `examples/pb6_mcmc_abundance_analysis.py` combines the retained CEL and RL samples for ADFs, ICFs, and total elemental abundances. It also accepts simple symmetric Te/ne overrides such as `--heavy-temperature 10000 --heavy-temperature-err 500 --heavy-density 5000 --heavy-density-err 1000`, and analogous `--he-*` options.


The ORL Monte Carlo example preloads H I and source-specific ORL recombination data once before the sample loops, so it avoids repeated `rc_data` file reads for every Monte Carlo draw.



 The ORL Monte Carlo example preloads recombination data and uses vectorized NumPy interpolation for supported cached ORL sources.


### He I recombination temperature diagnostics

He I optical recombination ratios can be converted to electron temperatures with `rc.calc_he_i_temperature(...)`.  Supported ratios include `5876/4471`, `6678/4471`, `6678/5876`, `7281/4471`, `7281/5876`, and `7281/6678`, with deterministic or Monte Carlo uncertainty propagation.  The Monte Carlo path uses a vectorized NumPy inversion of the proEQUIB-style fitted ratio grid, so it does not require the compiled CEL C++/Fortran backends.

For real-data validation, `examples/pb6_mcmc_he_i_temperature.py` reads He I 4471, 5876, and 6678 intensities from Danehkar (2021) `table4.dat`, propagates line-flux and density uncertainties, and compares the 5876/4471, 6678/4471, and mean He I temperatures with `table7.dat`. The required tables can be downloaded from `https://doi.org/10.26093/cds/vizier.22570058` or `https://cdsarc.cds.unistra.fr/viz-bin/cat/J/ApJS/257/58`.


Extinction workflow update: `examples/ic4997_mcmc_balmer_extinction.py` supports `--balmer-set short`, `--balmer-set full`, and `--balmer-set selected --balmer-wavelengths ...` for multi-Balmer c(Hbeta) calculations.

## Synthetic emission (CIE; v0.4.x–v0.5.x)

The first 0.4.x milestone integrates Cartesian three-dimensional Athena++ (`.athdf`), AthenaK (`.vtk`) and AthenaPK (`.phdf`) readers. Athena++ and AthenaPK require the optional `synth` extra; AthenaK uses NumPy only.

```python
from chianti_tools import synth

cells = synth.read_snapshot("simulation.athdf")
```

The reader returns aligned physical cell positions, widths, volume, temperature, pressure, mass density and velocity components. The default unit system matches the supplied superwind simulations (pc, Myr, solar mass); use `CodeUnits` to specify other conventions. CIE emission-line synthesis and axis-aligned emission maps/luminosities are available; PV/PPV products are available. See [reader qualification](qualification/synth/M10_1_STATUS.md) for the accepted M10.1 validation status.

### Plasma state (M10.2)

Choose a composition explicitly. Number ratios are relative to hydrogen (H=1);
unlisted elements have zero abundance. The following is an illustrative H/He/O
mixture, not a complete solar abundance set.

```python
composition = synth.Composition({"H": 1.0, "He": 0.1, "O": 4.9e-4})
# Or load a CHIANTI abundance file:
# composition = synth.Composition.from_chianti("chianti/abundance/example.abund")
plasma = synth.plasma_state(cells, composition, ionization="cie")
ne = plasma.electron_density           # cm^-3
nH = plasma.hydrogen_density           # cm^-3
n_OVI = plasma.ion_density("O VI")         # cm^-3
mu = plasma.mean_molecular_weight      # particle-count molecular weight
```

Use `ionization="fully_ionized"` or `ionization="fixed",
electron_per_hydrogen=...` for explicitly chosen electron densities.
CIE uses the existing CHIANTI ion-equilibrium table; set `root` or
`ioneq_path` to select it. Out-of-range temperatures raise by default;
`bounds="clip"` is explicit and records the number of clipped cells.
The hydrodynamic temperature and pressure are preserved; `hydro_mu` and
`mean_molecular_weight` are intentionally distinct. See
[the M10.2 model notes](qualification/synth/M10_2_STATUS.md).

### CIE emission-line synthesis (M10.3)

```python
model = synth.cie_model(plasma)
line = model.line_emissivity("O VI", 1031.93, nlevels=5)
epsilon = line.emissivity             # erg cm^-3 s^-1, original cell order
print(line.matched_wavelength, line.lower_level, line.upper_level)
```

The volume emissivity is integrated over solid angle:
epsilon = ne * n_ion * coefficient(T, ne), with no division by 4*pi.
The default log-temperature/log-density grid interpolates only the underlying
atomic coefficient. Exact local ion fractions and densities are multiplied
after interpolation. The default steps are 0.0125 and 0.125 dex; they can be
refined for a specific line, and `method="direct"` is available for small
reference samples. Wavelengths are in Angstrom, using the atomic-file convention
(e.g. [O III] 5007 air corresponds to 5008.24 A vacuum); `max_delta` controls the
nearest-transition tolerance (use a suitably small value for X-rays).
An optional `nlevels` sets the level-count cap, not a convergence guarantee.
This release supports individual collisionally excited, optically thin lines;
recombination emissivity, continuum and PV/PPV are not included.
See [M10.3 qualification](qualification/synth/M10_3_STATUS.md).

### Emission maps and luminosities (M10.4)

```python
L = synth.luminosity(line)          # erg s^-1
m = synth.project(line, axis="z")
I = m.surface_brightness           # erg cm^-2 s^-1 sr^-1
I_arcsec = m.surface_brightness_arcsec2
F = m.flux(distance_pc=1000.0)     # erg cm^-2 s^-1
```

Maps conserve intrinsic line luminosity; use the physical grid edges and
surface brightness arrays to plot the projection. Axes x, y and z are
supported for complete uniform Cartesian grids. Other orientations,
AMR, attenuation, velocity-resolved products and FITS outputs are deferred.
See the [user guide](docs/user_guide.md) and [M10.4 qualification](qualification/synth/M10_4_STATUS.md).

### Velocity-resolved observations (M10.5)

```python
import numpy as np
q = synth.ppv(line, np.linspace(-1000, 1000, 101), axis="z",
              thermal=True, instrumental_fwhm_kms=20)
profile = q.profile()
slit = q.pv(along="x", slit_center_pc=0, slit_width_pc=2)
```

PPV order is (velocity, vertical, horizontal); PV order is (velocity, position).
Channel luminosities are integrated, not spectral densities. Check
`q.lost_luminosity` for window losses. See [M10.5 qualification](qualification/synth/M10_5_STATUS.md).
Examples: `examples/synth_velocity.py`, `examples/plot_synth_velocity.py` (replot a saved NPZ with adjustable color scale and velocity range), and `examples/synth_superwind_maps.py`.

### Advanced viewing geometry (M10.6)

```python
view = synth.ViewingGeometry(45, 30, 0)
q = synth.view_ppv(line, np.linspace(-1000, 1000, 101), viewing=view)
pv = synth.slit_pv(q, np.linspace(-20, 20, 101), pa_deg=37, width_pc=2)
moments = synth.moment_maps(q)
channel = synth.channel_map(q, -100, 0)
```

Oblique sky binning conserves luminosity by projected cell centers, not
exact voxel ray tracing. See examples/synth_view.py, examples/plot_synth_channels.py (PPV channel mosaics), and the
[M10.6 qualification](qualification/synth/M10_6_STATUS.md).

### Instrumental response (M10.7)

```python
obs = synth.observe(q, distance_pc=1e6, psf_fwhm_arcsec=0.6,
                    pixel_scale_arcsec=0.2)
observed_cube = obs.cube
```

The response supports finite-bin Gaussian PSF/LSF and conservative
rebinning, angular sampling and optional ideal detector noise.
Avoid applying an instrumental LSF twice. See examples/synth_instrument.py
and [M10.7 qualification](qualification/synth/M10_7_STATUS.md).

### FITS/WCS synthetic IFU observations (M10.8)

Export the same PPV as velocity, vacuum wavelength or photon energy, with
physical or ICRS TAN sky WCS, flux-density units, exact channel bounds,
moments, spectra and optional detector extensions. Requires Astropy
(included in the synthesis extra).

```python
synth.write_fits(obs, "OIII_IFU.fits", spectral_axis="wavelength",
                 quantity="flux_density", sky_center_deg=(180., 30.),
                 detector=counts)
```

See `examples/synth_fits.py` and [M10.8 qualification](qualification/synth/M10_8_STATUS.md).

### Spatial region selection (M10.9)

```python
region = synth.shell(inner_radius=10, outer_radius=15)
selected = synth.select_region(cells, region, method="fractional",
                              subdivisions=4)
region_line = selected.apply(line)
image = synth.project(region_line, axis="z")
```

Supports boxes, spheres, shells, cylinders, cones/bicones, slabs and
Boolean combinations; exact overlap for box-only expressions and
midpoint subcell weights for curved/mixed regions. Parent cell geometry
and intrinsic emissivity remain intact. See `examples/synth_regions.py`
and [M10.9 qualification](qualification/synth/M10_9_STATUS.md).

### Physical plasma filtering (M10.10)

```python
cool = synth.field_range("temperature", 1e4, 1e5)
ion = synth.field_range("ion_fraction", .01, ion="O III")
selected = synth.filter_plasma(plasma, cool & ion)
line_filtered = selected.apply(line)
```

Combine cell-averaged physical predicates with optional spatial volume
fractions. Temperature, density, pressure, velocities, ion fractions,
ion densities and explicitly requested passive scalars are supported.
See `examples/synth_filters.py` and
[M10.10 qualification](qualification/synth/M10_10_STATUS.md).

### Region-aware scientific validation (M10.11)

Validate exact box overlap, fractional spheres, region and plasma-mask
partitions, luminosity, maps, PPV, instrument response and FITS/WCS for
all three Athena formats and optical, UV and X-ray CIE lines.
See [M10.11 qualification](qualification/synth/M10_11_STATUS.md)
for the from-source command and numerical acceptance gates.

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

See [M11.2 qualification](qualification/synth/M11_2_STATUS.md) for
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

$$ \sum_i 8^{L-\ell_i}=N_xN_yN_z8^L. $$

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

### Conservative multiresolution projection (M11.4, v0.5.3)

For a qualified Cartesian leaf partition, let cell i have intrinsic
volume emissivity $\epsilon_i$, widths $\Delta x_i,\Delta y_i,\Delta z_i$,
and physical volume $V_i$. For an axis-aligned pixel p and optional
line-of-sight depth window, intersect the cell's physical intervals with
the pixel prism. Let $d_{i,p,a}$ be the corresponding overlap length
along coordinate a. The luminosity and isotropic intensity are

$$ L_p=\sum_i\epsilon_i V_i\prod_{a=x,y,z}\frac{d_{i,p,a}}{\Delta a_i},
\qquad I_p=\frac{L_p}{4\pi A_p}. $$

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

$$ L_{k,p}=\sum_i\epsilon_i\Delta V_{i,p}
\left[\Phi\left(\frac{v_{k+1}-u_i}{\sigma_i}\right)
-\Phi\left(\frac{v_k-u_i}{\sigma_i}\right)\right], $$

where $\Phi$ is the standard normal CDF and
$\sigma_i^2=k_BT_i/m_{\rm ion}+\sigma_{\rm inst}^2$ (convert to
km/s and omit unrequested broadening). For zero dispersion use a
half-open velocity bin, including the final right edge. Gaussian wings
outside the velocity window are not renormalized. Spatial and spectral
losses are accumulated independently:

$$ L_{\rm input}=\sum_{k,p}L_{k,p}+L_{\rm spatial\,loss}
+L_{\rm spectral\,loss}. $$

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

### M11.10 phase diagrams and k-plots (v0.5.9)

Replay a shared multi-line emission store using `examples/synth_phase_kinematics.py`, then replot the numerical NPZ using `examples/plot_synth_kinematics.py`. Separate mass, volume and calculated line luminosity weights; source and aperture phase budgets; half-open radial shells; stable LOS centroid and bulk/thermal line dispersions. See the user guide and `qualification/synth/M11_10_STATUS.md` for reproducible qualification. M11.9 and M11.10 accepted; actual M11.10 passed all 56 gates and 605 tests (8 skipped).

### M11.11 BlackHoleWeather scientific closure (v0.5.10)

Use `qualification/synth/qualify_blackholeweather_science.py` with the original BHW snapshot, accepted shared emission store and archived M11.8/M11.10 NPZ references. It checks fresh CIE replay, geometry, nested spatial/spectral products, independent finite-window moments, branching ratio, idealized instrumental response, and provenance-preserving FITS/WCS. `examples/plot_synth_science_validation.py` replots the numerical closure NPZ; no new atomic or native synthesis kernels. See `qualification/synth/M11_11_STATUS.md` for the exact workstation commands and [M11_SCIENCE_FREEZE.md](qualification/synth/M11_SCIENCE_FREEZE.md) for acceptance scope. The v0.5.10 scientific freeze is accepted (121/121 real-data gates; 614 passed, 8 skipped). PIE/RT development begins in M12; NEI synthesis remains future work.

For example, replot the qualified closure product without repeating synthesis:

```bash
MPLBACKEND=Agg python examples/plot_synth_science_validation.py \
  bhw_science_products/science_diagnostics.npz \
  --out bhw_science_publication --formats png pdf eps --dpi 300
```

The real-data evidence is intentionally retained outside the public Git index and source distributions. See [private evidence policy](qualification/PRIVATE_EVIDENCE.md) for restoring archived reference products to their original paths.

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

## Examples

Representative examples are in [`examples/`](examples/):

```bash
python examples/temperature_density_abundance_examples.py
python examples/builtin_diagnostics.py
python examples/diagnostic_grid_plot.py
python examples/reddening_extinction.py
python examples/pn_icf_abundance_workflow.py
python examples/observational_line_table.py /path/to/table4.dat --name "PB 6"
python examples/pb6_mcmc_physical_conditions.py /path/to/table4.dat /path/to/table6.dat --nsample 1000
python examples/xray_helpers.py
```

Optional benchmark examples require their corresponding external packages or data:

```bash
python examples/benchmark_pyneb.py
python examples/benchmark_pyequib.py --base-dir /path/to/pyEQUIB/externals/atomneb
python examples/benchmark_atomdb.py
python examples/benchmark_xstar.py
python examples/benchmark_cloudy.py
```

For ChiantiPy validation, point `XUVTOP` to a full uncleaned CHIANTI database:

```bash
export XUVTOP=/path/to/full/uncleaned/CHIANTI_database
python examples/benchmark_chiantipy.py
```

## Documentation

- Full user guide: [`docs/user_guide.md`](docs/user_guide.md)
- LaTeX guide: [`docs/latex/user_guide.tex`](docs/latex/user_guide.tex)
- Validation notes: [`docs/validation_report.md`](docs/validation_report.md)
- Examples overview: [`examples/README.md`](examples/README.md)

## Development checks

```bash
python -m compileall -q src
CHIANTI_TOOLS_NO_PROMPT=1 PYTHONPATH=src pytest -q
```

The package keeps external validation tools optional.  Differences against PyNeb, pyEQUIB, Cloudy, ChiantiPy, AtomDB/APEC, or XSTAR should be interpreted in the context of atomic-data versions, modeling assumptions, and output definitions.


In v0.2.05, coupled cross Te--ne Monte Carlo diagnostics use compiled backend loops when `diag_solver="cpp"`, `diag_solver="cpp_fast"`, `diag_solver="f90"`, or `diag_solver="f90_fast"` is selected.  The C++ symbol is `ct_solve_cross_temden_mc`; the Fortran90 symbol is `ct_f90_solve_cross_temden_mc`.  The pure-Python `diag_solver="equib"` path remains the reference/debug implementation.

## Maintainer release workflow

### Portable native wheels (M5 qualification)

Portable wheel candidates are built by the manually dispatched
**PyPI cross-platform release** GitHub Actions workflow
(`.github/workflows/pypi-release.yml`), which integrates the M5 portable
wheel qualification jobs directly. It produces one ctypes
`py3-none` platform wheel per architecture, targeting manylinux 2.28 on
Linux x86-64 and aarch64, macOS 15.0 on Intel and Apple Silicon, and Windows
AMD64/UCRT64. The wheel repair step vendors non-system compiler runtime
libraries with auditwheel, delocate or delvewheel. The resulting wheel is
tested away from the build environment; Linux uses a compiler-free container,
while macOS and Windows use separate runner jobs and restricted consumer
library search paths. No CHIANTI/RC database download is needed for the
frozen fixture qualification.

These are qualification candidates, not a PyPI release. Install an appropriate
repaired wheel with `python -m pip install --only-binary=:all: /path/to/wheel.whl`
and verify with `chianti-tools doctor --json`. For an explicit Python-only
source installation, retain `CHIANTI_TOOLS_NATIVE=off`. The public release
must also close the runtime corresponding-source and notice review described
in `qualification/portable/README.md`.

### PyPI cross-platform release

The complete cross-platform release is built by
`.github/workflows/pypi-release.yml` (**PyPI cross-platform release**).
This is the only release workflow and does not call any other workflow YAML.
Manual workflow_dispatch runs build and qualify all five portable wheels,
CPython 3.10–3.13 on each platform, and both native and Python-only source
installations. The workflow never publishes to PyPI or TestPyPI.

Download and extract `chianti-tools-<version>-pypi-release.zip`. Its
`dist/` contains exactly five native platform wheels and one source
distribution; `SHA256SUMS` binds their bytes. No Python-only control wheel
is included. The workflow reads the version from `pyproject.toml` and verifies `__version__` before building. It never relabels an old wheel.

Historical raw qualification logs are kept locally, outside the public Git index and distributions. See
[historical evidence](qualification/HISTORICAL_EVIDENCE.md) for archive
verification and offline replay. Fresh release qualification is unchanged.

### Manual TestPyPI and PyPI publication (maintainers)

**Before uploading to either index**, review the exact runtime corresponding
sources, distribution patches/build scripts and notices, make the required
sources accessible, and complete the version-specific runtime approval
receipt. See [TESTPYPI.md](qualification/release/TESTPYPI.md) and
[RUNTIME_REVIEW.md](qualification/release/RUNTIME_REVIEW.md).
The `NOT_FOR_UPLOAD.txt` marker denotes an unapproved candidate; only
completed redistribution review and explicit maintainer approval permit
manual publication.

In the repository checkout, verify the extracted candidate and receipt:

```bash
REPO="$(pwd)"   # repository checkout
BUNDLE=/absolute/path/to/extracted-release
VERSION=$(python qualification/release/release_version.py) # checkout must match the built bundle
RUN_ID=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["run_id"])' "$BUNDLE/qualification.json")
COMMIT=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["commit"])' "$BUNDLE/qualification.json")

python qualification/release/runtime_approval.py verify "$BUNDLE" "$BUNDLE/approval.json" \
    --receipt "qualification/release/runtime-source-approval-${VERSION}.json" \
    --run-id "$RUN_ID" --version "$VERSION" --commit "$COMMIT"
(cd "$BUNDLE" && sha256sum -c SHA256SUMS)
```

Continue only if the review and all checks pass. Use separate TestPyPI and
PyPI accounts/API tokens (enter securely when Twine prompts; never embed
tokens in scripts or Git). No GitHub Trusted Publishing linkage is needed.

```bash
cd "$BUNDLE"
python -m pip install --upgrade twine
python -m twine check --strict dist/*
python -m twine upload --repository testpypi dist/*
```

In a separate clean environment, install dependencies from ordinary PyPI
and select the actual platform wheel from TestPyPI:

```bash
python -m venv /tmp/chianti-testpypi
source /tmp/chianti-testpypi/bin/activate
python -m pip install numpy
python -m pip install --index-url https://test.pypi.org/simple/ \
    --no-deps --only-binary=:all: "chianti-tools==${VERSION}"
chianti-tools doctor --json
deactivate
```

On Windows activate the venv using its Scripts directory. Confirm all three
native backends (C++ CEL, C++ PIE and Fortran CEL) are usable. The build
workflow already tests all five architectures and Python versions; local
TestPyPI smoke testing is an additional publication check, not proof of
index installation on every platform. Optional manual hash/index and
scientific checks are described in TESTPYPI.md.

Verify the published TestPyPI inventory against the approved hashes:

```bash
python "$REPO/qualification/release/index_download.py" inventory "$VERSION" "$BUNDLE/approval.json"
```

After TestPyPI verification, confirm the reviewed source availability and
production publication approval. Upload the exact same tested files:

```bash
(cd "$BUNDLE" && sha256sum -c SHA256SUMS)
python -m twine upload --repository pypi "$BUNDLE"/dist/*
```

Do not upload the Python-only control wheel or metadata files outside
`dist/`. Do not upload an unreviewed candidate. Do not rebuild or change
the distributions between TestPyPI and PyPI.

### Bundled runtime source information

For third-party runtime notices and corresponding-source availability, see
the [runtime redistribution record](https://github.com/chianti-tools/chianti-tools/blob/main/qualification/release/RUNTIME_REVIEW.md).

## License

CHIANTI-tools is licensed under the GNU General Public License, version 3 only (SPDX: `GPL-3.0-only`). See [LICENSE](LICENSE). Third-party atomic data retain their original notices and terms.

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

### M12.4 — Fixed-temperature combined equilibrium (v0.6.3 scoped numerical freeze)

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

See `qualification/rt/M12_4_STATUS.md` for numerical and external qualification commands. The initial supplied-rate candidate did not establish complete Auger coverage or self-consistent secondary feedback; subsequent M12.4g--i.7 tests qualify the explicit feedback model numerically, with incomplete atomic coverage. Existing M11 CIE and M12.3 spectral algorithms are unchanged.

M12.4 candidate supports `rt.LegacyElectronRates` and provisional `rt.ChiantiElectronRates` through a common prepared rate table. Missing RR fits require an explicit supplement; raw DI clipping is reported and remains subject to the unchanged external parity gate. See `qualification/rt/M12_4_STATUS.md`.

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

M12.4e candidate: optional total recombination replacement (`recombination="prefer_total"`) and localized nonnegative DI interpolation (`di_interpolation="local_pchip"`). Use `ElectronRateTable.evaluate_balance()` for effective charge-balance rates. See the user guide and qualification status; existing defaults remain unchanged.


M12.4f candidate: optional threshold-resolved `quadrature="split"` (24 nodes per interval), `temperature_scope="nonrelativistic"` (100–1e8 K engineering window), and bounded `ElectronRateTable.iter_balance()`. For the ten priority elements, 0.005 dex passes the strict numerical rate and fraction holdout gates. This is not certification of all atomic-fit validity ranges; retain the default rate behavior and explicit TR range checks. See the user guide and `qualification/rt/qualify_m12_4f.py`.

### M12.4g coupled-equilibrium candidate

`rt.solve_coupled_equilibrium` connects external CHXDAT reaction fits and explicitly selected primary-electron deposition to the accepted prepared rate tables and native solver. See the user guide and `examples/rt_coupled_equilibrium_example.py`. Strict CX validity is the default; explicit diagnostic zero policies and an optional reduced H/He log-root are available. The built-in high-energy partition leaves soft primary energy and shell binding/relaxation energy unresolved. No full electron cascade, Auger kinetic energy or thermal balance is certified.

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

M12.4i.5: `rt.FS10AugerKernels.prepare(data, kinetic, deposition)` adds opt-in mean-energy Auger-electron deposition to the coupled FS10 equilibrium. Use the same relaxation branches and threshold-aligned photon grid. The result retains separate primary and Auger partitions and signed unresolved relaxation diagnostics. No exact cascade spectrum or automatic energy-prescription selection is implied.

M12.4i.6: `rt.FluorescenceLineKernels` provides original KM93 photon and energy emissivities and conservative intrinsic line-energy bins. It uses the accepted V95 subshell mapping, preserves each emitting-ion/transition identity and reports missing fluorescence absorption events explicitly. It can be evaluated on supplied or converged local equilibrium populations. The optional `check_relaxation` verifies agreement with the known fluorescence power kernel.

```python
lines = rt.FluorescenceLineKernels.prepare(
    data, fluorescence, layout, grid, missing='partial')
lines.check_relaxation(relaxation)
line_rates = lines.volume_rates(r.equilibrium.state, field, threads=8)
spectrum = line_rates.bin_spectrum([100., 500., 1000., 2000., 10000.])
print(line_rates.known_fluorescence_power)
print(line_rates.missing_fluorescence_events)
```

`line_rates.records` preserves the original vacancy and emitting charge; the cell-by-line photon and energy arrays are in photons cm^-3 s^-1 and erg cm^-3 s^-1. See `examples/rt_fluorescence_lines_example.py` and the user guide. Original Table 3 data must be supplied separately in a public installation. No fluorescence escape, transfer, broadening, net thermal balance or new native ABI is implied.

### M12.4i.7 integrated numerical qualification

M12.4i.6 is accepted (893 workstation regression passes, 22/22 gates). The private integrated qualifier now exercises the combined fixed-temperature CIE/PIE/CX/FS10/Auger/fluorescence model, including conservation, independent reference contractions, thread/batch parity and photon-grid refinement. M12.4i.7 is workstation-accepted: 897 passed (25.50 s), 143 focused (5.23 s), 25/25 gates (110.02 s). M12.4i.8 freezes the reconstructed private numerical source baseline with the same runtime, atomic data and defaults; public release qualification is separate. See `qualification/rt/M12_SCIENCE_FREEZE.md` and `qualification/rt/M12_QUALIFIED_PROFILE.json`.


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

## M12.5c — Compton heating and cooling

Optional local Thomson and signed XSTAR `coheat.dat` exchange, with explicit angular energy weights and strict bounds. Use `rt.ComptonRadiation.from_sed` for optically thin SED quadrature (not restricted to the photoionizing band), or the explicitly approximate `from_field` for existing group moments. `rt.compton_rates` returns heating, cooling, signed net power, Thomson reference temperature and coverage diagnostics. `rt.compton_thermal_diagnostics` extends the accepted fixed-temperature FS10/GF2012 ledger without changing its solver or cooling kernels. See the user guide and `examples/rt_compton_example.py`. Original XSTAR data are external/private; thermal roots and scattering transport are not yet implemented.


## M12.5d — Initial coupled thermal-equilibrium root

The additive `rt.solve_thermal_equilibrium` API brackets one isochoric partial thermal root, re-solving the ionization network at each trial temperature. It requires strict GF2012 bounds, explicit FS10 primary/Auger and Compton models, and fixed radiation/density/composition. Only a converged normalized energy residual returns a solution; same-sign endpoints, zero powers, failed inner evaluations and iteration limits are reported explicitly. See the user guide and `examples/rt_thermal_equilibrium_example.py`. This is not an exhaustive multiple-root search, a complete physical thermal model or radiative transport. M12.5c is workstation accepted (926 passes, 21/21 gates); M12.5d full raw-data qualification remains pending.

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

# v0.6.5 — M12.5k final scientific freeze

**Accepted 2026-12-15.** All nine M12.5k stages accepted; no predecessor
scientific qualifier repeated. Final live native thermal qualification 20/20
and corrective full regression 1355 passed, 26 subtests passed (69.81 s).
Both the initial failed regression and the corrective logs are retained.
The k9 fix authorizes only the exact additive thermal Makefile digest;
all other historical reference hashes remain unchanged.

The accepted 809-node log-log warm coefficient cache, prepared native total-only
kernel and fixed-population native thermal interface are unchanged. Actual
Athena++ radial replay: 115 paired snapshots. The thermal qualification tested
160 diagnostic cell source steps, not coupled hydro evolution. Athena++ remains
the primary integration target; FLASH is deferred; AthenaPK/AthenaK device
implementation is future work.

See qualification/private/M12_5K_ACCEPTANCE.json for original archive hashes,
gates and logs. The consolidated external evidence bundle retains all eleven
original k1–k9/corrective archives unchanged and the native coefficient bundle.
Earlier v0.6.4 science remains frozen with its historical private acceptance
manifest; its original large external archives are not repackaged. No public
distribution, package release or installed binary qualification is asserted.

The compact source archive uses the validated active source inventory (no
machine-dependent binaries, CHIANTI database or raw simulation snapshots).
The new v0.6.6 development tree is separate; never overwrite this baseline.

## v0.6.6 — M12.6a/b private radial RT1D candidate (2026-12-15)

The M12.5k v0.6.5 scientific freeze is accepted (1355 passed, 26 subtests,
20/20 live thermal gates). New, separate v0.6.6 development tree.
Historical RT1D source audit 23/23 local gates; prescribed spherical opacity
photon transport 13/13 local gates, 15/15 new unittest tests. Maximum
incident-normalized photon closure 3.054e-14; exact-face volume relative
error 4.441e-16. Workstation acceptance pending. New opt-in module
`chianti_tools.rt.radial_transport`; no native ABI or accepted cooling
changes. No scattering, diffuse emission, ion evolution or energy deposition.
See `qualification/rt/M12_6AB_STATUS.md` and roadmap. Next M12.6c.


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
