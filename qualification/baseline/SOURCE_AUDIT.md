# M0 source and packaging audit

Inputs: supplied CHIANTI-tools v0.3.122 ZIP and XSTAR-tools v0.6.91.5 ZIP. No upstream Git commit is embedded. Archive and per-file SHA-256 identities are in environment.json and source-sha256.json.

## CHIANTI-tools
| Area | Finding | Next milestone |
|---|---|---|
| C++ Makefile | g++, -O3 -std=c++17 -fPIC -Wall -Wextra; -shared; Linux-only target names; CEL and PIE each compiled once by make all | M1 platform-specific suffix, flags and clean rules, preserve flags |
| Fortran Makefile | FC = gfortran overrides environment; -O3 -fPIC -ffree-line-length-none; hardcoded -shared; generated .mod | M1 respect compiler environment (including GNU Make built-in FC), LDFLAGS and isolated paths |
| Shell helpers | Existing build_lib.sh wrappers require review against platform-aware Make; keep compatibility | M1 |
| ABI | C++ extern C, Fortran bind(C); 9 required C++ CEL symbols, 8 required F90 symbols, 5 PIE exports observed; no CPython/NumPy C API linkage in tested binaries | M1/M2 verify export and ABI on other platforms; M5 investigate py3-none-platform wheels |
| CEL loaders | cpp_backend.py / f90_backend.py already enumerate .so/.dll/.dylib and legacy names; fixed ordering is not platform-specific; first existing candidate wins; env overrides; ctypes.CDLL; cache/validation already present | M2 preserve override precedence, prefer host suffix, handle dependency paths |
| PIE loader | pie.py find_ctpie_library searches .so only, including cwd and legacy filenames; may fall back to Python | M2 portable naming and mandatory qualification of actual native execution |
| Backend status | backend_status.py covers CEL C++ and F90 only; PIE has internal cpp_available and evaluation counts | M2 extend status/doctor |
| setup.py | build_py runs make clean all in source; C++ directory called twice; checks .so; skip policy removes generated files; custom wheel marks platform-specific | M4 isolate staging and build once, preserve skip aliases |
| pyproject.toml | stale version 0.2.45 and MIT metadata, .so-only package data; corrected version/license in M0 | M4 package suffixes and wheel tags |
| MANIFEST.in | .so included; C++ Makefile absent from explicit patterns; atomic globs omit extensionless atomic/auger/table2; need clean sdist inventory | M4 |
| PIE data | atomic/ small tables in repository root; pie.bundled_atomic_path searches source-relative and cwd locations. Installed wheel may lack essential small PIE tables. | M4 explicit installed package-data staging and third-party notices; full external CHIANTI/RC datasets remain external |
| data paths | root datapath contains only comments; tests generate synthetic input trees; full databases absent. | qualification beyond M0 requires real data and observations |
| License | original LICENSE already GPLv3 full text; project metadata wrongly MIT. Use reference LICENSE verbatim and explicit GPL-3.0-only metadata/README. Third-party notices unchanged. | M4 verify redistribution rights/inventory before public release |
| CI | no release workflows in supplied CHIANTI archive | M6 |

## XSTAR-tools reference audit
- Native Makefile at src/xstar_tools/xstar/cpp/Makefile detects uname, handles explicit PLATFORM, Darwin install names/rpaths, Windows UCRT64 suffixes, target-specific profiles and print-config. Reuse concepts, not XSTAR-specific executables, CFITSIO, Python embedding, or MPI.
- build_support.py provides native policy auto/required/off, profile validation, temporary or persistent isolated stage, source fingerprint, generated artifact exclusion, native prerequisite detection, make target selection, artifact staging and platform wheel machinery. Adapt to three libraries and required-by-default policy; existing skip flags stay aliases.
- pyproject.toml requires setuptools>=77, SPDX GPL-3.0-only and license-files; setup.py/build_support.py split used as reference.
- .github/workflows/pypi-release.yml builds Linux x86-64/ARM64, macOS Intel/ARM and Windows UCRT64, creates sdist and aggregate, checks with twine, gates publish on published matching release. tools/packaging holds platform smoke scripts, dependency builders and local Conda preparation. Adapt artifact validation and compiler runtime repair, not CFITSIO-specific scripts.
- conda/recipe/recipe.yaml and build.sh use rattler-build, source SHA-256, compiler/stdlib macros, make, no build isolation, native required, host dependencies and smoke tests; skip Windows; conda/feedstock-linux-aarch64 documents ARM enablement. CHIANTI needs compiler('fortran') and runtime run exports, not CFITSIO.
- No CMake or Ninja needed. No cross-platform implementation changes in M0.

## Scientific limitations
Synthetic fixture results are regression references, not independent observational validation. The coupled Te/ne synthetic case converges to a temperature value with zero sample spread; preserve as a regression, do not interpret as astrophysical precision. PIE model uses the supplied atomic rates and existing fallback/approximation policies, including missing recombination rates and optional charge exchange; no new science validation claimed. Full CHIANTI/RC databases and PB6 observational files are not supplied. External comparisons with ChiantiPy, PyNeb, AtomDB, Cloudy and XSTAR were not repeated. No changes to scientific behavior, solver defaults or source data.
