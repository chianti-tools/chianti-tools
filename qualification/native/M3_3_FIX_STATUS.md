# v0.3.128.1 — M3.3 Windows test portability correction
Date: 2026-12-09. **Linux ACCEPT; Windows native build/ABI PASS on v0.3.128; full Windows qualification pending v0.3.128.1 retest.**

## Evidence from native v0.3.128 Windows CI
Artifact native-windows-x86_64.zip SHA-256 f798465467d67851eeaa5217db81db5fc5011ec86f981d8122dae7aab1140186.
Windows AMD64, MSYS2 UCRT64 GCC/GFortran 16.2.0-7, binutils 2.47-5, native CPython 3.12.10, NumPy 2.3.5, SciPy 1.17.0, pytest 9.2.0.
Three clean PE32+ x86-64 DLLs built and loaded, 22/22 required symbols, dependency-resolution PASS; libstdc++, libgcc, libgfortran, libquadmath and libwinpthread resolved from UCRT64 bin. JUnit independently verified 361 cases, one failed, 360 passed, none skipped. Frozen captures not reached.

## Defect and change
tests/test_v0269_generate_doc_outputs.py::test_main_list_reports_text_blocks_and_figure_jobs assumed forward slash in displayed native paths. Windows correctly displays backslashes. Four expected figure paths are now constructed with pathlib.Path and the original tab-delimited fields and output names are still asserted. No assertions removed. No change to the documentation generator, native source, build flags, runtime loader, scientific algorithms, datasets, frozen capture/comparator or tolerances. Qualification runner now writes run.log synchronously and replays it on exit with the original status; explicitly prints pytest.log when pytest fails. This addresses the empty run.log in the failed artifact.

## Local verification
Linux clean native qualification: 361 tests passed without skips; two 596/596 exact frozen comparisons, relative difference 0.0, exact repeatability of 29 cases including 13 MC cases. All 3 Linux binary hashes equal v0.3.128. Path formatting checked for PureWindowsPath and PurePosixPath. Bash syntax and synchronous failure log/status checked locally. No Windows host available. Full external atomic data not rerun. Previous macOS acceptance remains valid.
Evidence retained under qualification/native/evidence/windows-v0.3.128-failed and linux-x86-64-v0.3.128.1.

## Retest
Commit v0.3.128.1 to GitHub; run existing Native Windows qualification workflow again. Return native-windows-x86_64.zip. All original gates remain required (361 tests, zero skips, 2 x 596 frozen comparisons and exact 13 MC repeatability). No atomic database download needed. Do not accept M3.3 until native science comparison also passes. GPL-3.0-only, GNU Make only.
