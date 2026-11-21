# v0.3.128 — M3.3 Windows x86-64 native qualification (MinGW-w64 UCRT64)
Date: 2026-12-09. **Linux regression ACCEPT; macOS M3.2 ACCEPT retained; Windows native qualification PENDING.**

## Scope
Accepted development base v0.3.127.1. Native scientific algorithms, data, backend selection, ctypes signatures and frozen reference/tolerances unchanged. GPL-3.0-only. GNU Make, no CMake or Ninja. No package publishing or wheel/Conda build changes.

## Implementation
- New manual workflow .github/workflows/native-windows.yml on windows-2025 (x64), stock CPython 3.12, MSYS2 UCRT64 GCC/GFortran/binutils, pins NumPy 2.3.5/SciPy 1.17.0/pytest 9.2.0. All evidence uploaded even on failure.
- Native runner qualification/native/qualify_windows_x86_64.sh verifies shell/platform, compiler targets, native CPython architecture, clean/no-stale libraries, clean builds, PE inspection, dependency resolution, 22 exports, Python loading, all 361 regression tests (no skips), two frozen baseline comparisons and exact same-host 29-case repeatability including 13 MC cases.
- check_windows_abi.py verifies PE32+ x86-64 DLL characteristics and actual PE exported names (not only COFF symbols), resolves required symbols via native runtime, records direct imports, actual loaded DLL paths and transitive GCC runtime dependencies from UCRT64, rejects MSYS/Cygwin/legacy MSVCRT imports in those inspected libraries. API-set virtual imports are recorded but not required to exist as files; Windows loader resolves them.
- Default Windows CXXFLAGS and FFLAGS now use -ffp-contract=off, consistent with macOS M3.2 correction. Linux flags unchanged. Explicit user flags continue to override defaults. Two help-test subprocesses use os.pathsep rather than Unix colon in PYTHONPATH; no test assertions removed.
- macOS acceptance report and raw v0.3.127.1 artifacts plus independent comparisons carried forward.

## Local evidence (actual execution)
Linux GCC/GFortran 14.2: clean build, all native ELF checks, 22 required symbols, 3 libraries loaded, 361 passed/no skips. Each of two runs: 596/596 exact numerical leaves, max relative difference 0.0; same-host exact repeatability, 13 MC cases. Binary SHA-256 hashes unchanged from accepted v0.3.127.1 Linux build.
Windows preflight: GNU Make platform configurations/overrides, host rejection, shell syntax, workflow structure, actual PE fixture export parser and non-PE rejection PASS. Fixture was generated using Linux binutils; not a Windows scientific build. No Windows host, UCRT64 compiler or Wine available in sandbox, so native DLL compilation/loading and numerical results are not claimed. Full external atomic-data tests not repeated; M0 retained.
Evidence: qualification/native/evidence/linux-x86-64-v0.3.128, windows-preflight and macos-v0.3.127.1. Original baseline comparator and captures unchanged.

## Run on GitHub Actions
Commit source to repository including .github/workflows/native-windows.yml. Once workflow is available on default branch, Actions > Native Windows qualification > Run workflow. Return native-windows-x86_64.zip even if workflow fails. Uses windows-2025 x64; MSYS2 setup action msystem UCRT64; Fortran package mingw-w64-ucrt-x86_64-gcc-fortran. References: https://docs.github.com/en/actions/how-tos/write-workflows/choose-where-workflows-run/choose-the-runner-for-a-job ; https://github.com/msys2/setup-msys2 ; https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc-fortran .

## Local Windows alternative
Install official Windows x64 Python 3.12 (not MSYS Python) and MSYS2. Update MSYS2 per its normal update procedure. In PowerShell:
    py -3.12 -m pip install --only-binary=:all: numpy==2.3.5 scipy==1.17.0 pytest==9.2.0
    py -3.12 -c "import sys; print(sys.executable)"
Then open the MSYS2 UCRT64 shell and cd to the source tree:
    pacman -S --needed make mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-gcc-fortran mingw-w64-ucrt-x86_64-binutils
    export CT_PYTHON='C:/path/to/native/python.exe'  # replace with output from above
    bash qualification/native/qualify_windows_x86_64.sh qualification-results-windows-x86_64
The evidence directory must not exist; use a fresh name on retry. The runner registers the trusted UCRT64 bin directory with the existing loader, does not bundle runtimes and does not download full atomic databases. A PASS requires all gates, original tolerance rtol=1e-10 plus unchanged field-specific abs tol and exact same-host repeatability. Do not accept M3.3 until actual Windows evidence is verified.
