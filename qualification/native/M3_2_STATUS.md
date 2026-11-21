# v0.3.127 — M3.2 macOS Intel and ARM64 native qualification
Date: 2026-12-09. Disposition: **READY FOR NATIVE TEST / PENDING macOS ACCEPTANCE**. Linux regression ACCEPT.

## Scope
Based on v0.3.126. Preserve all scientific sources, ctypes API, native Makefiles, data, and existing tests. Changes: version metadata, macOS qualification script, manual two-host GitHub Actions workflow, ignore generated dylibs, documentation and evidence. GPL-3.0-only. No CMake/Ninja or package distribution changes.

## Evidence actually obtained
- Linux x86-64: clean GCC/GFortran 14.2 builds, ELF inspection, ldd -r, nm and ctypes all PASS, 22/22 required exports, 361 tests passed with one third-party deprecation warning and no skips.
- Two independent runs compare 596/596 numeric leaves exactly to frozen v0.3.122, maximum relative difference 0; 13 fixed-input MC cases, exact repeatability. All three Linux binaries are byte-identical to original v0.3.122 sandbox binaries.
- macOS preflight only: shell syntax, Linux host rejection for both requested architectures, GNU Make print-config and dry-run for clang++/gfortran with -dynamiclib and @rpath install names; workflow YAML parsed, matrix checked. The existing 10 native-runtime tests also passed (including simulated Darwin discovery).
- No macOS host or SDK available. No Mach-O compilation, dyld load, native macOS science run, or GitHub Actions execution was performed. No macOS acceptance claim. Full external databases not newly qualified; retain M0 evidence. No tolerances relaxed.

## Native gates (both architectures)
The script qualification/native/qualify_macos.sh rejects non-Darwin, wrong process architecture and Rosetta. It verifies native 64-bit Python, actual Clang and GNU Fortran compiler families, clean build and no stale detected library, single-architecture Mach-O dylibs using lipo and otool, @rpath install names, dependency load commands, exported symbols (Mach-O leading underscore normalized), SHA-256, doctor exact selected paths and all 22 required symbols, eager dyld resolution via ctypes RTLD_NOW, all 361 or more pytest cases without skip, then two unchanged frozen science captures including the 13 MC cases. Comparison uses existing rtol=1e-10 and the existing field-specific absolute tolerance. Repeat captures must be exactly equal on the same host. Cross-platform equality need not be bitwise; tolerance changes are not permitted to conceal regressions. System libraries may be in the dyld shared cache, so runtime load rather than filesystem existence is the dependency resolution gate.

## Run on macOS
Install Apple Command Line Tools, Homebrew GNU Fortran (gcc), and native Python 3.12. The reference NumPy/SciPy versions have macOS x86-64 and arm64 CPython 3.12 wheels. In an activated native environment:
```bash
python -m pip install numpy==2.3.5 scipy==1.17.0 pytest==9.2.0
# If gfortran is versioned, set FC to the actual executable.
export CXX=clang++
export FC=gfortran
export PYTHON=python
# Intel (run on Intel Mac):
bash qualification/native/qualify_macos.sh x86_64 ./qualification-results-macos-x86_64
# Apple Silicon (run on Apple Silicon Mac):
bash qualification/native/qualify_macos.sh arm64 ./qualification-results-macos-arm64
```
Output directory must not exist. MAKE, CXX, FC, PYTHON and JOBS are supported. The script intentionally clears inherited flag overrides; use a separate qualification if changing flags. It leaves built libraries for examination. No full external atomic data download is required. On failure, provide the entire output directory including build/pytest/capture logs.

## Alternative: GitHub Actions
The archive contains .github/workflows/native-macos.yml (manual workflow_dispatch, read-only repository permission, fail-fast false). After committing the candidate files to your repository and making the workflow available on the default branch, use Actions > Native macOS qualification > Run workflow. Jobs use macos-15-intel (x86_64) and macos-15 (arm64), native Python 3.12 with pinned science dependencies, Clang and Homebrew GFortran. Each uploads evidence even on failure. No release publishing, CMake, or atomic download. GitHub runner label reference: https://docs.github.com/en/actions/how-tos/write-workflows/choose-where-workflows-run/choose-the-runner-for-a-job . Workflow was prepared and checked locally, not dispatched.

## Closure
Both hosts must pass every gate. Return the two evidence directories/artifacts for independent review and acceptance. If failures appear, fix only platform/build/runtime/test infrastructure necessary to preserve frozen science; do not change numerical algorithms or loosen tolerances. Linux remains accepted, macOS Intel and ARM64 pending, Windows and Linux ARM64 pending.
