# v0.3.124 — M1 GNU Make modernization
Date: 2026-12-09. Disposition: ACCEPT for Linux native compilation and frozen regression preservation; macOS and Windows configurations tested but native compilation/execution not qualified.

## Scope and design
- Adapt XSTAR-tools v0.6.91.5 platform conventions; GNU Make only, no CMake/Ninja.
- Explicit command-line PLATFORM=linux|macos|windows wins; otherwise OS=Windows_NT or MSYS/MinGW/Cygwin uname gives windows, Darwin gives macos, Linux/default gives linux. Environment PLATFORM deliberately ignored like XSTAR.
- Linux: original g++/gfortran defaults, scientific compiler flags and shared linker command. macOS: clang++/gfortran, -dynamiclib and @rpath install name. Windows: GNU MinGW compilers, -shared and --export-all-symbols, no Unix PIC; DLL names match existing CEL loaders.
- Environment and command-line compiler/flag overrides; LDFLAGS additive, SHLIB_LDFLAGS configurable shared-link mode. CXXFLAGS/FFLAGS replace defaults. Caller must retain required technical flags and qualify any changed numerical flags. No fast-math added.
- Independent C++ CEL and PIE targets support -j2. Fortran single translation unit. Clean removes supported and legacy artifacts across platforms. Mixed clean/all serialized to avoid clean/build race (use clean then parallel all for maximum concurrency). Makefiles are dependencies. Clean before changing toolchain/flags/platform. build_lib.sh wrappers now delegate to GNU Make rather than duplicate compiler commands.
- Native scientific sources, loaders, original regression test sources, atomic data, and Python packaging logic unchanged. M2/M3 handle platform-specific loaders and packaging. No native macOS or Windows runtime claim.

## Evidence
Evidence is in evidence/. Linux Debian 13 x86-64, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, GCC/GFortran 14.2.0, pytest 9.2.0. GNU Fortran toolchain extracted locally and FC command supplied with compiler search paths. 
- Clean all build passed, separate explicit Linux parallel C++ build passed; ELF libraries resolved by ldd without missing dependencies.
- 351/351 existing tests passed, zero skipped (one AnyIO plugin warning).
- Original v0.3.122 synthetic scientific baseline: 596/596 numeric leaves exactly identical, maximum relative difference 0.0.
- The three native shared libraries are byte-identical by cmp and SHA-256 to the original baseline libraries in this sandbox.
- Platform configuration checks for both Makefiles and all three platforms, simulated host detection, unsupported platform rejection, environment and command-line compiler/flag override precedence, and cross-platform cleanup passed. Both shell wrappers also passed print-config forwarding. These are dry runs/config checks, not foreign compilation.
- Full workstation real-data baseline (15,199 exact values, 71 cases) accepted at M0, see SCIENCE_FREEZE_v0.3.123.1_ACCEPT.md. The full datasets are still not available in this sandbox; M1 cannot independently rerun that full real-data suite here. The prior partial RC dataset was retested: 53/53 values exactly identical across 18 successful cases, with the same two known missing-O-II failures. No changes to algorithms or inputs; exact native binary parity supports Linux regression preservation.

## Reproduce
From the source root with GNU Make, g++, gfortran, NumPy, SciPy and pytest:
```bash
python qualification/m1/check_makefiles.py
make -C src/chianti_tools/cpp print-config
make -C src/chianti_tools/f90 print-config
make -C src/chianti_tools/cpp clean
make -C src/chianti_tools/f90 clean
make -C src/chianti_tools/cpp -j2 PLATFORM=linux all
make -C src/chianti_tools/f90 -j2 PLATFORM=linux all
export CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
PYTHONPATH=src python -m pytest -o addopts='' -q -ra
PYTHONPATH=src:tests python qualification/baseline/capture_science.py /tmp/m1-capture.json
python qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json /tmp/m1-capture.json
```
On the workstation with actual data, the existing qualification/real_data/run_local.sh can repeat the 1000-sample qualification against v0.3.122 if desired; use SciPy and a fresh output directory. Native macOS and Windows qualification belongs to later milestones; select compiler and platform explicitly where appropriate. Existing setup.py and PIE loader remain Linux-centric.
