# v0.3.125 — M2 native runtime qualification
Date: 2026-12-09. Disposition: ACCEPT on Linux reference host.

## Implementation
- Centralized all ctypes.CDLL calls in native_runtime.py, with host-native names, environment overrides, existing CEL legacy names and PIE legacy/cwd discovery.
- Explicit PIE paths remain strict; missing environment overrides fall back as before for CEL. PIE supports new environment overrides. Existing solver selection, feature-specific PIE compatibility, ctypes signatures, CEL handle caches and numerical calculations remain unchanged. Set environment overrides before the first native call.
- Windows registers existing selected-library, packaged/vendored, Python/Conda, MinGW and explicitly configured dependency directories with os.add_dll_directory, retaining handles and not modifying PATH. Windows actual runtime dependencies require native qualification later.
- compiled_backend_status() retains cpp/f90 and adds pie. file_found, loadable and usable are distinct; missing exports are reported. Full PIE status requires all five modern exports; individual legacy features require only the relevant subset.
- doctor and doctor --json report all three backends, paths, platform/architecture and detailed errors. Exit 0 when all usable, otherwise 1. Does not require external atomic data.
- GPL-3.0-only, GNU Make only. No changes to setup.py, distribution recipes, native code, compiler flags, or atomic data.

## Evidence
Linux x86-64, Python 3.12.16, GCC/GFortran 14.2, NumPy 2.3.5, SciPy 1.17.0.
- All three Linux libraries built successfully and load successfully (9 C++ CEL, 8 Fortran CEL, 5 C++ PIE required symbols).
- Doctor returns 0 with the libraries built and 1 after clean (no libraries).
- Full regression suite: 361 passed, one dependency deprecation warning, no skips. 351 original tests retained, two discovery/status tests updated for new contract; 10 additional cases test all platform names, overrides/legacy, explicit PIE paths, missing exports and failed load, mock Windows DLL directory API and doctor JSON/exit status.
- Frozen v0.3.122 synthetic baseline: 596/596 numeric leaves exact, max relative difference 0.
- Linux binary parity: all three byte-identical to original baseline, ldd resolves dependencies.
- Partial external atomic data: 53/53 values exact; same two O II failures from missing full SSB17 data. Full external data not available here; M0 full real-data qualification remains the accepted reference (15,199 exact values). No local repeat of M1 required for this milestone.
- Native macOS/Windows compilation and execution NOT qualified: discovery and dependency registration are simulated, not claims of native support verified on hardware.
- All evidence is under evidence/. The release archive is clean source, without sandbox-specific binaries.

## Reproduce on Linux
From source root:
```bash
make -C src/chianti_tools/cpp -j2 all
make -C src/chianti_tools/f90 -j2 all
export PYTHONPATH=src CHIANTI_TOOLS_NO_PROMPT=1 OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg
python -m chianti_tools.cli doctor
python -m chianti_tools.cli doctor --json
python -m pytest -o addopts='' -q -ra
PYTHONPATH=src:tests python qualification/baseline/capture_science.py /tmp/m2-capture.json
python qualification/baseline/compare_science.py qualification/baseline/scientific-baseline-full.json /tmp/m2-capture.json
```
No CMake/Ninja, no pip/conda release required. Proceed to M3 distribution/build integration, preserving this runtime and science freeze.
