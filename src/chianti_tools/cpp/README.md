# C++ CEL backend

This directory contains the C++ shared library used by `chianti-tools` for accelerated CEL/statistical-equilibrium kernels. Source installs build this library automatically during `pip install .`; the manual commands below are useful for development or rebuilding in-place.

Build with either:

```bash
./build_lib.sh
```

or:

```bash
make
```

On Linux both commands create `libctcel.so` and `libctpie.so` in this directory.
For native build configuration on macOS and MinGW Windows, see the M1 notes below.
The Python wrapper also
honors:

```bash
export CHIANTI_TOOLS_CEL_CPP_LIB=/path/to/libctcel.so
```

Current C++ entry points:

- `ct_solve_populations_from_rates`: dense statistical-equilibrium solve from a
  precomputed rate matrix.
- `ct_solve_density_equib`: fixed-temperature density-diagnostic loop.  Python
  builds the radiative and collisional rate components; C++ performs the
  repeated population solves and line-ratio evaluations for the density search.
- `ct_solve_temperature_equib`: temperature-diagnostic loop.  Python passes
  level data, transition lists, and tabulated effective collision strengths;
  C++ performs the coarse-to-fine search, interpolates collision strengths,
  builds rate matrices, solves populations, and evaluates line ratios.

Use from Python with:

```python
ct.calc_density(..., diag_solver="cpp_fast", pop_solver="auto")
ct.calc_temperature(..., diag_solver="cpp_fast", pop_solver="auto")
```

Temperature diagnostics still use the Python `grid` or `equib` diagnostic
solvers because temperature-dependent collision-strength interpolation remains
in Python.


# C++ PIE backend

This directory also contains `ct_pie_backend.cpp`, the optional C++ backend for
`chianti_tools.pie`.  The shared library is `libctpie.so` and is built by the
same `make`/`build_lib.sh` commands.  Python reads the atomic data and builds
rate arrays; C++ accelerates adjacent ion-chain normalization and the O/He
two-zone scan/root/weight kernel.

Use from Python with:

```python
from chianti_tools import pie
result = pie.calc_icfs(..., solver="cpp")
```

The loader also honors an explicit `pie_cpp_lib=` argument when users want to
test a non-default shared-library path.

## M1 — platform-aware GNU Make

| Platform | CEL library | PIE library | Default compiler |
|---|---|---|---|
| Linux | libctcel.so | libctpie.so | g++ |
| macOS | libctcel.dylib | libctpie.dylib | clang++ |
| MinGW Windows | ctcel.dll | ctpie.dll | g++ |

```bash
make print-config
make clean
make -j2 all
# Explicit platform selection (requires the corresponding toolchain):
make PLATFORM=macos print-config
make PLATFORM=windows print-config
# Optional compiler overrides, e.g. cross compiler:
make PLATFORM=windows CXX=x86_64-w64-mingw32-g++ -j2 all
```

Use a POSIX shell (MSYS2/MinGW for Windows). Both independent libraries can
build concurrently. The convenience script delegates to the Makefile and
forwards arguments. `CXX`, `CXXFLAGS`, and `LDFLAGS` may be set through the
environment or GNU Make command line. `LDFLAGS` adds extra linker options;
`SHLIB_LDFLAGS` overrides the platform shared-library mode. Custom
`CXXFLAGS` replaces the default flags and must retain required options such
as `-std=c++17` and Unix PIC. Clean before switching compilers, platforms, or
flags; clean removes supported platform artifacts and legacy names.
M1 validates native Linux; macOS/Windows are configuration-only checks.
Portable loaders and wheel/Conda packaging are later milestones.

## Optional synthesis backend (M11.9)

`make synth OPENMP=1` builds `libctsynth.so` on Linux (platform extension
elsewhere); `make synth OPENMP=0` builds serial C++. This is an explicit
manual build separate from automatic CEL/PIE packaging. Use
`synth.native_synth_status()` and `backend="cpp", threads=4` for AMR map/PPV
interfaces. No fast-math flags; do not replace the accepted physics algorithms.
See `qualification/synth/M11_9_STATUS.md` for reference comparisons and timings.

## M12.5k.5 additive native cooling ABI

`make rt OPENMP=1` builds the fused six-process cooling kernel; `make rt-static OPENMP=0` builds the standalone archive. The header documents fixed warm ionic ordering, array shapes and caller-owned buffers. Supply the qualified table and binary64 guard cutoffs prepared from the accepted predicates. The C ABI does not validate atomic file identities. Do not use fast-math. See `examples/rt_native_cooling_example.cpp` for a manufactured standalone example and `qualification/rt/M12_5K5_STATUS.md` for the scientific qualification commands.
