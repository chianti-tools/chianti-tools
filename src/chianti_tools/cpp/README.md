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

Both commands create `libctcel.so` in this directory.  The Python wrapper also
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
