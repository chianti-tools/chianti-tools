# Optional C++ backend

This directory contains the optional C++ shared library used by `chianti-tools`
for selected accelerated numerical kernels.

Build with either:

```bash
./build_lib.sh
```

or:

```bash
make
```

Both commands create `libctpop.so` in this directory.  The Python wrapper also
honors:

```bash
export CHIANTI_TOOLS_CPP_LIB=/path/to/libctpop.so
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
