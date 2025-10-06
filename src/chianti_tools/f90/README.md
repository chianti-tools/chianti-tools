# chianti-tools Fortran CEL backend

This backend builds `libctcel_f90.so`, a small Fortran90 shared library for testing EQUIB-style statistical-equilibrium population, diagnostic, and CEL-abundance loops through `ctypes`. Source installs build this library automatically during `pip install .`; the manual commands below are useful for development or rebuilding in-place.

The default build flags include `-ffree-line-length-none` so long interface declarations compile reliably with gfortran.

Build with either:

```bash
make
```

or:

```bash
./build_lib.sh
```

Then use:

```python
ct.calc_populations(..., pop_solver="f90")
ct.calc_temperature(..., diag_solver="f90_fast")
ct.calc_density(..., diag_solver="f90_fast")
```

This is experimental. The Python/NumPy backend remains the reference backend.
