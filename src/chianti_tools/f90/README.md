# chianti-tools Fortran backend

This optional backend builds `libctpop_f90.so`, a small Fortran90 shared library
for testing EQUIB-style statistical-equilibrium population and diagnostic loops
through `ctypes`.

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
