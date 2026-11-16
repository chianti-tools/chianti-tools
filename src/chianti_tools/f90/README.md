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

## M1 — platform-aware GNU Make

The GNU Fortran default is `gfortran` on all platforms. Linux builds
`libctcel_f90.so`, macOS `libctcel_f90.dylib`, and MinGW Windows
`ctcel_f90.dll`. Use GNU Make with a POSIX shell (MSYS2/MinGW for Windows).

```bash
make print-config
make clean
make -j2 all
make PLATFORM=macos FC=gfortran print-config
make PLATFORM=windows FC=x86_64-w64-mingw32-gfortran print-config
```

`FC`, `FFLAGS`, and `LDFLAGS` are configurable through environment or command
line. `FFLAGS` replaces defaults; retain required options such as
`-ffree-line-length-none` and Unix PIC. `LDFLAGS` appends extra linker
options, and `SHLIB_LDFLAGS` overrides platform shared-library mode.
The convenience script delegates to Make and forwards arguments. Clean
before switching flags, compilers or platforms. No native source changes.
