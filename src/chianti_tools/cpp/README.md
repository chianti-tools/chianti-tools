# Optional C++ population backend

Build the optional shared library from the source tree with:

```bash
cd src/chianti_tools/cpp
./build_lib.sh
```

This creates `libctpop.so`.  When the library is present, use:

```python
ct.calc_populations(..., pop_solver="cpp")
ct.calc_temperature(..., pop_solver="auto")
```

`pop_solver="auto"` uses the C++ backend if the shared library is found and
falls back to NumPy otherwise.  `pop_solver="cpp"` raises a clear error if the
library has not been built.
