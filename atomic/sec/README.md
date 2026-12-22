# Secondary-electron energy deposition

Reference: Furlanetto, S. R., & Stoever, S. J. (2010), *MNRAS*, 404, 1869–1878, “Secondary ionization and heating by fast electrons.” DOI: [10.1111/j.1365-2966.2010.16401.x](https://doi.org/10.1111/j.1365-2966.2010.16401.x).

Original archive: https://cosmicdawn.astro.ucla.edu/elec_interp.tar (maintainer-supplied copy). The three C/header files and fourteen numerical tables are retained byte-for-byte; macOS resource-fork files are omitted. Redistribution permission has not been established; these original files are restored to the source candidate; public redistribution clearance remains pending.

## Contents and conventions

- `elec_interp.c`, `elec_interp.h`: original interpolation routines.
- `xray_interp.c`: original example/application code.
- `x_int_tables/`: 14 H-ionization states, 258 kinetic-energy samples from 10 to 9937.21 eV. The printed header gives H I, He I, He II fractions, redshift and temperature. These describe an IGM H/He mixture, not a general metal-rich plasma.

Columns: electron kinetic energy (eV), total ionization energy fraction, heating fraction, excitation fraction, Ly-alpha photon yield, H I, He I and He II ionization yields (events per electron), and comparison Shull heating fraction. Despite the column label “Photon Energy”, the original C comments specify electron kinetic energy, excluding the primary ionization threshold. Ly-alpha is included in excitation, not an additional loss.

## chianti-tools

```python
from chianti_tools import rt
model = rt.FS10Deposition('atomic/sec')
print(model.raw(100., .1, reference=False))
```

The diagnostic `raw(..., reference=True)` preserves original C coordinates, endpoint conventions and analytic energy locator. The physical deposition model instead uses actual header-derived H II fractions and sorted printed energy nodes. It converts yields to energies (13.6, 24.6, 54.4 eV), suppresses subthreshold channels, repairs small printed budget inconsistencies by proportional rescaling when necessary, and keeps unallocated energy unresolved. Ly-alpha is capped by excitation. Below 10.2 eV local thermalization is an explicit assumption. Above the final energy, the default leaves kinetic power unresolved; `high_energy='asymptotic'` explicitly holds the final fractions constant. `ionized_outside='clip'` (default) uses nearest x node; `'raise'` rejects out-of-range values. The actual H/He target correction suppresses nominal ionization yields without increasing them or assigning suppressed energy to heat. This is an approximation, not a new Monte Carlo calculation.

Use `FS10PrimaryKernels` and both radiation moments for grouped primary deposition, followed by `solve_coupled_equilibrium`. Auger kinetic energies, electron transport, secondary metal ionization, and thermal balance are not included. The original C initializer has an undersized token buffer; the qualifier compiles a temporary copy with that buffer enlarged for safety, never modifies the original file. The original C locator is preserved only in the diagnostic path; it can select an interval different from a search of the printed energy grid.

## Inventory preservation (D5e.5d)

Original numerical and source files, descriptions, and historical qualifications remain unchanged. This documentation update does not expand the data validity or resolve redistribution permissions.

## Direct-file SHA-256 inventory

```text
02e42a9fc8cc2d39c10f3485e33442b2538d9fbbd22a9e41843df5c1277328ad  elec_interp.c
16c1c3fe5d86c4660f2adc67cf6b931039b174cb26e81da879062c9bdef2b161  elec_interp.h
c5b45045ad5e9a8a4466c85b9230d9deee5219dac11b9e0f478eaeb4223b1b00  xray_interp.c
```
