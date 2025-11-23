# Atomic rate-fit data

This folder contains compact atomic rate-fit data used by `chianti_tools.cie`
for the optional analytic/fit-based collisional-ionization-equilibrium (CIE)
calculation.

The default CIE method in `chianti_tools.cie` remains `method="chianti"`,
which interpolates the tabulated CHIANTI `ioneq/chianti.ioneq` ion fractions.
The optional `method="fit"` computes an approximate CIE balance from rate-fit
coefficients in this folder.

## Folder contents

### `col/`

Electron-impact collisional ionization rate-coefficient fits.

Reference:

G. S. Voronov (1997), *Atomic Data and Nuclear Data Tables*, 65, 1,
“A practical fit formula for ionization rate coefficients of atoms and ions by
electron impact: Z = 1--28.”

Main file used by `chianti_tools.cie`:

- `col/cfit.dat`

### `auger/`

Auger and multiple-ionization branching probabilities after inner-shell
vacancies.

Reference:

Kaastra, J. S., & Mewe, R. (1993), *Astronomy and Astrophysics Supplement
Series*, 97, 443.

Main file distributed here:

- `auger/table2`

These data are included for future inner-shell/Auger workflows. The current
`method="fit"` CIE solver uses adjacent-stage ionization/recombination balance
and does not yet include Auger/multiple-ionization couplings.

### `rec/`

Radiative recombination rate-coefficient fits.

Reference:

Badnell, N. R. (2006), *Astrophysical Journal Supplement Series*, 167, 334--342,
“Radiative recombination data for modeling dynamic finite-density plasmas.”

Main file used by `chianti_tools.cie`:

- `rec/table1.dat`

The paper PDF is intentionally not kept in this folder.

### `die/`

Dielectronic recombination rate-coefficient fits.

High-temperature dielectronic recombination references include:

- S. M. V. Aldrovandi & D. Pequignot (1973), *Astronomy and Astrophysics*, 25, 137.
- J. M. Shull & M. Van Steenberg (1982), *Astrophysical Journal Supplement Series*, 48, 95.
- M. Arnaud & R. Rothenflug (1985), *Astronomy and Astrophysics Supplement Series*, 60, 425.

Low-temperature dielectronic recombination references include:

- H. Nussbaumer & P. J. Storey, *Astronomy and Astrophysics*, 126, 75.
- H. Nussbaumer & P. J. Storey, *Astronomy and Astrophysics Supplement Series*, 64, 545.
- H. Nussbaumer & P. J. Storey, *Astronomy and Astrophysics Supplement Series*, 69, 123.

Main files used by `chianti_tools.cie`:

- `die/hdr.dat`
- `die/ldr.dat`

## CIE balance used by the fit method

For an element with atomic number `Z`, the fit-based CIE solver tracks
fractions as a function of the number of bound electrons `N`:

- `N = Z`: neutral atom
- `N = 0`: fully stripped ion

At each temperature, adjacent stages are balanced as

```text
f_N C_N(T) = f_{N-1} alpha_to_N(T)
```

where `C_N(T)` is the Voronov electron-impact ionization rate from `N` bound
electrons to `N-1`, and `alpha_to_N(T)` is the sum of radiative and
dielectronic recombination rates from `N-1` to `N`.

The fractions are normalized so that the sum over all charge states of one
element is one.
