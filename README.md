# chianti-direct

`chianti_direct` is a small Python library that reads CHIANTI atomic-data folders
directly, without first converting them to AtomNeb FITS files.

It is intended for post-processing codes that need the same basic CEL atomic
data that AtomNeb/pyEQUIB-style workflows use:

- energy levels, `Ej`, from `.elvlc`
- transition probabilities, `Aij`, from `.wgfa`
- electron effective collision strengths, Ωij/Υij, from `.scups` or `.splups`

## Supported data layouts

The parser is designed for the CHIANTI directory layout:

```text
chianti_root/
  o/
    o_3/
      o_3.elvlc
      o_3.wgfa
      o_3.scups     # original CHIANTI 9 / CHIANTI 10 / CHIANTI 11
```

It also supports older Cloudy-converted CHIANTI 9 style collision files:

```text
chianti_root/
  o/
    o_3/
      o_3.elvlc
      o_3.wgfa
      o_3.splups
```

Use `collision_format="auto"` to prefer `.scups` when present and fall back to
`.splups`.

## Installation

From this directory:

```bash
pip install -e .
```

The only runtime dependency is NumPy.

## Example: O III energy levels

```python
import chianti_direct as cd

root = "../chianti11"
atom = "o"
ion = "iii"

oiii_elj_data = cd.read_elj(root, atom, ion, level_num=6)

print(oiii_elj_data["j_v"])
print(oiii_elj_data["ej"])
```

Output is similar in style to AtomNeb:

```text
[0. 1. 2. 2. 0. 2.]
[0.000000e+00 1.132000e+02 3.062000e+02 ...]
```

`ej` is in `cm^-1`.

## Example: collision strengths

```python
import numpy as np
import chianti_direct as cd

T = np.array([100.0, 158.5, 251.2, 398.1, 631.0])

oiii_omij_data = cd.read_omij(
    "../chianti11",
    "o",
    "iii",
    temperature=T,
    collision_format="auto",
)

print(oiii_omij_data["level1"][:5])
print(oiii_omij_data["level2"][:5])
print(oiii_omij_data["temperature"])
print(oiii_omij_data["strength"][0])
```

Notes:

- `level1` and `level2` are CHIANTI 1-based levels.
- `strength` has shape `(n_transition, n_temperature)`.
- `strength[i]` is the effective collision strength evaluated on the requested
  temperature grid.

## Example: transition probabilities

```python
import chianti_direct as cd

oiii_aij_data = cd.read_aij("../chianti11", "o", "iii", level_num=6)

print(oiii_aij_data["aij"][0])
```

`aij[lower-1, upper-1]` contains the radiative transition probability
`A(upper -> lower)` in `s^-1`.

## Read all three data types at once

```python
ion = cd.read_ion(
    "../chianti11",
    "o",
    "iii",
    level_num=70,
    collision_format="auto",
)

elj = ion["elj"]
aij = ion["aij"]
omij = ion["omij"]
```

## Command-line inspection

```bash
python -m chianti_direct.cli ../chianti11 --atom o --ion iii --level-num 6
```

List available ions:

```bash
python -m chianti_direct.cli ../chianti11 --list-ions
```

## Returned dictionary keys

### `read_elj`

```python
{
    "level",          # 1-based CHIANTI level index
    "configuration",
    "term",
    "j_v",            # J value
    "g",              # 2J+1 statistical weight
    "ej",             # preferred energy in cm^-1
    "ej_obs",
    "ej_theory",
    "reference",
}
```

### `read_aij`

```python
{
    "level1",         # lower level, 1-based
    "level2",         # upper level, 1-based
    "wavelength",     # Angstrom
    "gf",
    "a_value",        # s^-1
    "aij",            # dense matrix, aij[lower-1, upper-1]
    "label",
    "reference",
}
```

### `read_omij`

```python
{
    "level1",         # lower level, 1-based
    "level2",         # upper level, 1-based
    "delta_e_ryd",
    "gf",
    "spline_type",
    "c_param",
    "temperature",    # K
    "strength",       # effective collision strengths
    "scaled_x",
    "scaled_y",
    "reference",
}
```

## Caveat about Ω vs Υ naming

CHIANTI `.scups` and `.splups` files tabulate scaled effective collision
strengths. This library evaluates those records on a physical temperature grid
and returns the effective collision strength, commonly denoted Υ(T). Some older
post-processing code calls this `Omega` or `Omij`; in this package the returned
array is named `strength` to avoid over-promising a particular notation.


## AtomNeb-compatible Omij layout

AtomNeb's `read_omij()` includes a pseudo-row at index 0:

```python
level1[0] = 0
level2[0] = 0
strength[0] = temperature_grid
```

To reproduce this layout:

```python
omij = cd.read_omij(
    root,
    "o",
    "iii",
    collision_format="auto",
    atomneb_compatible=True,
)

print(omij["level1"][:5])
print(omij["level2"][:5])
print(omij["strength"][0])
```

or use the convenience wrapper:

```python
omij = cd.read_omij_atomneb(root, "o", "iii", collision_format="auto")
```

Without `atomneb_compatible=True`, `level1`, `level2`, and `strength`
contain only real transitions, and the temperature grid is stored separately
as `omij["temperature"]`.


## CHIANTI 6/7 O III-style files

Version 0.1.2 also strips the older CHIANTI 6/7 configuration-index column
from `.elvlc` rows such as:

```text
idx cfg_index configuration mult Lint L J g Eobs ...
```

The physical data were already readable; this update makes the returned
`configuration` strings match the later CHIANTI style more closely.


## Optional CHIANTI-to-AtomNeb FITS converter

This distribution bundles the standalone converter as:

```python
chianti_direct.chianti2atomneb
```

The core `chianti_direct` reader remains NumPy-only. The FITS converter requires
Astropy, so install the optional dependency when you need FITS output:

```bash
pip install -e ".[fits]"
```

After installation you can run:

```bash
chianti2atomneb --chianti-root ./chianti11 --out-dir ./atomneb_chianti11 --tag CHI110
```

or from Python:

```python
import chianti_direct as cd
cd.run_chianti2atomneb([
    "--chianti-root", "./chianti11",
    "--out-dir", "./atomneb_chianti11",
    "--tag", "CHI110",
])
```

For long-term maintainability, keeping `chianti2atomneb.py` as a separate
standalone script is still recommended unless you specifically want one
installable package with both direct reading and FITS conversion.
