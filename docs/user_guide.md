# chianti-raw User Guide

## Purpose

`chianti-raw` reads raw CHIANTI atomic data files and returns NumPy arrays and
plain Python dictionaries. It is intended for post-processing codes that want
direct control over level-population solvers, emissivity calculations, or data
conversion.

It does not replace ChiantiPy. ChiantiPy is the full CHIANTI modeling interface;
`chianti-raw` is a small raw-data reader.

## Installation

```bash
pip install .
```

For development:

```bash
pip install -e ".[dev]"
pytest
```

## Reading energy levels

```python
import chianti_raw as cr

elj = cr.read_elj("../chianti11", "o", "iii", level_num=6)

print(elj["level"])
print(elj["configuration"])
print(elj["term"])
print(elj["j_v"])
print(elj["g"])
print(elj["ej"])
```

Returned keys include:

```text
level          1-based CHIANTI level index
configuration  spectroscopic configuration string
term           term label such as 3P or 1D
j_v            J value
g              statistical weight
ej             preferred energy in cm^-1
ej_obs         observed energy in cm^-1
ej_theory      theoretical energy in cm^-1
reference      cleaned CHIANTI reference lines
```

## Reading transition probabilities

```python
aij = cr.read_aij("../chianti11", "o", "iii", level_num=6)

print(aij["level1"])
print(aij["level2"])
print(aij["wavelength"])
print(aij["a_value"])
print(aij["aij"])
```

The dense matrix uses:

```text
aij[lower-1, upper-1] = A(upper -> lower)
```

## Reading collision strengths

```python
import numpy as np
import chianti_raw as cr

T = np.logspace(2, 6, 41)

omij = cr.read_omij(
    "../chianti11",
    "o",
    "iii",
    temperature=T,
    collision_format="auto",
)

print(omij["temperature"])
print(omij["level1"])
print(omij["level2"])
print(omij["strength"])
```

`strength` has shape:

```text
n_transition x n_temperature
```

and contains the effective collision strength evaluated on the requested
temperature grid.

## Collision file auto-detection

`collision_format="auto"` chooses:

```text
.scups first
.splups second
```

Use `collision_format="scups"` or `collision_format="splups"` to force one
format.

## AtomNeb-compatible mode

```python
omij = cr.read_omij_atomneb("../chianti11", "o", "iii")
```

or:

```python
omij = cr.read_omij(
    "../chianti11",
    "o",
    "iii",
    atomneb_compatible=True,
)
```

This prepends a pseudo-row:

```text
level1[0] = 0
level2[0] = 0
strength[0] = temperature grid
```

Real transitions start at row 1, matching the style of AtomNeb `AtomOmij.fits`.

## Reading all data for one ion

```python
ion = cr.read_ion("../chianti11", "o", "iii", level_num=70)

elj = ion["elj"]
aij = ion["aij"]
omij = ion["omij"]
```

## Command-line usage

```bash
chianti-raw ../chianti11 --atom o --ion iii --level-num 6
```

List available ions:

```bash
chianti-raw ../chianti11 --list-ions
```

## Supported versions

| Source | Collision file |
|---|---|
| CHIANTI 6/7 | `.splups` |
| original CHIANTI 8/9/10/11 | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.splups` |
