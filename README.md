# chianti-raw

`chianti-raw` is a lightweight Python reader for raw CHIANTI atomic-data files.

It reads CHIANTI folders directly and exposes the basic atomic data needed by
post-processing and level-population codes:

- energy levels, `Ej`, from `.elvlc`
- transition probabilities, `Aij`, from `.wgfa`
- electron effective collision strengths, `Υij(T)`, from `.scups` or `.splups`

The import name is:

```python
import chianti_raw as cr
```

## Scope

`chianti-raw` is a data-access layer, not a replacement for ChiantiPy. Use
ChiantiPy for official CHIANTI spectral synthesis and plasma modeling. Use
`chianti-raw` when you want direct access to raw file contents across several
CHIANTI database generations.

## Supported CHIANTI layouts

| Data source | Level file | A-value file | Collision file |
|---|---|---|---|
| CHIANTI 6/7 | `.elvlc` | `.wgfa` | `.splups` |
| original CHIANTI 8/9/10/11 | `.elvlc` | `.wgfa` | `.scups` |
| Cloudy-converted CHIANTI 9-style | `.elvlc` | `.wgfa` | `.splups` |

The package expects the standard CHIANTI tree:

```text
chianti_root/
  o/
    o_3/
      o_3.elvlc
      o_3.wgfa
      o_3.scups
```

It can also read compact single-ion layouts such as:

```text
chianti_root/
  o/
    o_3.elvlc
    o_3.wgfa
    o_3.scups
```

## Installation

From a local source checkout:

```bash
pip install .
```

For development and tests:

```bash
pip install -e ".[dev]"
pytest
```

## Quick example

```python
import numpy as np
import chianti_raw as cr

root = "../chianti11"

elj = cr.read_elj(root, "o", "iii", level_num=6)
print(elj["j_v"])
print(elj["ej"])

aij = cr.read_aij(root, "o", "iii", level_num=6)
print(aij["aij"][0])

T = np.array([100.0, 158.5, 251.2, 398.1, 631.0])
omij = cr.read_omij(root, "o", "iii", temperature=T, collision_format="auto")
print(omij["level1"][:5])
print(omij["level2"][:5])
print(omij["strength"][0])
```

## AtomNeb-compatible collision table layout

By default, `read_omij()` returns only real transitions and stores the
temperature grid separately in `omij["temperature"]`.

To mimic AtomNeb's `AtomOmij.fits` table layout, where row 0 is a pseudo-row
containing the temperature grid, use:

```python
omij = cr.read_omij(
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

or:

```python
omij = cr.read_omij_atomneb(root, "o", "iii")
```

## Command line

Inspect one ion:

```bash
chianti-raw ../chianti11 --atom o --ion iii --level-num 6
```

List available ions:

```bash
chianti-raw ../chianti11 --list-ions
```

## FITS conversion

The CHIANTI-to-AtomNeb FITS converter is intentionally kept as a separate tool:

```text
chianti2atomneb.py
```

This keeps `chianti-raw` lightweight and NumPy-only. The converter writes FITS
files and requires Astropy.


## Building documentation

The Sphinx documentation uses the Read the Docs theme.

```bash
pip install -e ".[docs]"
cd docs/sphinx
make html
```

The HTML output is written to:

```text
docs/sphinx/_build/html/index.html
```
