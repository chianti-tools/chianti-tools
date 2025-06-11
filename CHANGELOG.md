# CHANGELOG

## v0.1.0 — 2025-06-10

Initial public package layout for `chianti-raw`.

### Added

- Python package with import name `chianti_raw`.
- Direct readers for:
  - `.elvlc` energy levels
  - `.wgfa` transition probabilities
  - `.scups` original CHIANTI 8/9/10/11 effective collision strengths
  - `.splups` CHIANTI 6/7 and Cloudy-converted CHIANTI 9-style collision strengths
- Support for CHIANTI 6, 7, 8, original 9, Cloudy-converted 9-style, 10, and 11 O III-style file layouts.
- AtomNeb-compatible collision table mode through `read_omij(..., atomneb_compatible=True)` and `read_omij_atomneb()`.
- CLI command: `chianti-raw`.
- Sphinx documentation skeleton.
- Markdown and LaTeX user guides.
- Pytest test suite with minimal synthetic CHIANTI-style data.
- Examples folder.
- `MANIFEST.in` for source distributions.

### Notes

`chianti2atomneb.py` is intentionally kept separate from the package because it
requires Astropy, while `chianti-raw` itself is NumPy-only.
