# M12.3 — Native opacity and spectral rates (v0.6.2 candidate)

## Accepted baseline

The final v0.6.1 workstation evidence contains 692 passed in 18.82 s,
18/18 source gates, 28 focused tests, and all 78 M11 hashes. The normalized
40-point PG 1211+143 source has Lion=1.567e45 erg/s (1–1000 Ryd) and
Lbol=3.8125019425158515e45 erg/s. Its supplied SHA-256 matches the qualification
record. Evidence archived privately. No M11 science algorithm changes.

## Implementation and numerical qualification

- Standalone C++17 ABI 1 with additive spectral extension 1. Both shared
  OpenMP and serial static libraries built; older ABI and new native example
  pass. Existing wheel runtime defaults remain unchanged. Local source distribution
  boundary check passed (556 files).
- Read the existing 185 V96 and 1696 V95 fit rows, covering 465 bound stages
  from H through Zn. Bare ions zero; missing bound stages raise. Reject energies
  above 100 keV (Verner & Yakovlev 1995 published comparison range). No SED-
  specific rate products bundled. V96 below Emax, subshell sum at/above Emax;
  explicit subshell-only alternative. The Si IV factor ~84 jump is the 2p
  threshold at 146.6 eV: below the threshold both fits agree. Do not smooth it.
- Source-independent edge-aligned midpoint kernels, local absorption rates per
  ion and absorption coefficient; volumetric rates from supplied fractions.
  Primary photoelectron excess excludes Auger, secondaries, excitation losses,
  Compton and net thermal heating. Native batch and thread parity tests pass.
- 75,330 cross-section and primary kernel samples (465 stages, 81 energies,
  two models) match the previous scalar formulas to relative 1.38e-14.
- 512-cell, 112-stage, 432-group native contraction versus independent NumPy
  algebra max relative error 4.11e-15; exact 1/8-thread parity; vacuum/dark zero.
- Optional energy moment improves primary excess integration while retaining
  midpoint cross sections. Photon-only behavior unchanged. With energy moment,
  use sigma times the group energy above its lower edge, plus lower-edge
  threshold-weighted kernel. Input moment consistency checked in Python/C++.
- Real spectral qualifier 20/20 gates. Five spectra: fixed, absolute PG1211,
  normalized relative PG1211, Starburst99 ages 5 and 10 Myr. Reference
  Gauss-Legendre in log energy (24 and 48 nodes per atomic/SED interval).
  Explicit 1 eV–100 keV band. Maximum errors over all 112 packed stages:
  at 512 base groups (816 actual), absorption 0.467%, primary moment 0.249%;
  at 2048 base plus union SED nodes (3134 actual), absorption 0.0875%,
  primary moment 0.0161%. First midpoint-only run did not pass all heat gates
  (worst 5.33% on resolved grid); evidence preserved. No tolerance relaxation.
  Coarse grids are not universal accuracy guarantees. BHW memory and attenuated
  spectral convergence are later milestones. 100 keV cap excludes 1.20e44
  erg/s of absolute AGN SED and 8.73e43 erg/s of normalized relative SED.
- CHIANTI cleanup previously retained only CEL extensions; now preserves DI,
  EA, RR, DR, total/level rate files and ip directory. Original M11 checksum
  manifest unchanged; 77 files identical and exact io.py maintenance digest
  explicitly recorded, AST identical outside clean_chianti_folder. Restore
  dry-run/apply checks same VERSION and conflicts, tested on a fixture. No real
  full database available; modern rate evaluation remains outstanding. The
  optional ChiantiPy diagnostic is not locally executed against actual data.
  Missing rate coefficients must not be interpreted as physical zeros.

## Local regression

688 passed, 28 skipped, 6 historical tarfile warnings in 31.74 s. All 87
focused M12.1–M12.3 tests passed (24 new M12.3 cases). The native shared
OpenMP and serial static builds and both standalone C++ examples passed.

## Replay

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
make -C src/chianti_tools/cpp all synth rt OPENMP=1
make -C src/chianti_tools/f90
SED=qualification/private/sed_reference
python examples/rt_spectral_example.py --sed "$SED/pg1211_spectrum.dat" \
    --relative-shape --format nu_nuFnu --ionizing-luminosity 1.567e45 --threads 8
python -m pytest -q tests/test_m12_3_spectral.py
python qualification/rt/qualify_m12_3.py --sed-dir "$SED" --chianti-root ./chianti \
    --threads 8 --out m12_3.json | tee m12_3.log
python qualification/rt/restore_chianti_rates.py --chianti-root ./chianti \
    --out chianti_rate_inventory.json
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 | tee pytest-v0.6.2.log
```

If the rate files are missing, extract a full CHIANTI 11.0.2 database separately
and use `restore_chianti_rates.py --source-root /path/to/full/dbase` first as
plan, then add `--apply`. Do not use a newer VERSION to populate the frozen
11.0.2 database. On an environment with ChiantiPy and a full uncleaned database,
run `compare_chianti_rates.py --chianti-root /path/to/full/dbase --out chianti_rate_comparison.json`.
Actual CHIANTI rate data, redistribution review for further datasets, equilibrium,
Auger, charge exchange, secondary ionization, thermal balance and transfer are
still not qualified. Cross-platform wheel and complete Sphinx/LaTeX rendering
are not prerequisites for this candidate source validation, and no new public
binary release is asserted.


### CHIANTI Zenodo download migration

CHIANTI downloads now use version-specific Zenodo records (concept DOI [10.5281/zenodo.25104155](https://doi.org/10.5281/zenodo.25104155)). The `latest` alias queries Zenodo concept record 25104155 dynamically; explicit versions and major aliases remain pinned. The default is qualified CHIANTI `11.0.2`; request `latest` explicitly to discover newer, unqualified releases. Archive size and checksum are verified against the REST API before extraction. The complete database is preserved by default (`clean=False`); `clean=True` explicitly opts into reduction. Older version aliases such as `10.1` and `6.01` remain supported.

### Workstation evidence and default-policy follow-up

The supplied workstation evidence confirms 24 focused tests, 20/20 spectral gates, and a live, checksum-verified Zenodo 11.0.2 installation without cleanup. Inventory: 465 direct-ionization files, 465 RR files, 435 DR parameter files, and 215 each of easplups/easplom. The supplied terminal transcript reports ChiantiPy 0.16.1 evaluation of 102 ionization and 102 RR transitions, and 92 DR transitions (10 bare-ion cases reported not applicable). The detailed comparison JSON was not included; this is diagnostic coverage, not independent rate-value qualification. The prior full regression was 746 passed / 6 failed: the legacy abundance fixtures supplied mock archives but real remote checksums. The maintenance update supplies matching offline metadata, preserving integrity enforcement. Targeted downloader/cleanup tests now pass 49/49 locally; full updated workstation regression remains pending.

### Final workstation acceptance

Accepted final workstation evidence: 754 passed in 19.43 s, 49 downloader tests and 20 spectral gates. Full CHIANTI 11.0.2 data inventory and 296 evaluated DI+EA/RR/DR transitions preserved privately for M12.4. Complete database remains default, no cleaning, explicit latest opt-in. Raw independent rate parity remains M12.4 work.
