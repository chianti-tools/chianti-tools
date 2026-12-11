# M12.2 — SEDs and radiation sources (v0.6.1 candidate)

Local source integration qualification passed. The public API supports absolute
spectral luminosity, finite-band analytic source shapes, explicit normalization,
Starburst99 multi-age spectra, and conservative group integrals. The default
spectral interpolant is piecewise power law with a linear fallback for zero
endpoints. Integrals are exact for this interpolant, not an unknown spectrum.
The point-source thin-field adapter returns the existing M12.1 RadiationField
representation; no C++ ABI change, opacity, attenuation, PIE, thermal or transport
solver is introduced. Python prepares source inputs, not the production RT loops.

## Local evidence

- 26 focused tests, 660 full tests passed, 28 skipped, six historical tar warnings.
- Native C++/OpenMP and Fortran builds succeeded. 78 frozen M11 file hashes match.
- Real reference qualification: 17/17 gates; 12 spectra at 32, 128, 512 base
  groups, with H/He threshold insertion. Largest relative group-sum error
  8.88e-16 for photon or energy luminosity.
- Fixed Starburst99: 1221 samples, L=9.200655405108648e42 erg/s,
  Q(H)=1.1404896381917617e53 photons/s (stellar component).
- PG 1211+143: 41 samples, L=5.2376112749693326e45 erg/s,
  Q(H)=2.6030417564608714e55 photons/s (absolute supplied rest-frame SED).
  No assumption that this is the actual BHW source.
- Evolving Starburst99: 10 ages, 1221 samples each. Maximum absolute differences
  versus quanta1 in log10 units: L=0.00651, Q(H)=0.00988,
  Q(He I)=0.05785, Q(He II)=0.14324. These are diagnostics, not exact parity;
  published integration conventions are not fully established. Earlier trapezoid
  estimates differ from the new piecewise-power-law integrations.
- The real reference spectra and comparison outputs are private; redistribution
  permission has not been established. Legacy source-dependent PIE tables are
  not production atomic inputs. No new third-party atomic files are bundled.

## Workstation replay

```bash
export PYTHONPATH="$PWD/src"
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE
make -C src/chianti_tools/cpp all synth rt OPENMP=1
make -C src/chianti_tools/f90
python examples/rt_sed_example.py --sed /path/to/sed/pg1211_sed.dat --format log_nu_log_nuLnu
python -m pytest -q tests/test_m12_2_sed.py
python qualification/rt/qualify_m12_2.py --sed-dir /path/to/sed --out m12_2.json | tee m12_2.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 | tee pytest-v0.6.1.log
```

In the private package the reference directory is `qualification/private/sed_reference`.
Full cross-platform release and Sphinx/LaTeX rendering not yet verified. Modern
CHIANTI rate files, source-independent spectral kernels, Auger and charge exchange,
thermal balance and actual RT remain later milestones. The full-spectrum group
integrals are not a proof of cross-section-weighted or transport convergence.

## Relative spectrum normalization update

The 40-row PG 1211+143 frequency shape, interpreted as relative nu Fnu, gives Lbol=3.812501942515851e45 erg/s after explicit normalization to Lion=1.567e45 erg/s over 1–1000 Ryd. This is a shape normalization, not an independent XSTAR parity test. Focused suite in this update: 28 passed. Optional `--relative-spectrum /path/to/pg1211_spectrum.dat` adds a normalization gate.

## Accepted workstation evidence

Final normalization update: 28/28 focused tests, 18/18 gates, 692 passed in
18.82 s with Python 3.15.2. Relative PG 1211+143 source and checksum
verified; the maximum source-group conservation error was 1.11e-15.
Original private evidence preserved under `qualification/private/m12_2/workstation`.
