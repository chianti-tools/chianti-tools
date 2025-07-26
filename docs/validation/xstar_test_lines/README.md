# XSTAR wavelength-validation line lists

This directory contains two small CSV line lists extracted from direct XSTAR
`xout_lines1.fits` outputs.  They are included for the optional
`examples/benchmark_xstar.py` wavelength/transition-identification benchmark.
The FITS files are intentionally not included in `chianti-tools`.

The XSTAR `XSTAR_LINES` table columns used here are:

```text
index, ion, lower_level, upper_level, wavelength,
emit_inward, emit_outward, depth_inward, depth_outward
```

The first validation goal is wavelength and transition identification. XSTAR
`emit_inward` and `emit_outward` are full model outputs, while `chianti-tools`
line emissivity coefficients are local atomic coefficients. Absolute emissivity
values are therefore not expected to agree without reproducing XSTAR's ion
fractions, geometry, column density, gas density, and radiative-transfer
assumptions.

## XSTAR run used for O VIII Ly-alpha

The O VIII Ly-alpha CSV was extracted from the `xstar_o_ne_xi3` output `xout_lines1.fits` for ion O VIII and wavelengths between 18.8 and 19.1 Angstrom. The XSTAR command was:

```bash
xstar \
  spectrum='pow' spectrum_file='spect.dat' spectun=0 \
  nsteps=10 niter=99 lwrite=1 lprint=1 lstep=0 npass=1 \
  lcpres=0 emult=0.5 taumax=5.0 xeemin=0.1 critf=1e-6 radexp=0.0 ncn2=9999 \
  modelname='xstar_o_ne_xi3' abundtbl='xdef' \
  trad=-1 cfrac=1.0 temperature=100 pressure=0.03 density=1e10 \
  rlrad38=1e6 column=1e20 rlogxi=3.0 vturbi=100 \
  habund=1 heabund=1 \
  liabund=0 beabund=0 babund=0 cabund=0 nabund=0 \
  oabund=1 fabund=0 neabund=1 naabund=0 mgabund=0 \
  alabund=0 siabund=0 pabund=0 sabund=0 clabund=0 arabund=0 \
  kabund=0 caabund=0 scabund=0 tiabund=0 vabund=0 crabund=0 \
  mnabund=0 feabund=0 coabund=0 niabund=0 cuabund=0 znabund=0
```

The CSV was produced with:

```bash
PYTHONPATH=src python -m xstar_atomic.xstar_outputs \
  xstar_o_ne_xi3/xout_lines1.fits \
  --ion "O VIII" \
  --wavelength-min 18.8 \
  --wavelength-max 19.1 \
  --out-csv xstar_o8_lya_lines.csv \
  --print-summary \
  --print-rows
```

## XSTAR run used for the O VII triplet

The O VII triplet CSV was extracted from the `xstar_o7_xi15` output `xout_lines1.fits` for ion O VII and wavelengths between 21.4 and 22.2 Angstrom. The XSTAR command was:

```bash
xstar \
  spectrum='pow' spectrum_file='spect.dat' spectun=0 \
  nsteps=10 niter=99 lwrite=1 lprint=1 lstep=0 npass=1 \
  lcpres=0 emult=0.5 taumax=5.0 xeemin=0.1 critf=1e-6 radexp=0.0 ncn2=9999 \
  modelname='xstar_o7_xi15' abundtbl='xdef' \
  trad=-1 cfrac=1.0 temperature=100 pressure=0.03 density=1e10 \
  rlrad38=1e6 column=1e20 rlogxi=1.5 vturbi=100 \
  habund=1 heabund=1 \
  liabund=0 beabund=0 babund=0 cabund=0 nabund=0 \
  oabund=1 fabund=0 neabund=0 naabund=0 mgabund=0 \
  alabund=0 siabund=0 pabund=0 sabund=0 clabund=0 arabund=0 \
  kabund=0 caabund=0 scabund=0 tiabund=0 vabund=0 crabund=0 \
  mnabund=0 feabund=0 coabund=0 niabund=0 cuabund=0 znabund=0
```

The CSV was produced with:

```bash
PYTHONPATH=src python -m xstar_atomic.xstar_outputs \
  xstar_o7_xi15/xout_lines1.fits \
  --ion "O VII" \
  --wavelength-min 21.4 \
  --wavelength-max 22.2 \
  --out-csv xstar_o7_triplet_lines.csv \
  --print-summary \
  --print-rows
```
