# M10.4 — v0.4.3 accepted: emission maps and luminosities

Base: accepted v0.4.2 M10.3. No changes to accepted reader, plasma-state,
emission or atomic solver implementations. M10.4 adds projection.py.

## Science and geometry

All-solid-angle emissivity epsilon (erg cm^-3 s^-1) is integrated using
L = sum(epsilon_i * dV_i), erg s^-1. Each projected pixel sums the intrinsic
luminosities of all cells in its sightline. Dividing by pixel area gives
column emissivity, erg cm^-2 s^-1; dividing that quantity by 4*pi produces
isotropic intensity, erg cm^-2 s^-1 sr^-1. Per-square-arcsecond brightness
divides by (180*3600/pi)^2. The optional total flux is L/(4*pi*D^2) for
unobscured isotropic emission in the Euclidean far-field approximation.

Maps use a complete uniform Cartesian lattice, with unequal axis spacings
permitted. Cell order is irrelevant; indices are reconstructed from physical
positions and widths. Duplicate/missing/off-lattice cells and nonuniform
widths are rejected, and width-derived volumes are checked. No AMR
projection or rotation is claimed. Output maps use (vertical,horizontal)
array order, increasing physical edges, and LOS x->(y,z), y->(x,z),
z->(x,y), where each pair is (horizontal,vertical). No angular WCS,
attenuation, PSF, thermal broadening or velocity binning.

## Local evidence

29/29 synthesis tests pass, including eight new tests for analytical
constant emissivity, anisotropic/noncubic shuffled gridding, orientation,
surface brightness/flux, single-cell zero, invalid geometry and data.
The actual 128^3 AthenaK geometry and synthetic emissivity field passed
all three axes against independently sorted cubes:
maximum luminosity relative error 3.10e-16, maximum normalized pixel
L1 1.91e-15. These are geometry tests, not CHIANTI line luminosity values.
Full real CHIANTI and yt/h5py regression has passed on the workstation (see acceptance below).

Documentation: Markdown and Sphinx Markdown are identical; LaTeX section
12 covers M10.1–M10.4 and date updated to v0.4.3. Sphinx API reference generated
and the existing docs checks pass. Local LaTeX build was attempted but
the execution environment lacks pdflatex.fmt; full PDF compilation remains
unverified.

## Acceptance gate

All three selected lines ([O III] 5008.24 vacuum with 5 levels, O VI 1031.93
with 5 levels, O VII 21.602 with 10 levels) in all three real snapshots must
pass independent coordinate sorting and direct depth summation along each
of the three axes (27 maps). Compare every pixel, integrated luminosity,
physical edges and surface-brightness normalization at rtol=1e-12, not
a looser 1% interpolation gate. This validates projection of the accepted
cell emission, not independent absolute atomic physics or level convergence.
Regression expected 382 passed, 8 skipped on the previous environment.
No claims for skipped tests.

Run from the source root without installation:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_projection.py \
  --athenapp /path/to/superwind.out1.00020.athdf \
  --athenak /path/to/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk /path/to/parthenon.vars.final.phdf \
  --maps-dir projection_maps \
  --out projection_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v
```

Optional NumPy NPZ map outputs include all three physical arrays, axes and
coordinates. Use --root, --ioneq, --abund-file if desired. FITS export is
deferred; the example examples/synth_emission_map.py optionally creates a PNG.

## Workstation acceptance — 2026-12-10

**ACCEPTED.** CHIANTI 11.0.2; all nine line/snapshot cases and all 27
axis projections passed. Full regression: 382 passed, 8 skipped, 0 failed
(7.50 s). Independent NPZ audit checked all 27 maps for finite nonnegative
values, shape, LOS metadata, pixel areas, intensity conversion, and
consistency with the reported peak and total luminosity. Maximum luminosity
relative error: 1.23e-16; maximum pixel normalized L1 for the independent
stored-array consistency check: 1.92e-16.

Intrinsic luminosity (erg s^-1):

| Line (vacuum Angstrom) | Athena++ | AthenaK | AthenaPK |
|---|---:|---:|---:|
| [O III] 5008.24 | 7.93681186e37 | 7.95080372e37 | 7.95080374e37 |
| O VI 1031.93 | 9.84461358e36 | 9.85715856e36 | 9.85715857e36 |
| O VII 21.602 | 3.75990366e34 | 3.75764270e34 | 3.75764280e34 |

Cross-simulation map differences are descriptive, not acceptance gates:
the maximum axis-wise normalized L1 for Athena++ versus AthenaK was
0.00632645, 0.0414270, and 0.00862299, respectively. For AthenaK versus
AthenaPK it was 2.77456e-8, 7.56492e-8, and 4.17246e-8. The snapshots
are not identical; projection acceptance compares each snapshot to its own
direct reference. Full evidence is retained in evidence_m10_4 and indexed
by M10_4_EVIDENCE_SHA256.txt. No production source changed at acceptance.
