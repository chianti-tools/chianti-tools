# M10.6 — v0.4.5 accepted: Advanced long-slit and IFU observations

Base: accepted v0.4.4. All accepted scientific production modules unchanged
except version and public exports; new implementation in synth/geometry.py.

## Scope and conventions
- ViewingGeometry inclination from +z, azimuth from +x toward +y, roll
  about LOS; rows of basis are sky u, v and LOS. Positive recession is
  velocity dot LOS for observer on negative side, with explicit sign.
- view_ppv uses projected cell-center binning on uniform physical sky
  pixels, not exact voxel-footprint integration or ray tracing. Luminosity
  is conserved if sky/velocity windows cover source; cropped losses
  separately reported. Sampling artifacts can appear in fine sky grids
  or velocity moment maps; assess convergence. No AMR.
- slit_pv uses exact polygon intersection of sky pixels and each finite
  rotated rectangular slit bin, assuming uniform pixel intensity.
  PA from vertical toward horizontal; two-dimensional offset and length.
- channel_map integrates velocity intervals (fractional overlap assumes
  uniform spectral density within bin). Moment 0 luminosity per pixel,
  moment 1 mean and moment 2 dispersion in km/s using bin centers.
  Zero/low-luminosity pixels have NaN kinematics.
- Existing M10.5 thermal and instrumental spectral physics is mirrored
  for the oblique path; old axis-aligned PPV and slit functions unchanged.
- No PSF, angular WCS, exact volume projection or FITS exports.

## Local qualification
47/47 synthesis tests passed, including ten new geometry tests. Analytical
checks include orthonormal/right-handed orientation, zero-angle parity,
oblique Gaussian profile, clipped windows, moments and fractional channels,
aligned slit parity and exact polygon bisection.
Actual supplied 128^3 AthenaK snapshot with synthetic emissivity
rho^2*1e12 for 1.5e4<T<2e6 K (zero elsewhere) passed three views:
(0,0,0), (45,30,0), (70,135,25) degrees. Maximum independent histogram
L1=0; relative luminosity error 1.17e-16; aligned slit error 1.14e-17;
full rotated slit recovery error 3.37e-16. See local_geometry_results.json.
This is geometry validation, not CHIANTI line calculations.
The six-panel plotting/NPZ path was smoke-tested with synthetic emissivity.
Markdown and LaTeX source updated; LaTeX PDF compile remains unverified.

## Workstation gate
Nine real line/snapshot cases and 27 views, independent coordinate rotation
and histogram, zero-angle parity with M10.5, channel partition and moment
checks, finite aligned slit parity and full-aperture rotated recovery.
Relative tolerance 1e-12. Finite rotated slit cannot exceed total
luminosity. Oblique Gaussian integration separately tested analytically.
Expected 400 passed, 8 skipped, 0 failed on workstation.

Run from source root without installation:
```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_geometry.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --maps-dir geometry_products --out geometry_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v 2>&1 | tee pytest-v0.4.5.log
```
The compact outputs include moment maps, channel maps, and rotated slit
PV and profiles. examples/synth_view.py can export the full PPV.

## Workstation acceptance — 2026-12-10

CHIANTI 11.0.2: all 27 views passed. Full regression 400 passed, 8
skipped, 0 failed (7.56 s). Maximum PPV L1 0; luminosity relative error
3.56e-16; aligned slit L1 4.40e-17; full rotated slit L1 3.57e-16.
Independent stored-array audit 3.56e-16. The supplied 200x175x215
[O III] cube and its stored moments/channel/slit agree independently.
Full-field luminosity 7.936811863734192e37 erg/s; slit luminosity
6.487427793839997e36 erg/s (8.17%). Full field peaks near zero; slit
has peaks at +/-45 km/s, central/peak 0.5741. A plot-only update
distinguishes aperture profiles and adds shared-scale channel mosaics.
Twelve 20 km/s slices from -120 to +120 km/s were checked against
direct sums. Source science unchanged. LaTeX PDF build unverified.
All evidence retained and checksummed. M10.6 accepted.
