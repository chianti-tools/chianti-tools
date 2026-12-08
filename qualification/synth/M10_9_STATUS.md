# M10.9 — v0.4.8 spatial region selection (accepted)

Base: accepted v0.4.7 (M10.8). User's subsequent clean Anaconda
Python 3.14.6 regression: 425 passed, 8 skipped in 10.61 s.

## Implementation

- Boxes, spheres, shells, finite cylinders, radially truncated cones
  and bicones, slabs; intersection, union, difference and complement.
- Center selection or fractional volume weights. Exact overlap of a
  box or box-only Boolean expression; deterministic midpoint integration
  with conservative interior/exterior shortcuts for other expressions.
- Keep positions, widths, volumes, hydro state and intrinsic CIE
  emissivity on the complete parent lattice. Selected luminosity is
  epsilon times cell volume times region weight, applied once. Reuse
  intrinsic line arrays across independent selections with selection.apply.
- Axis-aligned and oblique cubes, maps, PV, moments, instrumental
  response inherit weighted luminosity. Selected intrinsic emissivity
  FITS includes REGWEIGHT and EFFEMIS in addition to original SCI.
- Physical filtering is M10.10. Full region-aware conservation and FITS
  scientific validation across all MHD formats is M10.11.

## Local qualification

Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1, Astropy 8.0.3,
yt 4.4.4. Full regression: 436 passed, 8 skipped, 0 failed in 9.31 s
(444 collected; one unrelated pytest plugin deprecation warning). Eleven new tests include all shape membership, exact
Boolean box overlap, curved midpoint reference, analytic volumes,
permuted cells, empty region, invalid inputs, original atomic fixture,
map and PPV flux, broadened oblique partition, instrumental response
and selected FITS. See local_pytest_v0.4.8.log.

The actual three supplied 128^3 superwind snapshots were read locally
and checked against independent analytic region volumes and center
membership. All 27 geometry cases (9 per reader) passed at four
subdivisions per axis. Maximum absolute relative volume error
0.00390625 (slab); sphere ~0.00007761, shell ~0.00009195,
cylinder ~0.000891, cone/bicone ~0.00020414. The box relative
error is below 1e-10. Shell/complement cellwise sums equal one
within 1e-14 absolute tolerance. See local_region_results.json
and region_geometry.png (actual Athena++ weights, not emissivity).

The full CHIANTI 11.0.2 atomic data are not available locally;
the real line/map/PPV check was not executed here. Local analytical
and independent small atomic-data fixture checks passed. Workstation line qualification and full regression are recorded below.

## Workstation qualification

From source without installing chianti-tools:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_regions.py \
  --athenapp ../athena/athenapp/superwind.out1.00020.athdf \
  --athenak ../athena/athenak/vtk/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk ../athena/athenapk/parthenon.vars.final.phdf \
  --out region_qualification.json 2>&1 | tee region_qualification.log

PYTHONPATH="$PWD/src" python -m pytest -v \
  -o faulthandler_timeout=60 2>&1 | tee pytest-v0.4.8.log
```

Acceptance: all three statuses PASS (including line, not geometry-only),
box volume relative error <= 1e-10, other tested shape volume error
<= 0.015, independent center mask match away from roundoff boundaries,
complement weights within 1e-14, O III intrinsic and selected luminosity
and map/PPV conservation relative error <= 1e-12.
The selected O III line is computed once for the full lattice, then
weighted over the shell and complement. Optional plot:

```bash
MPLBACKEND=Agg PYTHONPATH="$PWD/src" python examples/synth_regions.py \
  ../athena/athenapp/superwind.out1.00020.athdf \
  --region shell --inner-radius 10 --radius 15 --method fractional \
  --subdivisions 4 --thermal --fits --out OIII_shell
```

A geometry-only demonstration (no atomic data required):
```bash
MPLBACKEND=Agg PYTHONPATH="$PWD/src" python examples/synth_region_geometry.py \
  ../athena/athenapp/superwind.out1.00020.athdf --out region_geometry.png
```

Return region_qualification.json, region_qualification.log and
pytest-v0.4.8.log. The OIII_shell.png and optional geometry figure
are useful for visual inspection; large FITS and NPZ need not be uploaded.

## Limitations

Selection is not a crop or AMR remapper. The CIE interpolation grid
uses all parent cells, so intrinsic emissivity does not differ
between the full and selected model. Computation is not restricted
to active regions at this milestone. Curved/mixed boundary weights
are numerical and require convergence checks; thin structures
may be missed at low subdivision. Exact box-only expressions
can differ from box membership sampled within a mixed expression.
Oblique deposition remains cell-center based. Derived observation
FITS records selected luminosity but does not encode the full
Boolean geometry; retain the original selection/NPZ.


## Workstation acceptance — 2026-12-11

**ACCEPTED.** CHIANTI 11.0.2; Linux x86-64, Python 3.14.6 and
pytest 9.2.0. All 27 geometry cases and all three real [O III]
5008.24 A line checks passed (geometry_only=false). Maximum box
relative volume error 1.7431e-14; maximum sampled volume error
0.00390625000010 (slab), below the 0.015 gate. Center membership,
cellwise complement and independent projection assertions passed.
Maximum luminosity partition relative error 1.1103e-16 and PPV
relative error 2.2205e-16 from the returned JSON. Full regression:
436 passed, 8 skipped, 0 failed in 14.69 s.

The independent post-run audit of the Athena++ 10--15 pc shell
demonstration verified all 12 FITS HDU checksums and data sums,
exact NPZ/FITS weights after mapping to Cartesian indices,
EFFEMIS=SCI*REGWEIGHT, map and spectral-profile consistency,
and the selected cube's WCS round trip. Volume is 9947.799146 pc3
(analytic 9948.376736 pc3; relative error 5.8059e-5).
The full luminosity is 7.936811863734193e37 erg/s; the selected
luminosity is 7.936781289144906e37 erg/s, or 99.9996148% of full.
The PPV sum agrees within 4.4409e-16 relative error.
This example uses a different shell than the qualification script
(7.5--12.5 pc), which retains about 45.8% of luminosity.

Diagnostic note: strict 0 < w < 1 partial-cell counts can include
interior cells whose exact box-overlap weights differ from unity
by floating-point roundoff. Reconstructing the box weights from
the uploaded positions reproduces the reported 102592 strict
partial cells; excluding weights within 1e-12 of zero or unity
gives 13256 genuine boundary partial cells. Volume accuracy and
conservation pass independently. This is a diagnostic counting
limitation, not a failure of the selection or flux gates. A
tolerance-aware count can be addressed during M10.11.

The plot, NPZ, FITS files, workstation logs, JSON and independent
artifact audit are retained in evidence_m10_9. No production
source changes were made at acceptance. The new baseline is v0.4.8.
