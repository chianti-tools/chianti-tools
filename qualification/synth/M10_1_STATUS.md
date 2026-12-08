# M10.1 reader integration — v0.4.0 ACCEPTED (uniform Cartesian grids)

Accepted December 10, 2026 (user local date). Base: user-supplied chianti-tools-v0.3.137.tar.gz. Conda staged-recipe #36087 CI passed as reported by user; maintainer merge and distribution are pending. No conda recipe changes or publication claims.

## Acceptance evidence

User workstation: Linux, Python 3.15.2, pytest 9.2.0, CHIANTI 11.0.2.
All three real snapshots passed the public reader global qualification and independent raw-file cell alignment. Each has 128^3 cells, time 0.1 Myr, volume 125000 pc^3. Every coordinate maps uniquely to the same raw cell. Cell widths, density, pressure, temperature, and all three velocity fields passed.

| Reader | Cells | Maximum normalized absolute error |
|---|---:|---:|
| Athena++ ATHDF | 2097152 | 5.135385513925225e-16 |
| AthenaK VTK | 2097152 | 5.135164349777786e-16 |
| AthenaPK PHDF | 2097152 | 5.13516430487935e-16 |

Metric: maximum absolute field difference / maximum absolute reference field. Not a pointwise relative error. Total matched cells: 6291456. Real-data reports are in evidence/reader_qualification.json and evidence/field_alignment.json. Original independent local reference values are in local_reader_results.json. Regression after four test-only fixes: 357 passed, 8 skipped, 0 failed, 6.92 s (evidence/pytest-v0.4.0.log). Skipped tests are not claimed as qualified. No changes to existing atomic physics or native solvers.

## Scope and limitations

Qualified: supplied uniform Cartesian ATHDF, VTK, PHDF, explicit pc/Myr/solar-mass unit convention and constant mu=0.61. Nonuniform AMR, other geometries/output variants and full native backend/platform requalification are not covered. yt composition warnings are not used to derive the reader temperature; plasma composition and CIE density conversion are M10.2. No CIE emissivity model, projection or PPV implementation yet.

## Reproduce without package installation

From the source root on a host with existing numpy, yt, h5py and pytest:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_readers.py \
  --athenapp /path/to/superwind.out1.00020.athdf \
  --athenak /path/to/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk /path/to/parthenon.vars.final.phdf
PYTHONPATH="$PWD/src" python qualification/synth/qualify_field_alignment.py \
  --athenapp /path/to/superwind.out1.00020.athdf \
  --athenak /path/to/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk /path/to/parthenon.vars.final.phdf
PYTHONPATH="$PWD/src" python -m pytest -v
```

M10.1 accepted for uniform Cartesian grids. M10.2 is the physical plasma state and composition milestone.
