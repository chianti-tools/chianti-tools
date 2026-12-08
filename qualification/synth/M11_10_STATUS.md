# M11.10 — v0.5.9 emissivity-weighted phase diagrams and kinematics

**ACCEPTED.** Real BHW workstation: 56/56 gates, 605 passed/8 skipped in 18.71 s. Reference map max L1 9.106e-15; independent source moments max error 4.511e-10 km/s; peak RSS 605.54 MiB. Workstation evidence archived in `evidence_m11_10/workstation/`. M11.9 accepted; original workstation archives and checksums retained. Native C++ source unchanged. No new atomic solves during shared-store diagnostic replay.

Local: 578 passed, 35 skipped, zero failures (12 new tests); six preexisting tarfile warnings. Expected workstation total 605 passed/8 skipped with native library and historical dependencies. Independent mixed-refinement HDF5 fixture and 32,768-cell artificial model each passed all 56 gates. Fixture accepted-map normalized L1 <= 3.108e-16; larger synthetic max raw source moment error 2.649e-12 km/s and max replay weight L1 1.706e-15. These are geometry and diagnostic validations, not real CIE line science. Evidence in `evidence_m11_10/local/`.

```bash
export PYTHONPATH="$PWD/src"
make -C src/chianti_tools/cpp synth OPENMP=1
STORE=../chianti-tools-v0.5.8/bhw_multiline_emission.h5
set -o pipefail
python qualification/synth/qualify_kinematics.py \
  --store "$STORE" \
  --reference-npz qualification/synth/evidence_m11_8/workstation/bhw_multiline_xz.npz \
  --axis y --fov-kpc 20 --bins 128 --phase-preset m11 \
  --replay-backend cpp --threads 8 \
  --npz-out bhw_phase_kinematics.npz --out kinematics_qualification.json \
  2>&1 | tee kinematics_qualification.log
python -m pytest -q -o addopts='' -o faulthandler_timeout=60 \
  2>&1 | tee pytest-v0.5.9.log
tar czf artifacts-v0.5.9.tar.gz kinematics_qualification.json \
  kinematics_qualification.log pytest-v0.5.9.log bhw_phase_kinematics.npz
```

Synthetic fixture reproduction (fresh directory):

```bash
python qualification/synth/make_kinematics_fixture.py synthetic_fixture
python qualification/synth/qualify_kinematics.py \
  --store synthetic_fixture/synthetic.h5 --reference-npz synthetic_fixture/synthetic_maps.npz \
  --axis y --fov-kpc 20 --bins 64 --radial-edges-pc 1000 4000 8000 10000 \
  --chunk-size 4096 --replay-chunk-size 5003 --replay-backend cpp --threads 4 \
  --npz-out synthetic_fixture/kinematics.npz --out synthetic_fixture/qualification.json
```

Scope: Cartesian projections, half-open native cell-center phases and shells, exact rectangular aperture overlap, infinite-velocity-window moments, nonrelativistic single-temperature CIE contributions, no new atomic or native solver. No unknown-power inference, no relativistic, PIE/NEI, oblique AMR or calibrated instrument claim. Independent raw checks and accepted NPZ map coarsening passed on the actual BHW workstation dataset. See user guide for plotting, BHW preset, memory and histogram conventions.
