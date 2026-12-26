# M12.9.1 — local candidate qualification, not acceptance

Date: 2026-12-24. Candidate: v0.6.9.
Ancestor: chianti-tools-v0.6.8-bhw-full33-frozen-source.tar.gz,
SHA-256 1a77e8e5c9093a9624e53dfdee4acf7cb5c8e9294e79e7b8fdbf63b6927aa8a2.

* 41 focused unittest cases; 320 independent plane-breakpoint ray oracles.
* Uniform64 manufactured mesh: 262144 leaves, 32 analytic oblique rays.
  Maximum relative errors: volume 0, chord 2.22e-16, column 4.44e-16,
  optical depth 4.44e-16, intensity 3.89e-15; declared driver tolerance 2e-12.
* At most 608 leaves tested by any of those 32 rays (0.232% of mesh).
  This is a fixture-specific candidate count, not a production speedup.
* Actual tiny exported AthenaK VTK fixture: two cells, 12 cm^3,
  coverage 1, axis chords 2/2/3 cm; CLI smoke passed.
* Python 3.13.5, NumPy 2.2.4. The workstation's Python 3.15 has not been
  tested in this environment. No new native C++/OpenMP/MPI implementation.
* Native full BHW and actual Athena++/AthenaPK datasets were not available
  for this stage; no claim of production native-grid throughput.
* No earlier scientific or atomic qualification was repeated.

Run the focused driver (fresh output directory):
`PYTHONPATH=src CHIANTI_TOOLS_NO_PROMPT=1 python -u qualification/amr/qualify_m12_9_1.py --out-dir m12_9_1-workstation`.
After workstation review, M12.9.2 can proceed to fixed-state spectral
transfer; this stage is geometry and analytic fixtures only.
