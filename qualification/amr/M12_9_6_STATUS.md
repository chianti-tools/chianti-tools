# M12.9.6 — reduced application local PASS, workstation and actual snapshots pending

M12.9.5 accepted and frozen. Local application fixtures: 5 focused tests,
both geometries pass. BHW mass/volume remap, direct PIE and representative
beam force closure; superwind fixed-T causal transport and spherical
observer quadrature. The actual snapshot reader pathways and actual
CHIANTI O III call are integrated but not exercised with raw data locally.
No claim of production full-33-line results or complete extended atomic
coverage. See docs/sphinx/amr_applications_m12_9_6.md for run commands,
physics/support limits and required review. No accepted scientific campaign
was repeated.

Local manufactured BHW two-rank MPI execution passed; all serial versus
two-rank plasma_rt.npz and line.npz arrays identical (including masks).
This is a reduced fixture, not a production-scale MPI benchmark.

Workstation original fixtures: five focused tests PASS, four source and
23 artifact hashes verified; actual BHW8 failed at legacy temperature
guard. New explicit approximate `--extended-rates` bridge reuses pinned
D5e6e/f H/He/O rates, retains exact hydro T, and records per-cell regime
codes. Seven focused local tests PASS including mixed-temperature direct
PIE. Workstation actual replay still pending; not an accepted relativistic
atomic model.
