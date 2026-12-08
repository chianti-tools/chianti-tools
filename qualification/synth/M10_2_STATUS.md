# M10.2 — v0.4.1 ACCEPTED: physical plasma state and composition

Base: accepted v0.4.0 M10.1. No reader or existing CIE/atomic/native solver implementation changes.

## Physics and conventions

Number abundances A_Z = n_Z/n_H, H=1. Unlisted elements contribute zero.
Conventional atomic weights for H–Zn are normalized to H (1.008), then scaled
by the same m_H = 1.6735575e-24 g as the readers. This is an ordinary
atomic-mass approximation; isotope-specific masses and binding mass differences
are ignored.

- Mass per H = m_H sum_Z A_Z (weight_Z/weight_H).
- n_H = rho / mass_per_H, n_nuclei = n_H sum_Z A_Z.
- CIE electron/H = sum_Z A_Z sum_q q f_Z,q(T), n_e = n_H * electron/H.
- mu_model = (mass_per_H/m_H) / (sum_Z A_Z + electron/H).
- Ion density n_Z,q = n_H A_Z f_Z,q.
- T = the input hydrodynamic temperature; no implicit thermal iteration or
  recalculation using the post-processing mu_model is performed.
- EOS pressure ratio = (n_nuclei+n_e) k_B T / P_hydro. A departure from one
  exposes the difference between hydro assumptions and the chosen plasma model.

Fixed mode accepts an explicit electron/H ratio within the physical bounds.
Fully ionized mode uses the maximum charge of each included element. Neither
mode invents ion fractions. CIE mode reads the existing CHIANTI ion-equilibrium
table; at each native temperature, populations must sum to unity within 0.005.
Small tabulation rounding is normalized, and absent stages may be zero only
if remaining populations meet the sum gate. Larger deficits fail explicitly.
Linear interpolation in log10(T) of normalized fractions preserves charge
conservation. Default extrapolation policy is to raise; explicit clipping is
counted. This post-processing uses low-density CIE equilibrium, not NEI or PIE.
It does not model molecules, dust, or separate electron/ion temperatures.

No implicit abundance set is selected. CHIANTI .abund files use log10 abundances
with H=12, and are converted to linear number ratios. The qualification default
is an illustrative H/He/O mixture, not a complete solar abundance set.

## Evidence and acceptance

Accepted December 10, 2026 (user local date) for the supplied uniform Cartesian
snapshots with explicit H/He/O qualification composition and CHIANTI 11.0.2.
Workstation: Linux, Python 3.15.2, pytest 9.2.0.

| Reader | Cells | Charge reference samples | Max absolute electron/H error | Clipped cells |
|---|---:|---:|---:|---:|
| Athena++ | 2097152 | 4097 | 4.440892098500626e-16 | 0 |
| AthenaK | 2097152 | 4097 | 6.661338147750939e-16 | 0 |
| AthenaPK | 2097152 | 4097 | 6.661338147750939e-16 | 0 |

Mass reconstruction, fixed fully ionized limit, sampled charge neutrality,
mean molecular weight and EOS identity all passed. Simulation temperature
preserved. Regression: 366 passed, 8 skipped, 0 failed, 7.35 s. No skipped case
is claimed qualified. M10.1 source and evidence remain unchanged. Real CHIANTI
qualification covers the explicit H/He/O mixture (H=1, He=0.1, O=4.9e-4);
general CHIANTI abundance file ingestion is fixture-tested, not qualified for
every possible mixture or database. Nonuniform AMR, other geometries,
native backend/platform requalification and emissivity are not covered.

Raw evidence is archived in evidence_m10_2/ and its SHA-256 inventory.
The initial local actual AthenaK check with a synthetic ion-equilibrium
table is superseded by the real CHIANTI qualification above.

Run without installation:

```bash
PYTHONPATH="$PWD/src" python qualification/synth/qualify_plasma_state.py \
  --athenapp /path/to/superwind.out1.00020.athdf \
  --athenak /path/to/superwind_cart3d.hydro_w.00020.vtk \
  --athenapk /path/to/parthenon.vars.final.phdf \
  --out plasma_qualification.json
PYTHONPATH="$PWD/src" python -m pytest -v
```

Optionally specify --abund-file /path/to/selected.abund and --root or --ioneq.
The result reports the abundance mixture and table path. A complete abundance
file is recommended for physical analysis, not required for the test mixture.
Emission, projections and PV/PPV are explicitly outside M10.2.
