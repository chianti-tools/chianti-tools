# M12.9.6: BlackHoleWeather and superwind application pilots

This integration candidate uses the accepted M12.9.1–5 geometry, direct
frequency-dependent transfer, fixed-temperature charge balance and observer
emission machinery. It is not a new atomic-data development campaign.
Existing v0.6.8 full-33-line maps and spectra remain frozen; this is a
different reduced calculation, not a replacement nor a parity claim.

## Shared physical scope

H, He and O, same gas temperature and density for CIE, optically thin PIE,
and self-consistent **direct** PIE. Uses legacy electron fits and the existing
Verner/subshell Auger backend (missing branches explicitly adjacent-single);
secondary and CX feedback are disabled for a matched branch-only comparison.
An external H/He/O electron table may be provided using the M12.9.3 NPZ schema.
The legacy pilot guard is 10^4–10^8 K; outside it, supply a table with physical
support or explicitly pass `--allow-legacy-outside` for an **unqualified**
legacy approximation evaluated at original T. There is no clipping, masking
of absorbing cells, or hidden zero-opacity replacement. Actual extreme
temperature conditioning may still fail; do not treat that as PASS.

For an isotropic point source each target has group flux
`F_g=L_g exp(-tau_g)/(4*pi*r^2)`, with charge-dependent bound-free opacity
and center-ray optical depth. BHW uses mass-weighted cell averages and
replicated MPI geometry with distributed target rays. Six axial angular
rays audit discrete escape, not an all-sky integral convergence claim.
The spherical superwind uses causal shell transport with the accepted radial
backend, preserving a contiguous inward-to-outward prefix and the full-sphere
geometry; an outer prefix face is not the full simulation escape surface.
Compared archived fractions are projected to H/He/O only.

Absorptive force is `sum_g kappa_g F_g/c` for the BHW target-center field,
and exact shell-integrated absorbed radial luminosity divided by volume and c
for superwind. The separate Thomson-band diagnostic is `ne sigma_T sum F_g/c`
within the M12.9.5 low-energy, cold-electron gate. It is not added to the PIE
opacity or claimed as total radiation force. The BHW +z representative
pencil additionally uses the existing direct beam first-interaction
absorption/Thomson force kernel at normalized incident flux. Unsupported
groups stay masked. No diffuse/scattered feedback, line driving, Compton,
hydro update or polarization is claimed.

Actual observer example uses the existing O III 5007 truncated CEL provider;
manufactured fixtures are explicitly labeled and not an atomic benchmark.
BHW uses one axial projection and archived nonuniform support semantics;
superwind uses annular Gauss quadrature in b², exact geometric path lengths,
piecewise-constant state and midpoint line-of-sight projected radial velocity.
The finite spectral window is not tail-renormalized. Power, support, intrinsic
and emergent products are saved independently; unsupported coefficients
and relativistic velocities remain identified rather than converted to zero.
The superwind annular PV is impact parameter versus velocity, not a slit PV.
No full 33-line emission or resonance-scattering map is claimed.

## Workstation

Run the focused qualifier from the package root:
```bash
python -u qualification/amr/qualify_m12_9_6.py --library "$LIB" \
  --out-dir m12_9_6-workstation --formats png pdf
```

Actual BHW, start 8³ on eight ranks:
```bash
mpiexec -n 8 python -u examples/m12_9_6_applications.py --application bhw \
  --snapshot "$SNAP" --chianti-root "$PWD/chianti" --library "$LIB" \
  --n 8 --groups 64 --mpi --out-dir m12_9_6-bhw8 --formats png pdf
```
For the actual BHW temperature range, use `--electron-table` when available;
`--allow-legacy-outside` explicitly denotes a nonqualified approximation.
Start with 8³ and increase resolution only after reviewing evidence.

Actual spherical superwind:
```bash
python -u examples/m12_9_6_applications.py --application superwind \
  --prim "$PRIM" --uov "$UOV" --input "$ATHINPUT" --abundance "$ABUND" \
  --sed "$STELLAR_SED" --chianti-root "$PWD/chianti" --library "$LIB" \
  --shells 32 --groups 64 --out-dir m12_9_6-superwind32 --formats png pdf
```
Use the archived paired benchmark configuration and fixed Starburst99
stellar source; unsupported configurations are rejected by the existing
reader. No substitution of the AGN template for the stellar source.

Products: REPORT.json, plasma_rt.npz, line.npz, ionization, continuum/force,
velocity profile and PV figures, and BHW moment maps in the requested
formats. The source group band can be changed explicitly. The default
13.6–13600 eV excludes nonionizing stellar photons; it is not a bolometric
force. Actual BHW and superwind raw snapshots were not available in the
development environment. Both application fixtures pass; actual application
review, resolution/angle convergence and scope acceptance remain pending.

## M12.9.6 actual BHW rate-policy correction

The original workstation fixture qualification passed all five focused tests;
the actual BHW8 snapshot stopped before charge balance because temperatures
fell outside the legacy pilot interval. No RT result was produced. For
actual applications, explicitly add `--extended-rates` to reuse the pinned
D5e6e/f private approximate rate data. The five saved regime codes in
`plasma_rt.npz` and counts in REPORT.json distinguish unchanged legacy
pilot (0), cold legacy evaluation (1), hot legacy DI/RR/HDR-only bridge
(2), D5e6e analytical rates (3) and above-limit endpoint rate coefficients (4).
The boundary at 1e9 K is the existing approximate model seam; above 1e10 K,
only rate coefficients use the model endpoint, not hydrodynamic temperatures
or populations. This new PIE coefficient bridge is an explicitly approximate
integration, not a qualified relativistic CIE/PIE model. LDR polynomials are
not evaluated in hot rows. The strict pilot and external table remain
available; the choices are mutually exclusive. Line emission and scattering
retain their own support masks. Seven focused local tests pass, including
mixed-temperature direct PIE and exact legacy-pilot parity. Actual snapshot
replay remains required.
