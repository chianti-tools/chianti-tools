# M12.9.3 — direct self-consistent Cartesian PIE (scoped candidate)

M12.9.2 workstation evidence (including the actual pinned CHIANTI Ly-alpha
transition) is accepted and preserved in frozen-references/v0.6.9-M12.9.2.
This additive stage uses existing qualified atomic kernels; no previous
atomic-physics or scientific qualification campaign is reopened.

## Coupled equations and discretization

For each leaf center x and point source at x0, trace the directed ray from x0
to x using M12.9.1 geometry. The number density of charge stage (Z,q)
is nH A(Z) f(Z,q). The group optical depth is the exact path integral for
that piecewise-constant state:

$$
\tau_g(\mathbf{x})=\sum_{i\in{\rm ray}}\Delta s_i
  \sum_{Z,q}n_{\mathrm{H},i}A_Z f_{i,Z,q}\sigma_{Z,q,g}.
$$

Column contraction is performed before the group contraction; no
cell-by-ion-by-group tensor or all-cell opacity cube is needed in each
iteration. With r=|x-x0| and isotropic incident photon and energy luminosities
Q_g and L_g, the direct scalar field is

$$
\Phi_g=\frac{Q_g e^{-\tau_g}}{4\pi r^2},\quad
F_g=\frac{L_g e^{-\tau_g}}{4\pi r^2}.
$$

These are energy-integrated group moments, not flux densities per eV. They
are integrated against the same accepted Verner cross sections at group
midpoints. PreparedBranchRadial reuses V95 subshell absorption, accepted
Auger charge branches and optional FS10 primary/mean-Auger secondary
feedback; the accepted missing-branch single-ionization approximation is
explicit. The existing CHXDAT CX provider can be selected with explicit
validity policies. In adjacent-only H the accepted native equilibrium
kernel is used; adjacent-only multi-element runs require opt-in. Prepared
ElectronRateTable determines the actual temperature support; no hidden
clipping, table extrapolation or thermal change is made.

Each outer iteration computes a fresh field from the old global state,
solves local coupled equilibrium, and damps the candidate fractions.
The final returned state must satisfy its own recomputed field, maximum
relative fraction update (floor 1e-14 for the diagnostic only), and
independent normalized reaction residual. Charge neutrality is imposed
by the accepted solver and the final electron density is derived from
the returned ion fractions. Vacuum has zero density and electrons; its
placeholder fractions are retained. Unsupported material fails closed.
A point source at a target center is rejected: define explicit inner
geometry. Nonconvergence raises, not a successful partial output.

## Distributed execution

Cyclic leaf ownership assigns one center ray and local equilibrium solve
to exactly one MPI rank. Rays and local spectral fields are rank-local;
packed fractions are exchanged once per iteration. Nonlinear secondary/CX
inner convergence is cell-local, so rank/batch composition cannot change
its stopping criterion. Geometry, packed populations, and final outputs
remain replicated. There is no distributed spatial tree or boundary
packet exchange yet. The memory cap estimates dominant output/state
arrays, not total RSS; the separate local segment cap bounds stored paths.
Checkpoint files store the next iterate, input identity, payload checksum
and iteration history, written atomically by rank zero. Rank count may
change on restart. The converged output is separate from the last checkpoint.
A collective error exchange handles Python-side validation/solver failures;
hard process death still needs MPI/job-manager handling.

Each directed ray closes independently in photon and energy moments. The
optional angular escape audit transports explicit solid-angle weights
summing to one and closes the angularly discretized total source luminosity.
**Center rays are not a globally photon-conservative volume deposition
scheme:** their overlapping sightlines cannot be summed as independent
physical beams. The angular audit does not certify volume-integrated
ionization/recombination or angular quadrature convergence. A globally
conservative volume coupling, nonreplicated spatial decomposition,
thermal roots, diffuse radiation, scattering and true production-scale
BHW evaluation require further integration. No source population or
hydrodynamic temperature is mutated.

## Usage and qualification

Use examples/m12_9_3_pie.py with the explicit geometry/state NPZ schema of
M12.9.2 and an accepted ElectronRateTable exported as NPZ with
atomic_numbers, temperature_K, collisional_cm3_s, rr_cm3_s, dr_cm3_s,
provenance (scalar string), and optionally total_recombination_cm3_s.
The example requires explicit acknowledgment of missing Auger single
ionization. It defaults to FS10, leaves CX opt-in and requires a new
output path. It is a resident-mesh pilot, not a BHW production CLI.

Build the existing radial ABI for the independent radial reference and
thread checks:

```bash
make -C src/chianti_tools/cpp -f Makefile.radial rt-radial OPENMP=1
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
LIB="$PWD/src/chianti_tools/cpp/libctrt.so"
python -u qualification/amr/qualify_m12_9_3.py --library "$LIB" \
    --chianti-root "$PWD/chianti" --out-dir m12_9_3-serial
mpiexec -n 2 python -u qualification/amr/qualify_m12_9_3.py --mpi \
    --library "$LIB" --reference m12_9_3-serial/result.npz --out-dir m12_9_3-mpi2
mpiexec -n 4 python -u qualification/amr/qualify_m12_9_3.py --mpi \
    --library "$LIB" --reference m12_9_3-serial/result.npz \
    --restart-from m12_9_3-serial/restart_seed.npz --out-dir m12_9_3-mpi4-restart
```

The local driver uses packaged legacy electron rates on H/He/O and
explicit historical missing-DR/CX-disabled approximations, real Verner,
Auger and FS10 data; actual CHIANTI electron-provider smoke is selected
by --chianti-root on the workstation. The test suite covers analytic
charge/thin/dark limits, AMR invariance, source geometry guards,
restart, nonlinear feedback, native thread and angular conservation
checks. Radial and frequency refinement gates reuse the previous
reference solver without reopening its scientific qualification.

The additional cross-owner shielding gate explicitly traces rays through
leaves owned by other MPI ranks (not just rank-local center chords):

```bash
mpiexec -n 4 python -u qualification/amr/qualify_m12_9_3_mpi_shielding.py \
    --library "$LIB" --out-dir m12_9_3-mpi-shielding
```
