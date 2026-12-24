# M12.9.2: direct fixed-state spectral absorption

Local candidate (v0.6.9), following scoped M12.9.1 workstation acceptance.
The original v0.6.8 scientific references and M12.9.1 geometry kernels are
unchanged. No ionization, thermal, emission or scattering solve occurs.

## Bound-free opacity

Use the accepted Verner 1995/1996 data through PreparedIonicOpacity; their
exact SHA-256 identities are required. The energy grid inserts all relevant
thresholds and hybrid switches before grouping the source (up to 100 keV).
For each intersected cell the packed supplied ionic population provides
the number density n(Z,q) = nH A(Z) f(Z,q). The opacity is the sum of
n(Z,q) times its accepted ground-state cross section at the geometric
group midpoint. The source photon and energy moments are independently
integrated from the SED, not inferred from midpoint photon energy.
Both are attenuated by exp(-kappa ds). Absorbed moments use -expm1(-tau)
for numerical stability. Spectral relaxation and spectral hardening emerge
between groups, but intragroup spectral redistribution is not solved.
Only intersected rows are contracted; the mesh and ionic state are
resident in memory. The direct source-to-target helper applies isotropic
geometric dilution at the target. Beam fractions are explicit solid-angle
fractions; a single ray's isotropic-equivalent luminosity is not a global
multi-ray luminosity. Continuum opacities are evaluated in the static frame.

## Optional bound-bound absorption

The DopplerLine API uses explicitly supplied lower and upper level densities,
statistical weights, oscillator strength, vacuum wavelength and velocity
width b (Gaussian 1/e width). Net density is n_l - (g_l/g_u)n_u; inversions
are rejected. The integrated cross section is pi e^2 f/(m_e c), with a
unit-integral Gaussian in frequency. The lab center is shifted by
E0 (1+v_parallel/c) in the propagation direction. The nonrelativistic
approximation requires speed and b <= 0.01c. Refine the actual ray's group
edges before preparing the BF table and binning the SED. The core
resolution guard rejects underresolved profiles. The equivalent width is
the energy integral of 1-exp(-tau_line), relative to the continuum
(including overlapping lines), in eV. Test convergence for each strong
line. No damping wings, line scattering, stimulated emission inversion,
or relativistic line transport. The pin-checked CHIANTI loader accepts
positive vacuum wavelengths below 2000 Angstrom and requires exact
previously recorded elvlc and wgfa identity. Supplied level densities
are never automatically inferred. Actual CHIANTI file smoke is optional
in the driver and was not run locally; Gaussian line fixtures passed.

## Support and qualification

Unknown material is not vacuum: unsupported rows yield unavailable
emergent spectra and a missing path-length ledger; known partial optical
depth remains accessible. Fixed PlasmaState must have normalized complete
charge chains for its declared elements, with a separate boolean support
mask; no temperature coverage cut is applied to supplied populations.
No missing population is inferred. Use the NPZ example CLI for one
bound-free ray; the API also accepts adaptive mesh and line inputs.
No full BHW native snapshot, MPI/OpenMP scaling, or new scientific
campaign was run.

From the package root:
```bash
export PYTHONPATH="$PWD/src" CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
make -C src/chianti_tools/cpp rt OPENMP=1
python -u qualification/amr/qualify_m12_9_2.py \
    --library "$PWD/src/chianti_tools/cpp/libctrt.so" \
    --out-dir m12_9_2-workstation
```

Add --chianti-root /path/to/chianti for a pinned H I Ly-alpha actual file
smoke (manufactured fixed level populations). The expected local gate is
30 focused tests and real PG1211 SED/Verner tables with manufactured
ten-element plasma and radial parity. This is not a prediction of the
actual BHW spectrum.
