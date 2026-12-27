# Distributed native AMR direct PIE

Version 0.6.11 adds a rank-local, bounded native-leaf pilot for complete Cartesian subdomains. The existing point-source solver is retained as a reference. The native path stages authenticated source rows into fixed-size Morton-ordered chunks; rank-local BVH and ionic state avoid replicating the full native mesh. Read-only rate/cross-section tables remain replicated.

For target cell $i$, ion $s$ and MPI rank $r$, the ionic column is

$$N_{is}^{(r)}=\sum_{j\in r} n_{\mathrm H,j}A_s f_{js}\Delta\ell_{ij},\qquad N_{is}=\sum_r N_{is}^{(r)}.$$

The target owner evaluates frequency-dependent attenuation and photoionization rates using the reduced columns:

$$\tau_{ig}=\sum_s N_{is}\sigma_{sg},\qquad \phi_{ig}=\Phi_g(R/d_i)^2\exp(-\tau_{ig}),\qquad \Gamma_{is}=\sum_g\phi_{ig}\sigma^{\rm adj}_{sg}.$$

The coupled fixed-temperature population update uses the existing charge-neutral equilibrium solver and damping,

$$f^{k+1}=(1-\omega)f^k+\omega\mathcal E(T,n_{\mathrm H},\Gamma[f^k]),\qquad n_e=n_{\mathrm H}\sum_Z A_Z\sum_q qf_{Zq}.$$

Native geometry and ionic-column kernels use the consolidated C++17/OpenMP library. The Python orchestration broadcasts target batches and reduces local columns, while preserving fixed shard boundaries across MPI rank counts. Geometry batches are stored on disk and rebuilt on restart. Checkpoint commits include a signed-by-digest manifest of shard hashes, stage identity, and convergence history. A budget violation or missing native material fails explicitly.

The reported workstation benchmark used a complete 512-native-leaf corner box, with 1/2/4/8 ranks and one OpenMP thread per rank; elapsed solver times 5.091/2.762/1.570/1.006 s, nine iterations each. Peak rank RSS increased from 296 to 337 MiB. Weak scaling retained 512 leaves per rank to 4,096 leaves; eight-rank solver time 7.657 s. Same-rank and cross-rank checkpoint comparisons passed. The independent compact receipt audit passed; raw NPZ payloads remain outside the compact archive.

These are controlled local point-source subdomains, not complete global BHW AGN illumination. Per-ray photon and energy closure are not a global volume-deposition budget. No complete native 33-line synthesis, spatial/angular convergence, diffuse field, resonant redistribution or thermal feedback is implied. The prior BHW and superwind application workflows remain documented in the integrated RT guide. Large external hydro snapshots are not included.
