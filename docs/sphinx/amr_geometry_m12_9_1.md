# Cartesian AMR geometry and fixed-state transfer (M12.9.1)

**v0.6.9 candidate.** This is a serial Python/NumPy reference for native
Cartesian leaves, uniform meshes and explicitly specified dyadic adaptive
meshes. The accepted v0.6.8 atomic kernels, temperatures, populations,
scientific references and Uniform64 workflow are unchanged. This stage
does not solve new physical spectral opacity or self-consistent 3D PIE.

## Geometry and conservation

The mesh has a signed Cartesian domain, a level-zero root shape
$(N_x,N_y,N_z)$, and integer per-level xyz indices. At maximum level $L$,
a leaf at level $\ell_i$ accounts for $8^{L-\ell_i}$ finest lattice cells.
Complete coverage requires

$$
\sum_i 8^{L-\ell_i}=N_xN_yN_z8^L.
$$

A sorted Morton ancestor check also rejects duplicates and overlapping
parents/children; the volume identity alone is not sufficient. Physical
faces in cm are reconstructed from the domain and level-index lattice.
Native volume and coordinates are checked against that geometry.
Native block/local IDs and stable leaf IDs are retained and the geometry
hash identifies the ordered mesh (not the full source snapshot).
If the root lattice is not declared, the adapter derives it only from
native widths and verifies consistency across the supplied rows;
an exported uniform grid cannot restore lost AMR refinement.
Holes are rejected by default; explicitly allowed holes represent geometric
vacuum, not unknown material. Non-Cartesian and non-dyadic geometry is out
of scope. Native chunks must come from one snapshot and together describe
the declared domain. The index remains resident in memory.

`select_volume` computes exact box-intersection volumes, including partial
cells; `projected_volume` uses a sky rectangle and optional depth along the
specified LOS axis. For source and target meshes, `overlap_receipt` records
sparse intersection volumes $V_{ij}$ and checks both source and target budgets.
A piecewise constant supported density $q_i$ contributes $q_i V_{ij}$;
unknown support and uncovered target volume are carried separately.
There is no automatic density renormalization, spatial interpolation,
temperature averaging, or population recomputation.

## Ray intersections

For a finite directed ray, $\mathbf{x}(s)=\mathbf{o}+s\hat{\mathbf{d}}$,
the slab method intersects the requested path interval with each cell.
The resulting positive chord lengths are

$$
\Delta s_i=s_{i,\rm exit}-s_{i,\rm enter}.
$$

The output is sorted along the ray and includes separate material, in-domain
vacuum and outside-domain length ledgers. Cells are half-open on each axis;
a parallel ray lying on a shared face belongs to the high-side cell. The
global upper face is excluded for parallel rays. Tangencies have zero
length; no artificial epsilon advances the origin. A balanced bounding-volume
hierarchy prunes candidates without constructing a dense finest grid.
This is not an MPI, OpenMP, C++ or full native BHW performance qualification.

## Columns and analytic fixed-coefficient transfer

A mesh-aligned `CellField` supplies fixed densities or opacities for each
leaf and independent channel, with an explicit boolean support mask.
For number density in cm$^{-3}$ and absorption coefficient in cm$^{-1}$,

$$
N=\sum_i n_i\Delta s_i,\qquad
\tau_g=\sum_i \kappa_{i,g}\Delta s_i.
$$

A known partial column and its missing material length are reported
separately; the complete column is NaN if any material is unsupported.
Unknown opacity is not transparent vacuum. Physical atomic opacity
construction, spectral thresholds and photon/energy group integration
will be developed in M12.9.2.

For prescribed, nonnegative, piecewise constant absorption $\kappa_g$
and emission $j_g$ (intensity per cm), the independent channel equation is

$$
\frac{dI_g}{ds}=-\kappa_g I_g+j_g,
\qquad
I_{g,\mathrm{out}}=I_{g,\mathrm{in}}e^{-\Delta\tau_g}
+j_g\Delta s\frac{1-e^{-\Delta\tau_g}}{\Delta\tau_g}.
$$

Use the continuous zero-opacity limit $I_{\rm out}=I_{\rm in}+j\Delta s$;
the implementation uses a stable exponential difference and small-depth
series for absorbed local emission. For each complete channel the total
incident plus generated intensity equals the outgoing plus absorbed
intensity. A missing emission or opacity channel gives an unavailable
emergent intensity, rather than a silent zero. The ledger distinguishes
absorption of entering radiation and of locally generated emission.
There is no scattering, angle/frequency redistribution, geometrical
dilution of a point source within this formal intensity solver, velocity
line profile, or coupling back to temperature and populations.

## Minimal example

```python
import numpy as np
from chianti_tools.rt.amr_geometry import LeafMesh, LeafIndex
from chianti_tools.rt.amr_rays import Ray, trace_ray
from chianti_tools.rt.amr_transfer import CellField, integrate_column, formal_transfer

mesh = LeafMesh.uniform([0, 0, 0], [2, 1, 1], [2, 1, 1])
index = LeafIndex(mesh)
path = trace_ray(index, Ray([-1, 0.5, 0.5], [1, 0, 0], 4))
column = integrate_column(path, CellField(mesh, [3, 3]))
opacity = CellField(mesh, [0.5, 0.5])
transfer = formal_transfer(path, opacity, 1.0)
assert np.allclose(column.total, [6])
assert np.allclose(transfer.outgoing, [np.exp(-1)])
```

For native snapshots, use `LeafMesh.from_hydro_cells` or
`LeafMesh.from_hydro_chunks` with the existing `iter_snapshot` reader.
The optional `examples/m12_9_1_native_geometry.py` reads geometry and reports
three central chords; see its help. Athena input needs explicit code units;
BHW is already cgs. Set a deliberate cell budget; collecting chunks does
not make the BVH out-of-core. The smoke script defaults to one million
cells and the mesh constructor to ten million. Large native snapshots
need further memory/performance work.

## Qualification

Run from the package root:

```bash
export PYTHONPATH="$PWD/src"
export CHIANTI_TOOLS_NO_PROMPT=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -u qualification/amr/qualify_m12_9_1.py --out-dir m12_9_1-workstation
```

The new driver executes only the focused M12.9.1 tests and manufactured
Uniform64 fixture; it records source hashes and error/candidate counts.
Current local results: 41 tests, 320 randomized independent ray-oracle
comparisons and 32 additional analytic Uniform64 rays; maximum relative
transfer intensity error $3.89\times10^{-15}$, exact fixture volume closure.
A tiny real AthenaK legacy VTK reader/CLI fixture also passed (exported
uniform grid, not recovered native refinement). Actual BHW/Athena++/AthenaPK
snapshot smoke and workstation acceptance remain pending; no inherited
atomic or scientific campaign was repeated.
