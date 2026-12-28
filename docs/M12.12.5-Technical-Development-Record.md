# M12.12.5 — Bounded diffuse/source-term feasibility

**v0.6.12 scoped freeze: 10/10 focused tests and five manufactured audit cases PASS locally and on workstation.**

M12.12.1–M12.12.4 remain accepted. The M12.12.4 frozen 1,719-entry
manifest was checked before development; no previous scientific campaign
was run. No external atomic data or BHW/superwind simulation are needed
for this milestone. The existing static scattering-slab interface and
direct observer/PIE machinery are unchanged.

## Conservative axial source operator

The opt-in module is chianti_tools.rt.diffuse_source, exported through
chianti_tools.rt. AxialDiffuseOperator constructs six signed Cartesian
directions with weights 4 pi / 6. Unique transverse leaf faces and domain
faces partition each projection into disjoint rectangular tubes. A
midpoint axial ray trace through a tube is exact for its interior ordering.
Vacuum holes contribute zero opacity/emissivity. For a direction, tube
area times positive leaf chord length is the actual sampled material volume.
The sum equals each leaf volume separately for all six directions; no
volume rescaling. The coarse angular quadrature is not angular convergence.

The implementation uses group-integrated powers (erg/s), with a prescribed
nonnegative emissivity q in erg/s/cm^3/group. The initial independent
source P_i = q_i V_i. A boundary intensity in erg/s/cm^2/sr/group is
uniform across each inward face, and is used only in order zero.
For a tube of area A crossing cell i over length ds, the directional
source share is P_i A ds / (6 V_i). Boundary power is I_in A (4 pi/6).
The two supplied nonnegative coefficients a and s in cm^-1 are exclusively
true removal by absorption and explicitly declared same-group elastic
scattering, respectively. They are not inferred from BB or BF line tables.

For each segment and group, define optical depth and escape factor:

$$
\tau=(a+s)\Delta l, \qquad
\phi=\frac{1-e^{-\tau}}{\tau},\qquad \phi(0)=1.
$$

For incoming tube power U and its cell source share E, the formal solution
and collision power are

$$
U_{\rm out}=U e^{-\tau}+E\phi,
\qquad
D=U(1-e^{-\tau})+E(1-\phi).
$$

Partition D by a/(a+s) and s/(a+s); a+s=0 produces no collision.
Small-depth loss factors use expm1 and a series; thick attenuation is
evaluated with a log-product when needed. The implementation checks
finite representability and positive tube/source support. Cell transport
ledgers account for all incoming, outgoing, source, absorbed and scattered
powers. They close at a 2e-12 relative tolerance. Summing across directions
and spatial tubes produces cell powers and escaping directional power
(integrated over its assigned solid angle, not per sr).

## Finite source iteration

The source expansion starts from independent local emissivity and the
boundary incident field. Later generations contain only the previous
elastic collision power in each cell and group, emitted isotropically.
No additional primary or boundary power is introduced. Groups do not
exchange energy. This is a finite Neumann expansion in the specified
discrete geometry, not an accelerated Lambda solver.

After N transported generations, per group:

$$
P_{\rm primary}+P_{\rm boundary}
= P_{\rm escape}^{(N)}+P_{\rm abs}^{(N)}+P_{\rm pending}^{(N)}.
$$

The last term is the next, *untransported* source generation. Cumulative
scattering event power is diagnostic only, may exceed external input,
and is never added to the external energy budget. The absorbed quantity
is a manufactured true-absorption diagnostic, not an applied gas heating
rate. No term is fed to the equilibrium or thermal solver.

The stopping rule compares pending total to tolerance times original
external input, independently for each group. Zero-input fully supported
groups have zero pending fraction. BOUNDED_TOLERANCE means the residual
power budget meets the requested tolerance on this coarse fixed operator.
BOUNDED_TRUNCATION is valid finite-order accounting but does not imply
that the unresolved diffuse contribution is negligible. Unknown groups
are entirely NaN in all power outputs; their completeness and convergence
flags are false, and the overall status is INCOMPLETE_SUPPORT. No
unsupported coefficient or emission is silently treated as zero.

The default controls are six axial directions, 8192 tubes, 200000
segments, 64 MiB estimated working storage, 64 transport orders and
1e-8 residual-power tolerance. The tube geometry can grow as the product
of unique transverse faces. Bounds reject expensive cases prior to or
during assembly; the memory estimate is not measured RSS and excludes
existing mesh/interpreter allocations. No scalable physical campaign or
native C++ implementation is implied.

## API

Example of manufactured isotropic elastic scattering in a unit cube:

```python
from chianti_tools.rt import (
    LeafMesh, CellField, ObserverSources,
    AxialDiffuseOperator, bounded_diffuse_source,
)

mesh = LeafMesh.uniform([0, 0, 0], [1, 1, 1], [1, 1, 1])
src = ObserverSources(mesh, ("g0",), [[1.0]], [[True]], "manufactured")
geo = AxialDiffuseOperator(mesh)
result = bounded_diffuse_source(
    geo, src, CellField(mesh, [[0.0]]), CellField(mesh, [[3.0]]),
    max_orders=7, tolerance=1e-12,
)
# BOUNDED_TRUNCATION; explicitly retain pending_cell_power.
```

Return arrays preserve input cell and group order. Primary escape is a
subset of total escape, never an additional term; the caller must not sum
them. Each history row contains emitted, boundary, escaped, absorbed and
pending power. The next row's emitted power equals the previous pending
power. A boundary row after the first must be zero.

## Qualification

The focused tests require independent closed-form one-cell absorption and
elastic geometric-series solutions, two-cell dense linear algebra,
mixed absorption/scattering, boundary exactly once, independent energy
groups, adaptive and vacuum geometry, zero-power/unknown support,
unchanged inputs, and resource/validation limits.

The audit additionally reconstructs all five per-order ledger columns
and cumulative budgets without a physical checkpoint. In the two unit-cell
dense reference, the encounter matrix H has diagonal 1-phi_i and off-diagonal
phi_j(1-exp(-tau_i))/6 for adjacent cells. The isotropic elastic operator
is K_ij=(s_i/(a_i+s_i)) H_ij. The full emitted vector is independently
computed as (I-K)^(-1) P. Compare absorption, cumulative elastic event
power and total escape with the bounded expansion.

| Fixture | Orders | Max cumulative relative closure |
|---|---:|---:|
| Transparent/thin/thick true absorption | 1 | 1.1102230e-16 |
| Elastic deliberate truncation | 7 | 6.9388939e-17 |
| Elastic residual tolerance | 73 | 4.0450053e-16 |
| Two-cell dense reference | 45 | 9.1035311e-17 |
| Adaptive two-group boundary | 36 | 5.0529596e-16 |

Seven-order elastic pending fraction 0.06952043158255287 matches the
analytic geometric series; pure elastic absorption is identically zero.
At 73 orders the residual fraction is 8.41176397083024e-13. Two-cell
relative escaped-power difference from the dense reference is
5.657307745846409e-14. The adaptive fixture has nine leaves, 32 tubes,
64 segments and independent group pending fractions 5.293041e-19 and
7.086746e-12 (requested tolerance 1e-11).

## Scope boundary

These are manufactured source-term feasibility tests only. No claim of
physical electron or resonance scattering, polarization, frequency
redistribution, diffuse recombination transfer, angular convergence,
global native 3D PIE, gas energy feedback, calibrated instrument response,
or production-scale performance. The currently qualified direct observer
products are unchanged. M12.12.6 is the scalable observer integration and
scoped release gate.

## Final workstation acceptance


**Accepted and frozen — manufactured bounded diffuse/source-term feasibility.**
The workstation source scan reports 1,727 entries; the submitted manifest
matches the delivered candidate and every entry has been independently
checked against the private source tree. The previous M12.12.4 manifest
and acceptance hashes also match. Ten focused tests and five manufactured
cases PASS. The submitted group-wise external input, escaped, absorbed,
and pending power ledgers were independently checked without replaying
any scientific campaign.

| Case | Orders | Status | Max cumulative relative closure |
|---|---:|---|---:|
| Transparent/thin/thick | 1 | BOUNDED_TOLERANCE | 1.1102230e-16 |
| Elastic finite truncation | 7 | BOUNDED_TRUNCATION | 6.9388939e-17 |
| Elastic tolerance | 73 | BOUNDED_TOLERANCE | 4.0450053e-16 |
| Two-cell dense reference | 45 | BOUNDED_TOLERANCE | 9.1035311e-17 |
| Adaptive two-group boundary | 36 | BOUNDED_TOLERANCE | 5.0529596e-16 |

The deliberate seven-order test retains 0.06952043158 of the initial
input as pending power. At 73 orders the remaining fraction is
8.41176397e-13; both elastic cases have zero true absorption.
Two-cell escaped-power relative discrepancy is 5.65730775e-14.
Adaptive pending fractions are 5.29304103e-19 and 7.08674555e-12.
The largest reported local, generation and cumulative closure errors
are below the 2e-12 gate. All results reproduce the local reported
values. The exact workstation evidence is retained in this directory.

The opt-in six-axial-direction operator is only manufactured feasibility.
Neither globally self-consistent diffuse PIE, resonant redistribution,
angular convergence, nor production-scale diffuse transport is claimed.
No direct observer or PIE input, implementation or previous frozen
reference was modified. M12.12.6 remains the scoped scalable observer
integration and release gate.
