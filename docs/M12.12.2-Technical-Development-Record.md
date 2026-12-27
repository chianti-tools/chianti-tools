# M12.12.2 — Native/adaptive observer transfer (v0.6.12)

**Accepted: implementation, focused manufactured and physical workstation direct observer gates PASS.** M12.12.1 is accepted and frozen.
No earlier scientific campaign has been rerun. All previous frozen
references are byte-identical to the preceding source candidate.

## Ordered direct transfer

For a constant cell segment of length ds, angle-integrated local power
density j and total extinction alpha = alpha_BF + alpha_BB + alpha_scat,
the per-channel directional intensity obeys

\[
 I_{out}=I_{in}e^{-\tau}+\frac{j\,ds}{4\pi}\phi(\tau),\qquad
 \tau=\alpha ds,\quad \phi(\tau)=\frac{1-e^{-\tau}}{\tau}.
\]

Use the continuous limit phi(0)=1 and stable expm1/small-tau series. The
emitted plus incident ledger is partitioned into outgoing and directional
removed energy. Each class receives the fraction alpha_k/alpha of the
segment removal, including internally emitted photons. Foreground has
a separate three-mechanism screen exactly once after material. Prescribed
source functions can supply j=4 pi alpha S; independent local emissivity
is not replaced by a fitted source function. Boundary and local emission
are transported separately. BB and scattering-out removal are **not**
thermal absorption, and even BF removal is not an energy deposition ledger.

The new observer layer preserves known positive partial free-free contributions.
If requested source support is incomplete, strict intensity is unknown.
If extinction is incomplete, incoming and local known contributions through
that segment have only a zero lower bound; later well-supported emission is
retained. NaN strict budgets remain distinct from known zero. No imputed
opacity, diffuse source, stimulated population change or resonant redistribution.

## Geometry and channels

Exact Cartesian dyadic leaves, no projected averaging of opacity.
Split each axial pixel at all intersecting leaf-face footprints and integrate
ordered subrays with exact area weights. Independent clipped-volume and
intrinsic-power integrals must close to 2e-12. A computational subray and
output size cap rejects excessive jobs; no geometry is silently dropped.
Reference march is used in both modes; native mode uses the existing C++ BVH
path kernel, not a new native march. Six axis/sign views are directional
samples, not a quadrature over solid angle or global escaping luminosity.

The intrinsic bridge accepts 33 exclusive line powers plus independent
free-free band powers (never combined powers, which would double count).
Line code >0 is known; FF 2 retains partial known emission but is incomplete.
The selected line-coefficient path provenance is retained in the original
frozen raw shards.

The physical adapter authenticates exact report bytes, source and stage
geometry hashes, each original raw emission/stage shard, source IDs,
temperatures, H densities, volume, mass, line identities and total powers.
The fixed plasma uses packed converged ionic fractions with no normalization
or re-solve. BF coefficients are computed with unchanged pinned Verner V95
subshell cross sections at static line-energy nodes. FF is an explicitly
opt-in grey diagnostic at the geometric mean of each original band, **not**
frequency-resolved integration or an accurate thick broadband prediction.
The physical driver excludes BB and scattering-out; static BB at explicit
energy nodes is supported from declared noninverted level populations and
explicit transition/width data with ion-density bounds. No inference of
excited level densities from ionic fractions. Velocity-dependent synthesis,
frequency convergence and physical BB blending belong to M12.12.3/4.

## Qualification

| Gate | Status |
|---|---|
| Analytic uniform slab, tau=0 to 2000, emission and boundary closure | PASS |
| Ordered source/extinction reversal, prescribed source function and screen once | PASS |
| BF/BB/scattering-out mechanism partition; no heating claim | PASS |
| Unknown opacity/source/foreground, positive partial source | PASS |
| Mixed-level clipped footprints, refinement, vacuum and unresolved opacity | PASS |
| Static explicit BB line-center/width and ion-bound checks | PASS |
| Pinned native BF and native/reference BVH parity | PASS |
| 33+3 bridge, support and no double counting | PASS |
| Manufactured 64 and 512-row adapter end-to-end; tampered shard rejected | PASS |
| Original physical 64/512 raw emission SHA verification and six axial BF-only/grey-FF observer runs | PASS — workstation |
| Velocity-dependent full profiles and accurate broad-band transfer | DEFERRED |

Twelve focused unittest cases pass with a newly built unchanged native
backend. Manufactured end-to-end fixture uses synthetic hydrogen-only plasma
and synthetic powers (not a physical BHW result). It mimics only input shape
and authentication contract. Workstation output maps are independently
audited by qualification/amr/qualify_m12_12_2.py.

## Scope and next milestone

Actual 512-leaf input has only level-zero leaves within its retained box;
mixed-level adaptive gate is manufactured. No full simulation or globally
self-consistent 3D transfer, physical BB population coupling, scattering
redistribution, photon-count detector output, frequency convergence, or
new scaling claims. Following scoped workstation acceptance, M12.12.3 adds
velocity-sensitive transfer on common observer paths.

## Accepted workstation record

12/12 tests, two physical models, six views each, 36 channels; maximum relative closure 9.2172e-16 / 5.2398e-16. Frozen compact evidence: `frozen-references/v0.6.12-M12.12.2/`. Raw maps audited on workstation; not included in compact archive.
