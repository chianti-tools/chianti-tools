# M12.9.5 — advanced extinction, scattering and radiation force

This milestone accepts and freezes M12.9.4 workstation evidence. It adds a
bounded observer/column reference to the fixed-state transfer architecture,
without reopening the earlier atomic and equilibrium science campaigns.
Use the frozen M12.9.3 fixed ionic state or another explicitly supplied
qualified state. No plasma feedback is performed.

## Extinction and damped lines

The path coefficient is kept as three nonnegative mechanisms, each in cm^-1:
true absorption, electron scattering, and resonant scattering. For a line,
the supplied lower/upper densities and signed LOS velocity use the existing
DopplerLine conventions. The integrated oscillator strength is unchanged,
but the Gaussian profile is generalized to a Voigt profile:

$$
\alpha_E = \frac{n_l - (g_l/g_u)n_u}{\sqrt{\pi}\Delta E_D}
 f_{lu}\frac{\pi e^2 h}{m_e c}
 \operatorname{Re} w(x+ia),\qquad
 x=\frac{E-E_c}{\Delta E_D},\quad
 a=\frac{h\Gamma}{4\pi\Delta E_D}.
$$

Here $h$ must be in eV s for $E$ in eV; $\Gamma$ [s^-1] is the supplied
total Lorentz damping rate, not the Doppler width or FWHM. For radiative
damping it can be computed from the sum of downward spontaneous rates from
the two levels in the pinned WGFA transition list. No new collision/pressure
broadening calculation is included. At $\Gamma=0$ the earlier Gaussian is
recovered. A user-supplied albedo $\omega_l$ partitions the net extinction
into $\omega_l\alpha_E$ (scattering) and $(1-\omega_l)\alpha_E$ (true
destruction). This is an explicit model assumption, not an automatically
computed photon-destruction probability.

VoigtLine uses the group geometric midpoint, preserves the previous resolved
core rule and retains Lorentzian wings. Refine wings and the energy window
for convergence. Group opacity is not an exact intra-group profile average.
The accepted M12.9.2 bound-free model and line level-identity/density bounds
are used unchanged. An explicit supplied CellField provides additional
opacity in a declared scope. Unknown contributions are never treated as
transparent in reported strict results.

## Direct beam and directional momentum

For an incident spectrum of normal beam flux [erg s^-1 cm^-2 group^-1],

$$
F_{g,i+1}=F_{g,i}e^{-\tau_{g,i}},\qquad
\Delta F_{g,i,p}=F_{g,i}(1-e^{-\tau_{g,i}})
  \frac{\alpha_{g,i,p}}{\alpha_{g,i}},\quad
\tau_{g,i}=\alpha_{g,i}\Delta s_i.
$$

For each mechanism, the first-interaction force density (dyn cm^-3) is

$$
\boldsymbol f_{g,i,p}=\frac{\Delta F_{g,i,p}}{c\Delta s_i}
 \hat{\boldsymbol n}.
$$

This is the removed beam momentum in a pure absorption or zero-first-moment
scattering approximation. Scattered-out beam energy is **not** thermal
deposition; the beam-only force omits the force from photons that re-enter
other rays. Do not add this beam force to the slab total force for the same
radiation: the slab already includes incident and diffuse contributions.
Line velocity shifts are first-order Doppler only; aberration and scattering
recoil terms of order v/c are not included. Flux is not scalar intensity or
luminosity. Convert to acceleration only after dividing by the supplied
physical mass density in g cm^-3.

## Static plane-parallel elastic multiple scattering

Each ordered material segment from an AMR path becomes one layer of an
infinite plane-parallel column. Its normal is the original ray direction,
not necessarily a Cartesian axis. Vacuum gaps have no effect on this
infinite-plane transfer. This is NOT a 3D diffuse transport algorithm: photons
do not travel between different AMR columns, geometric dilution in the
column is not modeled and tangential momentum is zero by azimuthal symmetry.

Even Gauss–Legendre ordinates $\mu_j$ and weights $w_j$ integrate axial angles,
with $\sum_j w_j=2$. Each angular direction contains group-integrated energy
intensity. For static unpolarized Thomson scattering the azimuth-averaged
phase function is

$$
P(\mu,\mu')=\frac{3}{4}\left[
 1+\mu^2\mu'^2+\frac{1}{2}(1-\mu^2)(1-\mu'^2)\right].
$$

The resonant phase is explicitly isotropic or the same unpolarized dipole
model. Both obey $\sum_j w_j P(\mu_j,\mu')/2=1$ and zero first moment,
so scattering source emission has zero integrated axial momentum.
Scattering is coherent in the observer group (no inter-group exchange).
This approximates static resonance transfer without thermal frequency
redistribution; it is not a full coherent-in-atom-frame resonance model.

The grouped transfer equation is

$$
\mu_j \partial_z I_{j,g} =
 -(\alpha_a+\alpha_e+\alpha_r)I_{j,g}
 + \epsilon_g/(4\pi)
 +\frac{\alpha_e}{2}\sum_k w_k P^e_{jk}\overline I_{k,g}
 +\frac{\alpha_r}{2}\sum_k w_k P^r_{jk}\overline I_{k,g}.
$$

The bar is the exact path-average angular intensity for the piecewise
constant source during a sweep. Each source iteration uses the ordered
formal solution for both signs of mu, with exact cell-integrated intensities.
The source update is ordinary Lambda iteration (not acceleration or
diffusion approximation). Optical thickness can slow convergence; failure
at the iteration or memory budget is explicit, not acceptance of a partial
solution. Spatial subdivision and angular order must be converged for each
application. The solver prohibits moving Voigt populations in this
angle-independent slab approximation.

Physical Thomson uses the charge-neutral density of the **supplied** ionic
species and the existing sigma_T constant:
$\alpha_e=n_e\sigma_T$. It is an elastic, static-electron, nonrelativistic
approximation. For active electrons it explicitly requires photon energy
and $kT_e$ no larger than 0.01 of the electron rest energy. This is a
model validity gate (raise, no clipping), not an atomic temperature
coverage mask. Higher energies/temperatures require Compton energy-angle
redistribution. Omitting physical Thomson or supplying an explicitly
qualified coefficient is a caller decision; artificial manufactured
coefficients are for numerical fixtures only.

## Energy and momentum diagnostics

The flux and pressure moments of group intensities are

$$
 F_g=2\pi\sum_j w_j\mu_j \overline{I}_{j,g},\qquad
 P_g=\frac{2\pi}{c}\sum_j w_j \mu_j^2 I_{j,g}.
$$

For the zero-first-moment scattering kernels and isotropic spontaneous
emission, the signed axial force density is

$$
 \boldsymbol f_g =
  \frac{(\alpha_a+\alpha_e+\alpha_r)F_g}{c}\hat{\boldsymbol n}.
$$

Each mechanism is returned separately. The independent local momentum
ledger compares $P_{\rm left}-P_{\rm right}$ to the integrated force,
and the energy ledger compares signed flux differences, true absorption
$4\pi\alpha_a J_g$ and supplied intrinsic emission. Scattering-event energy
rate $4\pi\alpha_s J_g$ counts repeated interactions and is not heating or
net energy loss. The elastic model conserves group energy; no exact emitted
photon-number moment or Compton redistribution ledger is asserted.

Outputs: process x segment x group x xyz force density, segment x group
net flux and mean intensity J, ordinate x face x group intensity, reflected/
transmitted boundary flux, true absorbed energy and scattering-event rate,
missing-material lengths and independent local conservation residuals.
Unsupported groups are marked NaN in strict results. This reference is
serial NumPy/SciPy; the accepted C++ opacity ABI is unchanged.

## API example

Use a qualified fixed state and prepared observer grid (not necessarily the
PIE irradiation grid) and an existing ray path. Boundary arrays are energy
intensities per group and angular ordinate, and outgoing entries must be zero.

~~~python
from chianti_tools.rt import (prepare_advanced_opacity, direct_beam_force,
    angular_quadrature, solve_scattering_slab)
import numpy as np

op = prepare_advanced_opacity(path, observer_grid,
    state=pie_result.fixed_state, prepared=observer_opacity,
    include_thomson=True, lines=qualified_voigt_lines)
beam = direct_beam_force(op, incident_group_flux)
mu, w, _ = angular_quadrature(16, "isotropic")
norm = 2*np.pi*np.sum(w[mu > 0]*mu[mu > 0])
left = (mu > 0)[:, None]*incident_group_flux[None, :]/norm
right = np.zeros_like(left)
slab = solve_scattering_slab(op, left_intensity=left,
    right_intensity=right, order=16, tolerance=1e-10)
# The two force estimates are alternatives, not additive.
~~~

Use an explicit supplied emissivity CellField for added isotropic intrinsic
emission. For actual finite AMR observer images, the accepted M12.9.4
pure-absorption solver remains the qualified method; this static column
solver cannot be used as a true 3D scattered image renderer.

## New scoped qualification

Run qualification/amr/qualify_m12_9_5.py with --library, --chianti-root and a
fresh --out-dir. Twenty-two focused tests cover Voigt Gaussian limit, line
strength and wings, fixed-state Verner and Thomson integration, directed
force and process splitting, analytic pure absorption and two-stream
scattering, phase normalization, multiple scattering energy/momentum
closure, finite AMR leaf order, support masks, vacuum, source convergence
and memory limits. The driver produces an actual PG1211 spectrum through
manufactured static plasma, static resonance fixture spectra, force
profiles and spatial and angular convergence records, with PNG/PDF and
NPZ/CSV products. The actual external CHIANTI Ly-alpha smoke uses a pinned
transition and radiative damping from its WGFA file; this is a new transfer
integration smoke, not an atomic requalification.

Not yet implemented: Compton/recoil frequency exchange, thermal resonance
redistribution, polarization, moving angle-dependent scattering, complete
frequency redistribution, diffuse 3D angular transport, radiation-feedback
hydrodynamics, general line driving with repeated resonance coupling,
production arbitrary-inclination images or MPI observer scattering.
The next application milestone may use only the qualified pathways and
must preserve these limitations in reports.
