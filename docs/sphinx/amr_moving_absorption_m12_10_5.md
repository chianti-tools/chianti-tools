# M12.10.5 — velocity-dependent bound-bound absorption

## Direct transfer

This milestone extends the accepted M12.9.2/4/5 and M12.10.4 direct
bound-free and Voigt kernels. No previous rate or transfer kernel is changed.
For each ordered conservative AMR ray segment, the direct solution is

$$
I_{\nu,\mathrm{out}}=I_{\nu,\mathrm{in}}e^{-\tau_\nu}
 + j_\nu\Delta s\,\frac{1-e^{-\tau_\nu}}{\tau_\nu},
\qquad
\tau_\nu=(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})\Delta s .
$$

The factor tends to one as optical depth tends to zero. The application
uses zero local emissivity for transmitted central-source absorption.
The formal path routine also accepts explicitly supplied segment-integrated
emissivity in matching radiation units. It does not infer an emission source
function, scatter removed photons into the beam, or couple the solution back
to the ions or temperature. Removed direct-beam energy is not necessarily
gas heating.

For a transition with positive oscillator strength and explicit lower and
upper level densities,

$$
\kappa_\nu^{\rm bb}=\frac{\pi e^2}{m_ec}f_{lu}
 (n_l-n_u g_l/g_u)\,\frac{\Re[w(x+ia)]}{\sqrt{\pi}\Delta\nu_D},
\quad
x=\frac{\nu-\nu_c}{\Delta\nu_D},\quad
a=\frac{\Gamma}{4\pi\Delta\nu_D}.
$$

Here the ray direction points from source to observer, so
$\nu_c=\nu_0(1+\boldsymbol{v}\cdot\hat{\boldsymbol{n}}/c)$ and
$\Delta\nu_D=\nu_0 b/c$ with $b^2=2k_BT/m+b_{\rm turb}^2$.
The turbulent parameter is the Gaussian 1/e velocity width, not the
one-dimensional RMS (multiply RMS by sqrt(2)). The Lorentz damping rate is
the sum of the pinned CHIANTI WGFA radiative downward rates from the upper
and lower levels, excluding collisions and additional broadening.
Only positive published vacuum wavelengths shorter than 2000 Angstrom,
positive oscillator strengths, and supported level weights are accepted
from the pinned files. A strongest-ground-component selection is not a
doublet or blend. Fixed fractional level occupations must sum to at most one;
stimulated emission is included, inversion rejected. The explicit
ground-state approximation places all ions in the lower level (ground
transition only), not statistical equilibrium.

## Spectral integration

All supplied bound-free thresholds are preserved and the energy grid also
resolves local shifted Voigt cores and logarithmic wings. Grouped incident
photon and energy moments are integrated exactly from the existing SED.
The opacities use group geometric midpoints, so independent frequency
convergence is required; broadening and shifts are not a group-averaged
cross section. With zero local source, the normalized line transmission is
$\exp(-\sum\tau_{\rm bb})$ relative to the bound-free continuum, even if the
direct continuum becomes very weak. Equivalent widths use actual nonuniform
energy and wavelength widths and the declared finite window. They are not
extrapolated to infinite wings.

## Scope

The inherited first-order nonrelativistic scope is $|v|,b\leq0.01c$;
unsupported velocity/level states produce a missing-path length and NaN
combined spectrum instead of transparent substitutions. Bound-free opacity
remains evaluated in the lab frame as in M12.10.4. No bound-bound population
feedback, collisional damping, relativistic line shifts, resonant scattering
or frequency redistribution is claimed. The last two remain M12.13.
The new BHW preview uses accepted U8 mass-weighted velocities and fixed
ion populations, not resolved native velocities or emission mesh values.
It is optional, not a full-33 emission or full native calculation.

## Qualification

Run the focused suite and the qualification script documented in
qualification/amr/M12_10_5_WORKSTATION.md. Five independent continuous
quadrature fixtures test thin static, saturated static, mixed-AMR moving,
reverse-moving, and synthetic EUV line plus physical Verner continuum.
The actual CHIANTI smoke uses H I and Fe XXVI ground absorption components,
with fixed prescribed ionic columns, and checks the pinned source files.
