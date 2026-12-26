# Frequency-dependent RT: physical and numerical methods

This chapter describes the v0.6.10 direct radiative-transfer implementation
and its associated qualified reference solvers. It distinguishes numerical
fixtures, fixed-state transfer, and the scoped integrated applications.
Hydrodynamic temperature is prescribed in the production applications;
neither a thermal root nor time-dependent hydrodynamic evolution is implied.

## Radiation field, source spectrum and units

Use CGS internally; energies may be in eV, wavelengths in Angstroms, and
velocities in km/s when the interface explicitly declares those units.
Let $L_E$ be source luminosity per eV, $u_{\rm eV}$ the conversion from eV
to erg, and $E_g$ the group boundaries. The independently integrated source
moments are

$$
Q_g=\int_{E_g}^{E_{g+1}}\frac{L_E}{u_{\rm eV}E}\,dE,
\qquad L_g=\int_{E_g}^{E_{g+1}}L_E\,dE.
$$

$Q_g$ is photons/s, $L_g$ is erg/s. The PG1211+143 SED is supplied as
`examples/sed/pg1211_spectrum.dat`; the BHW benchmark uses
$L_{\rm ion}=1.567\times10^{45}$ erg/s. Normalize the specified ionizing
band, not an unrelated bolometric integral. The accepted BHW spectral
refinement spans 13.6--13600 eV. Superwind uses the supplied stellar SED
and benchmark input configuration. The radial/source-to-center fields are

$$
\Phi_g(\boldsymbol{x})=\frac{Q_g e^{-\tau_g(\boldsymbol{x})}}{4\pi r^2},
\qquad F_g(\boldsymbol{x})=\frac{L_g e^{-\tau_g(\boldsymbol{x})}}{4\pi r^2}.
$$

These are group-integrated photon and energy fluxes, not frequency
densities or mean intensity. The source exclusion/inner radius must be
specified; the point-source expression is singular at $r=0$.
For an isotropic point source the conventional ionization diagnostics are
$U=\sum_g\Phi_g/(cn_{\rm H})$ and
$\xi=4\pi\sum_g F_g/n_{\rm H}$ over their stated ionizing band.
These are diagnostic scalars, not substitutes for group-resolved rates.
Attenuated $U$ and $\xi$ need not retain a fixed conversion when the SED changes.

## Geometry, mass and transport columns

Native dyadic Cartesian AMR leaves have width $\Delta x_\ell$ at level
$\ell$, and at maximum level $L$ an exhaustive disjoint leaf partition
satisfies $\sum_i8^{L-\ell_i}=N_xN_yN_z8^L$. Morton ancestor and duplicate
checks reject overlap; equality alone cannot detect compensating overlap
and holes. The geometry maps integer indices to physical faces. Native,
uniform and adaptive emission meshes share a conservative overlap budget.
For overlap volume $V_{ij}$ from source cell $i$ to target $j$,

$$
V_j=\sum_i V_{ij},\quad M_j=\sum_i\rho_i V_{ij},\quad
\boldsymbol p_j=\sum_i\rho_i\boldsymbol v_i V_{ij},\quad
T_j=\frac{\sum_i\rho_i T_i V_{ij}}{M_j}.
$$

Phase-specific extensive moments are kept where required; mass-weighted
temperature does not conserve nonlinear emissivity. Geometry and emission
accuracy are separate. The source-to-observer ray is
$\boldsymbol x=\boldsymbol o+s\hat{\boldsymbol n}$; sorted material chords
have $\Delta s_i=s_{i,\rm exit}-s_{i,\rm enter}>0$. Half-open faces provide
deterministic ownership; zero-length intersections are discarded. The native
dyadic cache and BVH traversal avoid constructing a dense finest-resolution
radiation field. Exact columns are valid for the piecewise-constant leaf state:

$$
N_{Z,q}=\sum_i n_{\rm H,i} A_Z f_{i,Z,q}\Delta s_i,\qquad
\tau_g=\sum_{Z,q}N_{Z,q}\sigma_{Z,q,g}.
$$

Vacuum, outside-domain length, material with unknown support, and known
material are distinct. Missing material is not assumed transparent.

## Frequency-dependent bound-free opacity

For elemental abundance $A_Z=n_Z/n_{\rm H}$ and charge stage $q=0,\ldots,Z$,

$$
n_{Z,q}=n_{\rm H}A_Z f_{Z,q},\quad
\sum_q f_{Z,q}=1,\quad
n_e=n_{\rm H}\sum_Z A_Z\sum_q q f_{Z,q}.
$$

Hydrogen number density follows the adopted composition, not an arbitrary
fixed mean particle mass. Verner (1995/1996) subshell cross sections and
restored data provide the supported ground-state bound-free opacity

$$
\kappa_{g}^{\rm bf}=\sum_{Z,q}n_{Z,q}\sigma_{Z,q,g},\qquad
\tau_g=\sum_i\kappa_{g,i}^{\rm bf}\Delta s_i.
$$

Ten priority elements H, He, C, N, O, Ne, Mg, Si, S and Fe contribute
112 charge stages; bare nuclei have zero BF cross section by physics.
The group opacity uses the geometric midpoint; it is not a group-averaged
cross section. SED integration and group transmission are separate numerical
operations. The exact grouped direct beam identity is

$$
Q_{g,\rm out}=Q_{g,\rm in}e^{-\tau_g},\qquad
Q_{g,\rm removed}=Q_{g,\rm in}[-\operatorname{expm1}(-\tau_g)].
$$

The corresponding identity holds independently for energy $L_g$.
Optical depths are additive by element, but species-specific absorbed
energy cannot be inferred from optical depth fractions without a consistent
deposition model. Removal from a pencil beam is not automatically heating.
A single isotropic-equivalent ray is not the total 3D luminosity.

## Local CIE/PIE and coupled shielding

The local ionization rate per ion from a shell is
$\Gamma_{Z,q,s}=\sum_g\Phi_g\sigma_{Z,q,s,g}$.
An adjacent-channel illustration uses upward rates
$R_q^+=n_e C_q(T)+\Gamma_q$ and downward
$R_q^-=n_e\alpha_q(T)$, with electron-impact ionization coefficient $C_q$
and total supported recombination coefficient $\alpha_q$ (cm3/s).
The balance equation is

$$
0=f_{q-1}R^+_{q-1}+f_{q+1}R^-_{q+1}
-f_q(R_q^++R_q^-).
$$

At endpoints omit nonexistent links. In full prepared branch kernels,
Auger channels can change charge by more than one; the actual solver sums
all supported incoming and outgoing rates:

$$
0=\sum_{p\ne q} f_p R_{p\to q}
 - f_q\sum_{p\ne q}R_{q\to p}.
$$

CIE sets external photoionization to zero. PIE includes direct attenuated
radiation, electron-impact ionization, recombination and qualified branch
channels; it is not a simple switch that removes collisions. Earlier
optional CX and FS10 secondary feedback are separately supported by
prepared providers. The integrated M12.10.4/8 ten-element branch-only
feedback does not include CX, secondary feedback or temperature updates.
Photoelectron energy above a subshell threshold is a primary kinetic
power budget; the optional FS10 heat/excitation/secondary partition is
not a proof of full absorption/deposition balance.

At fixed hydro $T$ and density, iterate from the old fractions:
compute exact rays and columns, attenuate both moments, solve local
equilibrium with charge-neutral $n_e$, damp the update, then recompute the
radiation from the updated state. Convergence requires small fractional
updates and an independently normalized reaction residual on the final
state, not merely a stable luminosity. The checkpoint stores input
identity, next iterate and convergence history. Replicated state and
rank-local ray work are not yet a fully distributed native spatial domain.

## Independent spatial and spectral refinement

Emission uses density, temperature, phase and emissivity information to
select an adaptive partition. Shielding remains independent; its
optical-depth indicator estimates photon-weighted local absorption, with
child-density contrast, while its ionization-front indicator measures
neighboring ionic-stage fraction jumps. Default indicator thresholds
0.02 and 0.05 and a leaf budget are engineering controls, not rigorous
error bounds. After real splits, recompute coupled child states; do not
treat inherited parent fractions as final. A no-split result is reported.

The frequency grid preserves ionization thresholds and relevant switches.
Requested groups 64, 128, 256, 512, 1024 produced 486, 550, 678, 934, 1446
actual BHW groups. Adaptive frequency refinement evaluates coarse versus
two half-bin contributions for transmission, removal, rates and primary
electron energy over pilot rays, inserts significant SED knots, and bisects
high-error intervals subject to a budget. Compare grids over the union of
edges; normalize rate errors by each channel budget and report zero channels
separately. Weak absorption can hide sizable relative absorption error
in a source-normalized transmitted spectrum. Converged spectral quadrature
does not imply converged spatial or angular quadrature.

## Moving bound-bound opacity and line transfer

For a supplied transition with oscillator strength $f_{lu}$, level
degeneracies $g_l,g_u$ and populations $n_l,n_u$, stimulated emission
reduces the net absorber to $n_l-(g_l/g_u)n_u$. Inversions are rejected.
With direction from source to observer,

$$
\nu_c=\nu_0(1+\boldsymbol v\cdot\hat{\boldsymbol n}/c),\quad
b^2=2k_BT/m+b_{\rm turb}^2,\quad
\Delta\nu_D=\nu_0 b/c.
$$

$b$ is the Gaussian 1/e velocity width; it is $\sqrt{2}$ times the
one-dimensional Gaussian RMS. For radiative damping rate $\Gamma_d$,

$$
x=(\nu-\nu_c)/\Delta\nu_D,\quad a=\Gamma_d/(4\pi\Delta\nu_D),
\qquad
\phi_\nu=\frac{\operatorname{Re}w(x+ia)}{\sqrt{\pi}\Delta\nu_D}.
$$

The normalized Voigt function $w$ is the Faddeeva function and

$$
\kappa_\nu^{\rm bb}=\frac{\pi e^2}{m_ec}f_{lu}
 (n_l-n_u g_l/g_u)\phi_\nu.
$$

Natural damping is obtained from pinned WGFA downward radiative rates
of both levels; pressure broadening is not calculated. Supported level
densities must be explicit, or ground-state occupation declared. Actual
transition identities and oscillator strengths are pinned; a single
strongest component is not an unresolved doublet. The accepted moving
bound-bound direct solver uses first-order Doppler shifts with
$|v|,b\leq0.01c$, BF opacity in the lab frame, and threshold/core/wing
spectral refinement. No relativistic transport or resonant redistribution
is implied.

For continuum-relative direct absorption, $I/I_c=\exp(-\tau_{\rm bb})$
with $\tau_{\rm bb}$ summed over overlapping line components. The finite
window equivalent width is

$$
W_E=\sum_g (1-e^{-\tau_{{\rm bb},g}})\Delta E_g,\qquad
W_\lambda=\sum_g(1-e^{-\tau_{{\rm bb},g}})\Delta\lambda_g.
$$

Use actual nonuniform bin widths and converge core, wings and window.
Saturated absorption is not proportional to column density.

## Emission, emergent spectra, PV diagrams and moments

Angle-integrated emissivity $\epsilon_g$ is energy per volume per time
per group; isotropic $j_g=\epsilon_g/(4\pi)$. In a homogeneous segment,

$$
I_{g,\rm out}=I_{g,\rm in}e^{-\tau_g}
 + \frac{\epsilon_g\Delta s}{4\pi}\frac{1-e^{-\tau_g}}{\tau_g}.
$$

Here $\tau_g=(\kappa_g^{\rm bf}+\kappa_g^{\rm bb})\Delta s$ for
the formal solver. Use expm1 and the analytic zero-opacity limit;
the thick constant-source limit is $j_g/\kappa_g$. The integrated BHW
33-line projections specifically use line-center BF observer attenuation;
selected direct absorption spectra separately include BB extinction.
Do not combine the direct central beam and extended stellar/plasma source
as though both were the same boundary intensity.

For a line, intrinsic power is $L=\sum_i\epsilon_i V_i$.
The escaped directional power per solid angle is integrated over projected
pixel area; $L_{\rm iso}=4\pi\,dL/d\Omega$ is isotropic-equivalent, not
actual angle-integrated escaping power. At distance $D$, flux is
$(dL/d\Omega)/D^2$. Thermal profiles are deposited in velocity bins with
power weights. With luminosity weights $w_i$ and recession velocity $v_i$,

$$
M_0=\sum_i w_i,\quad M_1=\frac{\sum_i w_i v_i}{M_0},\quad
\sigma_v^2=\frac{\sum_i w_i[(v_i-M_1)^2+k_BT_i/m]}{M_0}.
$$

The BHW compact products retain analytic moments, tails and unprofiled
power, rather than truncating a moment calculation at a display limit.
PV diagrams integrate along a transverse slit and divide by actual
retained-position and velocity bin widths. The generic finite-window
observer cube uses bin-center moments instead. Geometric coverage equals
known eligible volume divided by geometric volume; it cannot establish
all atomic coefficients are qualified. Separate unsupported, unavailable,
approximate and calculated-zero contributions; do not fill gray masks
with zero just to obtain a smooth map.

## Interpreting accepted BlackHoleWeather products

The frozen v0.6.9 M12.9.7 reference used the 20,447,232-cell native BHW
snapshot, but conserved phase-specific moments onto the bounded emission
mesh. Define cold $T<10^4$ K, warm $10^4\leq T\leq10^8$ K, hot
$T>10^8$ K. For each phase $p$ use

$$
T_p=\frac{\sum_{i\in p}m_iT_i}{\sum_{i\in p}m_i},\qquad
\boldsymbol v_p=\frac{\sum_{i\in p}m_i\boldsymbol v_i}{\sum_{i\in p}m_i}.
$$

These are phase boundaries governing the calculation pathway, **not
temperature coverage restrictions** imposed on the output. Warm PIE uses
the prepared branch rates; cold/hot CIE use the extended rate policy and
explicit coefficient recoveries. The historical reference started from
$32^3$ adaptive leaves; each octant split adds seven leaves, so 14,043
splits give $32768+7\times14043=131069$ leaves.

For observer attenuation of a homogeneous emitting interval, the
dimensionless escaping fraction used in the Technical Development Record is

$$
a=e^{-\tau_{\rm fore}}\frac{1-e^{-\tau_{\rm cell}}}{\tau_{\rm cell}},
\qquad a\rightarrow e^{-\tau_{\rm fore}}\quad
(\tau_{\rm cell}\rightarrow0).
$$

In the newer independently refined shielding, integrate the corresponding
piecewise formal contribution across each intersected shielding interval.
This preserves order and avoids assuming one shielding center represents
the entire emitter. For a Gaussian thermal profile with centroid $v_i$
and one-dimensional width $\sigma_i=\sqrt{k_BT_i/m}$, the fraction in
nonuniform velocity bin $[v_k,v_{k+1}]$ is

$$
p_{ik}=\frac{1}{2}\left[
\operatorname{erf}\left(\frac{v_{k+1}-v_i}{\sqrt{2}\sigma_i}\right)
-\operatorname{erf}\left(\frac{v_k-v_i}{\sqrt{2}\sigma_i}\right)\right].
$$

The workstation recession sign is minus the velocity component toward
the observer. Retain out-of-window tails and separately unprofiled power
(above 0.05c in the accepted BHW reference), with closure

$$
L_{\rm emergent}=\sum_k L_k+L_{\rm tails}+L_{\rm unprofiled}.
$$

Compare all 33 intrinsic luminosities with
$\Delta_L=100(L_A/L_U-1)$ percent and normalized profiles using total
variation $\mathrm{TV}=\tfrac12\sum_k|p_{A,k}-p_{U,k}|$.
This compares power distributions; a global profile agreement does not
prove pixelwise map or moment agreement. The following original
workstation figures are reproduced from the M12.9.7 Technical Development
Record with their original rendering and labels.

```{figure} ../generated/rt_reference/m1297-uniform-SXV_z.png
:width: 90%

S XV z, Uniform64 (v0.6.9): intrinsic slices, emergent projections and known geometric coverage. Former jet-core unavailable regions are evaluated by the extended rate/line policy, not erased by plotting.
```

```{figure} ../generated/rt_reference/m1297-adaptive-SXV_z.png
:width: 90%

S XV z, Adaptive32/64 (v0.6.9): archived same-source reference. Intrinsic luminosity shift -0.0081%, approximate recovery power fraction 2.14e-10, normalized profile TV 0.5582%. Qualitative morphology is not independent pixelwise parity.
```

```{figure} ../generated/rt_reference/m1297-uniform-FeXXVI_Lyalpha1_kinematics.png
:width: 90%

Fe XXVI Ly-alpha1, Uniform64 (v0.6.9): archived PV and velocity moments. Velocity scales and masks are those of the workstation products.
```

```{figure} ../generated/rt_reference/m1297-adaptive-FeXXVI_Lyalpha1_kinematics.png
:width: 90%

Fe XXVI Ly-alpha1, Adaptive32/64 (v0.6.9): intrinsic luminosity shift -0.0044%, approximate recovery power fraction 1.8464%, normalized profile TV 0.0018%. Approximate recovery power is not total approximate population contribution.
```

The common v0.6.9 shield used 512 leaves and 486 groups; both geometries
had 99.996948% known geometric coverage and the 99 directional profile
budgets closed to 2.88e-15. This reference is distinct from the v0.6.10
integrated calculation with 4096 shielding leaves, 934 actual groups and
99.9755859% known geometry. The latter U64/A64/A128 wall times are
205.50/159.98/185.17 s. Its A128 O III and Fe XXVI sensitivity remains
unresolved; neither set of figures establishes spatial convergence.
The hydro outputs and full pixel arrays are available from the author
rather than shipped in the public repository.

## Radial RT1D, scattering and radiative force

In spherical radial transfer, march photon and energy luminosities
through ordered shells with the same exponential attenuation. Flux
at radius $r$ is the surviving luminosity divided by $4\pi r^2$.
The superwind reference evaluates H/He/O coupled fixed-T PIE and archives
ten-element fixed populations separately, compares to an independent
RT1D march on identical inputs, and reports radial profiles. Native inner
prefixes of 32/64/128 shells have different outer radii; a common-domain
convergence experiment would be different.

The separately qualified static plane-parallel elastic solver distinguishes
true absorption $\alpha_a$, electron scattering $\alpha_e$ and resonant
scattering $\alpha_r$. For discrete angular ordinates $\mu_j$ and
Gauss--Legendre weights $w_j$ summing to two, its source is

$$
\mu_j\partial_z I_{j,g}=-(\alpha_a+\alpha_e+\alpha_r)I_{j,g}
+\epsilon_g/(4\pi)
+\frac{\alpha_e}{2}\sum_k w_k P^e_{jk}\bar I_{k,g}
+\frac{\alpha_r}{2}\sum_k w_k P^r_{jk}\bar I_{k,g}.
$$

Isotropic and unpolarized dipole phase functions are normalized to
$\sum_j w_jP_{jk}/2=1$ with zero axial first moment. Ordered formal sweeps
and ordinary source iteration use exact segment mean intensities.
Scattering is elastic within an observer group; different AMR columns
are not coupled. There is no full 3D diffuse transport.

For the direct beam, the first-interaction force density assigned to
mechanism $p$ in a segment is

$$
\boldsymbol f_p=\frac{F_{\rm in}(1-e^{-\tau})}{c\Delta s}
\frac{\alpha_p}{\sum_p\alpha_p}\hat{\boldsymbol n}.
$$

This has units dyn/cm3. Divide by physical mass density to obtain
acceleration. Scattered-out energy is not gas heating, and the beam-only
force must not be added to the full slab force for the same photons.
Neither of these scoped reference solvers models frequency redistribution
or hydrodynamic back-reaction.

## Native execution, validation and remaining limitations

The consolidated C++17/OpenMP library handles fused columns/rates,
dyadic rays, formal transfer, local residuals, interpolation and angular
sweeps. Python coordinates input provenance, MPI cyclic ownership,
geometry, maps and checkpoint/restart. Optimize by conserving ray geometry,
sparse opacity, bounded batches, and single-thread BLAS; MPI/OpenMP
matched workload and restart parity are not maximum full-application
speed or a complete production distributed tree. See Appendix A for
native module responsibilities.

Validate independently: volume/mass/momentum, path lengths and columns,
photon/energy moment closure, ionic normalization and charge neutrality,
local stationary residual, spectral refinement/EW, spatial maps and
profile marginals, angular quadrature, MPI/OpenMP parity and input hashes.
Global production-scale spatial and angular convergence are not established.
The frozen M12.10.1 and M12.10.2 NOT_MET gates remain. M12.10.8 uses
934 groups, 4096 shared shield leaves, U64/A64/A128 emission; O III and Fe
XXVI remain sensitive to resolution. Si XIV/S XVI interpolation,
endpoint and mixed Fe recovery are explicitly approximate, and cold
forbidden-line recovery was exercised only by fixtures. No arbitrary
temperature cutoff is a substitute for explicit atomic-rate support.
The production roadmap next targets rank-local self-consistent fixed-T
PIE/CIE and native-scale resources; diffuse/reprocessed radiation and
resonant redistribution remain later developments.

For running the two applications, see the integrated RT guide and
`examples/run_bhw_rt.py` / `examples/run_superwind_rt.py`.
