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

### Optically thin and optically thick direct transfer

For prescribed emissivity $j_\nu$ per unit solid angle and extinction coefficient $\kappa_\nu$ in cm$^{-1}$, the time-independent direct transfer equation is

$$
\frac{dI_\nu}{ds}=j_\nu-\kappa_\nu I_\nu,\qquad
\tau_\nu(s)=\int_0^s\kappa_\nu(s')\,ds'.
$$

The continuous formal solution (no scattering source unless explicitly supplied) is

$$
I_\nu(s)=I_\nu(0)e^{-\tau_\nu(s)}
+\int_0^s j_\nu(s') e^{-[\tau_\nu(s)-\tau_\nu(s')]}\,ds'.
$$

Define $t_i=\kappa_{\nu,i}\Delta s_i$ and $\varphi(t)=(1-e^{-t})/t$, with $\varphi(0)=1$. For a homogeneous leaf:

$$
I_{i+1}=I_i e^{-t_i}+j_i\Delta s_i\varphi(t_i)
=I_i e^{-t_i}+S_i(1-e^{-t_i}),\quad S_i=j_i/\kappa_i.
$$

The source-function form requires nonzero opacity. As $t_i\to0$, $I_{i+1}\to I_i+j_i\Delta s_i$; as $t_i\gg1$ at fixed nonzero source function, the incident beam is suppressed and $I_{i+1}\to S_i$. Numerically use $-\operatorname{expm1}(-t_i)$ and the series $\varphi(t)=1-t/2+t^2/6-\cdots$ to avoid cancellation. The ray ledger separately records intrinsic production $P_i=j_i\Delta s_i$, absorption of entering radiation $A_i^{\rm in}=I_i(1-e^{-t_i})$, and absorption of locally produced emission $A_i^{\rm loc}=P_i[1-\varphi(t_i)]$:

$$
I_0+\sum_iP_i=I_{\rm out}+\sum_i(A_i^{\rm in}+A_i^{\rm loc}).
$$

Unsupported opacity or emission is propagated as incomplete, rather than set to zero. These exact piecewise-constant solutions were the starting point for optically thick fixtures, not evidence of an optically thick native-scale plasma solution.

For an isotropic central source with luminosity density $L_\nu$, a directly illuminated cell at radius $r$ has

$$
F_\nu^{\rm thin} = \frac{L_\nu}{4\pi r^2},\qquad
F_\nu^{\rm direct}=\frac{L_\nu}{4\pi r^2}e^{-\tau_\nu}.
$$

With abundance $A_Z=n_Z/n_{\rm H}$ and ionic fraction $f_{Z,q}$, the bound-free column and optical depth are

$$
N_{Z,q}=\sum_i\Delta s_i n_{{\rm H},i}A_Zf_{Z,q,i},
\qquad \tau_\nu^{\rm bf}=\sum_{Z,q}N_{Z,q}\sigma_{Z,q}(\nu).
$$

The **general direct extinction** also admits bound-bound opacity: $\tau_\nu=\int(\kappa_\nu^{\rm bf}+\kappa_\nu^{\rm bb})ds$. The center-ray population feedback implemented here uses BF opacity; moving BB extinction is not yet fed into those population iterations. Geometric dilution must not be confused with true absorption.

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

### Continuous photoionization and nonlinear convergence

For a supported subshell with threshold $\nu_{Z,q,s}$, the continuum photoionization rate is

$$
\Gamma_{Z,q,s}=\int_{\nu_{Z,q,s}}^{\infty}
\frac{F_\nu\sigma_{Z,q,s}(\nu)}{h\nu}\,d\nu
\simeq\sum_g \Phi_g\sigma_{Z,q,s,g},
\quad \Phi_g=\frac{Q_g e^{-\tau_g}}{4\pi r^2}.
$$

For the supported rate network, write the net fractional event rate and independent stationarity diagnostic as

$$
B_{Z,q}=\sum_{p\ne q}f_{Z,p}R_{p\to q}
-f_{Z,q}\sum_{p\ne q}R_{q\to p},\qquad
a_Z=\sum_p f_{Z,p}\sum_{q\ne p}R_{p\to q},
$$
$$
r=\max_Z\frac{\sum_q|B_{Z,q}|}{a_Z}.
$$

Zero activity has zero residual in the implementation, but is not evidence of unique physically supported populations. The combined CIE/PIE network retains electron-impact processes in illuminated gas. CIE is recovered when the external photoionizing contributions vanish. The application phase partition, not a general solution of simultaneous PIE/CIE at every native cell, is documented separately.

At iterate $k$, the packed fractions $f^{(k)}$ determine ionic columns, opacity and attenuated radiation; solve the local equilibrium under that field for candidate $f^*$. Apply $f^{(k+1)}=(1-\omega)f^{(k)}+\omega f^*$ ($0<\omega\leq1$, default 0.6 in the general solver). Monitor

$$
d_k=\max_{i,Z,q}\frac{|f^*_{i,Z,q}-f^{(k)}_{i,Z,q}|}
{\max(f^*_{i,Z,q},f^{(k)}_{i,Z,q},10^{-14})}.
$$

Return the current consistent state only when both $d_k$ and the reaction residual of the current state meet tolerance. MPI distributes ray and equilibrium ownership with collective maxima and population exchange; packed fractions and geometry remain replicated. Checkpoints bind the input signature, next iterate and history. Per-ray photon/energy closure and angular escape quadrature are not a global cell-volume deposition budget. The M12.9.3 serial/MPI restart and cross-owner shielding gates establish this bounded fixed-temperature direct iteration.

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

### Refinement scores and primary energy quadrature

Uniform meshes have $N^3$ leaves ($N=32,64,128$). Adaptive refinement starts with $32^3$ leaves, with each non-overlapping octant split adding seven. A leaf budget limits the selection even when maximum allowed resolution is 128. For a parent with eight potential children $a$ and nonempty phase $p$, define
$S_\rho=\max_p[\max_a\ln\rho_{ap}-\min_a\ln\rho_{ap}]$ and analogously $S_T$ for temperature; absent phases are omitted. Phase variation is $S_f=\sum_p(\max_a f_{ap}^{V}-\min_a f_{ap}^{V})$ where $f_{ap}^{V}=V_{ap}/\sum_p V_{ap}$. The optional emissivity indicator comes from actual frozen equal-volume voxel powers of selected lines, not the newly calculated emission:

$$
S_\epsilon=\max_{\ell,\langle i,j\rangle}
\frac{|P_{\ell i}-P_{\ell j}|}{\max(P_{\ell i},P_{\ell j})},
\qquad S=w_\rho S_\rho+w_T S_T+w_fS_f+w_\epsilon S_\epsilon.
$$

Two zero reference powers contribute zero; maximum neighbor contrast is restricted to coarse levels or inherited by finer levels. Budgeted splits respect the source mask and conservative extensive moment redistribution. The reference-line choices include [O III] 5007, S XV z and Fe XXVI Ly$\alpha_1$. The fixed observer grid and identical shielding isolate changes of emission resolution. The shared central excluded region differs from v0.6.9, so historical comparisons must be separate.

Emission and shielding meshes have separate refinement budgets. The shield supports uniform 8, 16, 32 and adaptive 8/16/32(/64) configurations. Let $\ell_i$ be the largest width of parent $i$ and $d_i\ge1$ the optional child-density enhancement factor. The photon-weighted absorbed fraction and ionic-front jump are

$$
O_i=\frac{\sum_g Q_g[1-\exp(-\kappa_{ig}\ell_i d_i)]}{\sum_gQ_g},
\qquad F_i=\max_{j\in\mathrm{face}(i),Z,q}|f_{i,Z,q}-f_{j,Z,q}|.
$$

The priority is $S_i=\max(O_i/\eta_\tau,F_i/\eta_f)$ with default thresholds $\eta_\tau=0.02$, $\eta_f=0.05$. Scores are dimensionless engineering triggers, not theoretical error estimates. The density factor predicts unresolved opacity using the parent ionic composition, not a converged child state. For an actual split, recompute local coupled populations and rebuild/reuse appropriate ray geometry; checkpoint the refinement stage. In contrast to M12.10.1 inherited shield-center depths, the actual source-to-target emission ray gives

$$
\tau_g(\mathbf x_{\rm em})=\sum_j \Delta s_j(\mathbf x_{\rm em})\kappa_{jg},
\qquad \Phi_g(\mathbf x_{\rm em})=
\frac{Q_g}{4\pi|\mathbf x_{\rm em}-\mathbf o|^2}e^{-\tau_g(\mathbf x_{\rm em})}.
$$

To express the primary excess-energy quadrature, let $E_{g,\mathrm{lo}}$ be the lower edge and $E_s$ the subshell threshold (eV), and let $\sigma_{s,g}$ vanish below threshold. The grouped photoelectron kinetic energy times cross section uses the two-moment expression

$$
K_{s,g}=Q'_g\sigma_{s,g}u_{\rm eV}(E_{g,\rm lo}-E_s)
+\sigma_{s,g}\max[L'_g-Q'_g u_{\rm eV}E_{g,\rm lo},0].
$$

The first term is evaluated for the supported above-threshold part; the precomputed primary-excess kernel sums the shell contributions. Divide by $4\pi r^2$ for local primary energy rate per ion, multiply by ionic number density for volumetric power. This is primary available kinetic energy, not necessarily gas heating; FS10/CX/thermal feedback are separate. Group conservation by construction does not establish accurate rate or spectral quadrature.

For every pilot ray and supported channel $c$ (transmitted/removed photons and energy, ionization and primary kinetic energy), evaluate coarse contribution $a_{c,g}$ and the sum of its two subgroups $b_{c,g}$. The score is

$$
\eta_g=\max_c\frac{|a_{c,g}-b_{c,g}|}
{\max(\sum_h|a_{c,h}|,\sum_h|b_{c,h}|)}.
$$

Both-zero channels contribute zero. A zero-column control is included. Insert SED knots, bisect high-score intervals within budget and compare final spectra on a common union of edges. Refinement seeks to bound accumulated channel errors; no assertion of a rigorous a posteriori global error bound. Large relative changes of tiny removed power may coexist with excellent transmitted-field agreement.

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

### Definitions of the spectroscopic moments and PV normalization

For the kinematic maps define $I(v)$ as intensity density per LOS velocity, or pixel directional power density when using the corresponding archived power convention. The conventional spectroscopic moments are

$$
M_0=\int I(v)\,dv,\qquad
M_1=\frac{\int vI(v)\,dv}{M_0},\qquad
M_2=\left[\frac{\int(v-M_1)^2I(v)\,dv}{M_0}\right]^{1/2}.
$$

$M_0$ is integrated line intensity (or pixel power); $M_1$ is the emission-weighted recession velocity and $M_2$ the standard deviation, not variance or hydrodynamic momentum. For ray direction toward the observer, $v_i=-\mathbf{v}_i\cdot\hat{\mathbf{n}}$, with thermal RMS $s_i=\sqrt{k_BT_i/m_{\rm ion}}$ expressed in the same velocity units. With pixel weights $w_i$ already including attenuation and footprint overlap, the exact Gaussian-bin contribution in $[v_k,v_{k+1}]$ is

$$
P_k=\sum_i \frac{w_i}{2}\left[
\operatorname{erf}\left(\frac{v_{k+1}-v_i}{\sqrt{2}s_i}\right)
-\operatorname{erf}\left(\frac{v_k-v_i}{\sqrt{2}s_i}\right)\right].
$$

The zero-width limit is a bulk histogram. Store four additive sums:
$L=\sum w_i$, $B=\sum w_iv_i$, $C=\sum w_iv_i^2$, $D=\sum w_is_i^2$.
The complete profiled moments follow without channel-center error:

$$
M_0=L,\quad M_1=B/L,\quad
\sigma_{\rm bulk}^2=C/L-(B/L)^2,\quad
\sigma_{\rm th}^2=D/L,\quad M_2=\sqrt{\sigma_{\rm bulk}^2+\sigma_{\rm th}^2}.
$$

For empty pixels the velocity moments are undefined. If $P_{abk}$ is integrated pixel/bin power, a PV diagram retaining coordinate $a$ and integrating a slit over coordinate $b$ uses

$$
\mathrm{PV}_{ak}=\frac{\sum_{b\in\mathrm{slit}}P_{abk}}
{\Delta x_a\Delta v_k},\qquad
p_k=\sum_{a,b}P_{abk}.
$$

For the BHW products, the displayed velocity range does not truncate analytic moments; tails and power from cells not meeting the declared profiling limit (both bulk speed norm and thermal RMS must be below $0.05c$) are separately recorded:
$L_{\rm emergent}=\sum_k p_k+P_{\rm low}+P_{\rm high}+P_{\rm unprofiled}$.
The unprofiled contribution is in total emergent intensity but not in the analytic moments. For the generic M12.9.4 finite-window cube, the code instead computes moments using bin-center velocities and strictly propagates unknown channels. For global binned comparisons assuming uniform in-bin density, use $v_{k,c}^2+(\Delta v_k)^2/12$ for the second raw bin moment, rather than equating binned estimates to the archived analytic pixel moments. These distinctions explain the different qualification products.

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
For constant opacity within spherical shell $i$, with exact volume $V_i$
and radial width $\Delta r_i$, use the finite-volume mean field

$$
\bar\Phi_{ig}=\frac{Q_{ig}^{\rm in}\Delta r_i}{V_i}
\frac{-\operatorname{expm1}(-\tau_{ig})}{\tau_{ig}},\qquad
\tau_{ig}=\kappa_{ig}\Delta r_i.
$$

Use the analytic transparent limit and conserve face luminosities
independently for photon and energy moments. This shell-volume average,
not a center flux, drives the local radial rates. Section 11 of the
user guide derives the species partition and the causal hydrogen shell
balance from this expression, including the historical M12.7a fixture.
The full thermal-root reference is separately scoped.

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

### Radiation angular moments and local conservation

The separate plane-parallel, static reference solver evolves prescribed extinction, not the M12.9.7 production BHW ionic state. In continuous angle notation,

$$
\hat{\mathbf n}\cdot\nabla I_\nu=
- (\alpha_a+\alpha_e+\alpha_r)I_\nu+j_\nu
+\sum_{p=e,r}\alpha_p\int_{4\pi}p_p(\Omega,\Omega')I_\nu(\Omega')d\Omega' .
$$

Here $\int p_p(\Omega,\Omega')d\Omega=1$. For unpolarized isotropic or dipole scattering the outgoing first angular moment vanishes. The discrete slab uses ordinates $\mu_j$ and Gauss--Legendre weights $w_j$ with $\sum_jw_j=2$; define phase matrices $P^p_{jk}$ with $\sum_jw_jP^p_{jk}/2=1$. The implementation uses $P_{jk}=1$ for isotropic scattering and $P_{jk}=\tfrac34[1+\mu_j^2\mu_k^2+\tfrac12(1-\mu_j^2)(1-\mu_k^2)]$ for azimuth-averaged unpolarized dipole scattering. The scattering source and cell-averaged intensity on each slant ray of length $d_j=\Delta z/|\mu_j|$ are
 
$$
q_j=j_0+\sum_{p=e,r}\frac{\alpha_p}{2}\sum_k w_k P^p_{jk}\bar I_k,
\qquad
\bar I_j=I_{j,\rm in}\varphi(t_j)+q_j d_j\beta(t_j),
$$
$$
t_j=\alpha_{\rm tot}d_j,\qquad
\beta(t)=\frac{1-\varphi(t)}{t},\quad\beta(0)=1/2.
$$

Source iteration repeats the ordered formal sweeps until the relative source change passes tolerance. In the slab (per group), the radiation moments are distinct from the line kinematic moments:
 
$$
J_g=\frac12\sum_j w_j\bar I_{j,g},\quad
F_g=2\pi\sum_j w_j\mu_j\bar I_{j,g},\quad
P_g=\frac{2\pi}{c}\sum_j w_j\mu_j^2 I_{j,g}^{\rm face}.
$$

In this zero-first-moment angular model the force per volume is $\mathbf f_p=\alpha_p F_g\hat{\mathbf n}/c$ for each process, summed over the groups (or integrated over frequency for spectral densities). True absorbed power density is $4\pi\alpha_a J_g$. With isotropic intrinsic power density $\epsilon_g$, the local energy and momentum tests are

$$
F_{g,L}-F_{g,R}+(\epsilon_g-4\pi\alpha_a J_g)\Delta z=0,
\qquad P_{g,L}-P_{g,R}-\Delta z\sum_p f_{p,g}=0.
$$

## Hot-plasma rate support and relativistic diagnostics

A finite Maxwellian coefficient or a numerically closed charge chain
is not proof of valid atomic physics at the jet temperature.
The dimensionless electron temperature is
$\theta=k_{\rm B}T_e/(m_ec^2)$; $m_ec^2\simeq511$ keV. At
$10^8$, $10^9$, $10^{10}$ K, $\theta\simeq0.01686$, 0.16864,
1.68637 respectively. The historical M12.4f nonrelativistic investigation
guard was a scoped policy, not a universal validity interval.

The separately qualified finite-window M12.8k.1d.5e.3c.4 diagnostic uses
the Maxwell--Jüttner distribution for kinetic coordinate
$x=E/(k_{\rm B}T_e)$, $\gamma=1+\theta x$, and
$p_*=\sqrt{\gamma^2-1}$:

$$
f(x)=\frac{\gamma p_*e^{-x}}{e^{1/\theta}K_2(1/\theta)},
\qquad v(x)=\frac{cp_*}{\gamma},\qquad
\langle\sigma v\rangle=\int \sigma(E)v(x)f(x)\,dx .
$$

$K_2$ is the modified Bessel function of the second kind. A finite
integration must respect both the cross-section energy range and chosen
thermal window. This relativistic velocity weighting is not itself a
relativistic atomic-structure cross section or a total RR/DR or
ionization coefficient. The partial model and finite energy diagnostics
in the Technical Development Record do not qualify extrapolated total
relativistic rates or self-consistent pair equilibrium. Strict
unsupported and explicitly recovered/approximate contributions remain
separate; original hydro temperatures are never silently replaced.
The M12.10.6 approximate integration uses its own frozen ledger and
support policy, not blanket Maxwell--Jüttner activation.

### Targeted recovery equations (M12.10.6)

The finite-cascade X-ray coefficient recovery samples actual-temperature classical models at nodes, retaining separate coefficient and charge-population provenance. Between positive finite endpoint coefficients $K_0,K_1$ and temperatures $T_0,T_1$, use

$$
w=\frac{\ln(T/T_0)}{\ln(T_1/T_0)},\quad K(T)=\exp[(1-w)\ln K_0+w\ln K_1].
$$

An independent sample $K_m$ at $T_m=\sqrt{T_0T_1}$ must satisfy
$|\sqrt{K_0K_1}/K_m-1|\le0.02$ (default gate). No interpolation bridges a failed midpoint or invalid end; this qualifies a numerical interpolant of the chosen classical model, not new atomic physics.

For the high-temperature mixed Fe stationary adjacent chain, $f_{q+1}/f_q=C_q(T)/\alpha_{q+1}(T)$ with no external photoionization. In the declared interval $10^9<T\le10^{10}$ K use 17 restored analytical links and nine positive finite frozen endpoint pairs; if any required endpoint is missing, retain original whole-element fallback. The numerically stable normalization is

$$
u_0=0,\quad u_q=\sum_{p=0}^{q-1}\ln(C_p/\alpha_{p+1}),\quad
f_q=\frac{e^{u_q}}{\sum_p e^{u_p}}.
$$

Charge normalization and adjacent flux balance are audited, but the remaining frozen links and classical X-ray rates stay approximate. Total RR or DR coefficients are not line-specific Ly$\alpha$ cascade coefficients; neither incomplete relativistic kernels nor unsupported level-resolved recombination are silently promoted.

For N II and S II below the supported collision-strength domain, keep endpoint effective collision strength $\Upsilon_{lu}(T_{\min})$ but use actual kinetic $T$:

$$
q_{lu}=\frac{8.629\times10^{-6}\Upsilon_{lu}}{g_l\sqrt T}
e^{-\Delta E_{lu}/(k_BT)},\qquad
q_{ul}=\frac{8.629\times10^{-6}\Upsilon_{lu}}{g_u\sqrt T}.
$$

Solve the level stationarity equations with collisional upward/downward rates and spontaneous downward $A_{ul}$; normalized level fractions $p_u$ give $\epsilon_{ul}=n_{Z,q}p_u A_{ul}h\nu_{ul}$. Cold ionic populations are not recalculated by this coefficient correction. The cold path was a fixture success but exercised zero volume in the BHW recovery run. Known, approximate, unsupported and invalid statuses remain independent of geometric coverage. Preserve the no-overlap luminosity ledger, identical shielding and reference geometry, and exact atomic identities for absorption and emission transitions.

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
