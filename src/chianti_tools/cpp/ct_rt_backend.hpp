/* chianti-tools M12.1 native RT contract, GPL-3.0-only.
 * Standalone C ABI: no Python, Athena, HDF5 or Kokkos dependencies.
 * ABI 1 provides layout validation and electron-density evaluation for
 * supplied, normalized fractions. It does NOT solve ionization or transport.
 * All buffers are caller-owned, contiguous, nonoverlapping and valid for
 * the declared lengths; no pointers are retained. Real quantities use
 * IEEE binary64, indices use fixed-width integers. No exceptions cross ABI.
 */
#ifndef CT_RT_BACKEND_HPP
#define CT_RT_BACKEND_HPP
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
/* Return codes for calls (not cell status): 0 success, 1 invalid dimensions,
 * pointers, layout or abundance, 2 unsupported thread count/configuration.
 * Cells with invalid state are individually flagged, not silently repaired. */
enum ct_rt_result { CT_RT_OK=0, CT_RT_INVALID_ARGUMENT=1, CT_RT_THREADS=2 };
enum ct_rt_cell_status { CT_RT_CELL_OK=0, CT_RT_CELL_BAD_DENSITY=1,
    CT_RT_CELL_BAD_FRACTION=2, CT_RT_CELL_BAD_NORMALIZATION=3,
    CT_RT_CELL_OVERFLOW=4 };
int ct_rt_abi_version(void);
int ct_rt_openmp_version(void);
/* Atomic numbers strictly increasing, H first, maximum Z=118.
 * For each element, all q=0,...,Z are present; nstage=sum(Z+1). */
int ct_rt_validate_layout(int64_t nelem, int64_t nstage, const int32_t* z);
/* abundance[nelem] = n_Z/n_H, hydrogen exactly 1; nH[ncell] in cm^-3.
 * fraction[ncell,nstage] in row-major charge order, element-wise normalized
 * within 1e-10 absolute. ne[ncell] in cm^-3, status[ncell].
 * Invalid cells get quiet NaN in ne; no fraction clipping/renormalization.
 * Result is electron contribution from the supplied elements ONLY.
 * ncell>0; threads=1 for serial builds, 1..1024 for OpenMP builds.
 * On invalid call (nonzero return), output arrays are not modified.
 */
int ct_rt_electron_density(int64_t ncell, int64_t nelem, int64_t nstage,
    const int32_t* z, const double* abundance, const double* nH,
    const double* fraction, double* ne, int32_t* status, int32_t threads);
/* Additive ABI 1 extension. Call spectral_version to discover support.
 * Matrix layout [stage,group] for kernels, [cell,stage] for fractions/rates,
 * [cell,group] for intensity/opacity. Code 3 = nonfinite numerical result;
 * outputs invalid on nonzero return. Primary kinetic energy is not net heat.
 */
int ct_rt_spectral_version(void);
int ct_rt_verner(int64_t n,const double* energy,const double* params,int32_t kind,int32_t l,double* sigma);
int ct_rt_opacity(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* abundance,const double* nh,const double* fraction,const double* sigma,double* opacity,int32_t threads);
int ct_rt_spectral_rates(int64_t nc,int64_t ns,int64_t ng,const double* phi,const double* sigma,const double* excess,double* rate,double* primary,int32_t threads);
int ct_rt_volume_rates(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* abundance,const double* nh,const double* fraction,const double* phi,const double* sigma,const double* excess,double* absorption,double* primary,int32_t threads);
/* Optional angle-integrated energy intensity [erg cm^-2 s^-1/group],
 * edges[ng+1] in eV. lower[stage,group] = primary excess kernel at group
 * lower edge, holding sigma fixed at its midpoint value. Same units as excess.
 * First-moment evaluation improves near-threshold heating without SED tables.
 */
int ct_rt_spectral_moment_rates(int64_t nc,int64_t ns,int64_t ng,const double* phi,const double* energy,const double* edges,const double* sigma,const double* lower,double* rate,double* primary,int32_t threads);
int ct_rt_volume_moment_rates(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* abundance,const double* nh,const double* fraction,const double* phi,const double* energy,const double* edges,const double* sigma,const double* lower,double* absorption,double* primary,int32_t threads);
/* M12.4 additive extension: supplied rates, fixed temperature, charge neutrality.
 * c[ cell,stage ] electron-impact coefficient q->q+1 [cm^3/s];
 * r[ cell,stage ] recombination q->q-1 [cm^3/s], positive for q>0;
 * g[ cell,stage ] adjacent photoionization [1/s], zero at bare stages.
 * jump[ cell,njump ] explicitly supplied nonadjacent upward rates [1/s];
 * lo/hi are packed stage indices of the same element. No CX or secondary
 * energy partition assumed. Vacuum not supported. Status 1 density,
 * 2 invalid rates, 3 no supported positive root, 4 nonrepresentable ne.
 * Dark branch selects conventional CIE with density cancelling analytically.
 */
int ct_rt_equilibrium_version(void);
int ct_rt_equilibrium(int64_t nc,int64_t nelem,int64_t ns,const int32_t* z,
    const double* a,const double* nh,const double* c,const double* r,const double* g,
    int64_t nj,const int32_t* lo,const int32_t* hi,const double* jump,double tol,
    double* f,double* ne,double* charge_error,int32_t* iterations,int32_t* status,int32_t threads);
/* Coupled charge exchange, with explicit two-body coefficients [cm^3/s]
 * cx[ncell,nreaction]. recomb and ionize index the initial ionic stages
 * of two distinct elements. Recombining stage goes down by one, ionizing
 * stage goes up by one. Damped fixed-point iteration; residual is maximum
 * per-element L1 stationarity / total transition activity, not a charge error.
 * Cell status 5 nonconvergence, 6 allocation failure. No silently accepted
 * fallback solution. A unique root is not asserted for a nonlinear network.
 */
int ct_rt_cx_equilibrium(int64_t nc,int64_t nel,int64_t ns,const int32_t* z,
    const double* a,const double* nh,const double* c,const double* r,const double* g,
    int64_t nj,const int32_t* lo,const int32_t* hi,const double* jump,
    int64_t nr,const int32_t* recomb,const int32_t* ionize,const double* cx,
    double tol,double damping,int32_t maxiter,double* f,double* ne,double* residual,
    int32_t* iterations,int32_t* status,int32_t threads);
/* M12.5k.5 additive cooling ABI, fixed H He C N O Ne Mg Si S Fe layout.
 * nt>=2; t[nt], c[nt,112,6], m/g[nt,112] uint8 masks.
 * mc/gc[nt-1,112] contain first binary64 right-branch temperature for
 * changed intervals; NaN denotes an unqualified transition. Unchanged
 * intervals ignore the cutoff. Caller prepares from qualified predicates.
 * method 0 linear, 1 log-linear, 2 log-log. No extrapolation.
 * All buffers contiguous, nonoverlapping, caller owned, correctly sized.
 * nc>0, ab[10], f[nc,112], p[nc,6], ne/total[nc]. Both optional
 * dynamic mask outputs [nc,112] must be NULL or both non-NULL.
 * Outputs invalid on any nonzero return; 3 invalid cell or policy/result.
 * No provenance verification in C ABI; caller must verify table first.
 */
int ct_rt_cooling_version(void);
int ct_rt_cooling_coefficients(int64_t nt,const double*t,const double*c,
    const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,
    int32_t method,double x,double*out,uint8_t*mo,uint8_t*go);
int ct_rt_cooling_evaluate(int64_t nt,const double*t,const double*c,
    const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,
    int32_t method,int64_t nc,const double*temp,const double*nh,
    const double*ab,const double*f,double*ne,double*p,double*total,
    uint8_t*mo,uint8_t*go,int32_t threads);
/* M12.5k.6 additive ABI. prepare owns copies of all k.5 table buffers and
 * validates guard transitions. Caller verifies provenance, extents, and no
 * aliasing. Destroy once after all evaluations end (NULL is safe). Concurrent
 * read-only calls with separate outputs allowed. ne/total[nc]; no process or
 * dynamic-mask output. Nonzero return invalidates outputs; 4 allocation error.
 */
int ct_rt_cooling_total_version(void);
int ct_rt_cooling_prepare(int64_t nt,const double*t,const double*c,
    const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,
    int32_t method,void** handle);
/* Owned object and vector capacity bytes; excludes allocator overhead. */
uint64_t ct_rt_cooling_prepared_bytes(const void* handle);
void ct_rt_cooling_destroy(void* handle);
int ct_rt_cooling_total(void* handle,int64_t nc,const double*temp,
    const double*nh,const double*ab,const double*f,double*ne,double*total,
    int32_t threads);
#ifdef __cplusplus
}
#endif
#endif
