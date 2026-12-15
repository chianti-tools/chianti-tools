/* Additive M12.7g fixed-T FS10 native causal solver, GPL-3.0-only. */
#ifndef CT_RT_PIE_G_HPP
#define CT_RT_PIE_G_HPP
#include "ct_rt_radial.hpp"
#ifdef __cplusplus
extern "C" {
#endif
/* Model buffer, binary64, concatenated: Z[nel], abundance[nel],
 * edges[ng+1] in eV, total and adjacent sigma[ns,ng], jump origins and
 * destinations[nj] (packed indices), jump sigma[nj,ng], FS10 x[nx],
 * lower/upper endpoint kernels[ns,ng,1+6*nx] each (primary kinetic,
 * six deposition channels per x node, erg cm2); helium reference scalar.
 * Cell inputs: faces[n+1] cm, nH[n], supplied C and alpha[n,ns],
 * independent incident Q,L[ng]. Result packed per shell:
 * f[ns], ne, heat/volume, residual, charge error, opacity count,
 * density count, log10 opacity/density/charge bounds, outer iterations,
 * opacity[ng]. Finally escaped Q,L[ng]. No hidden floors.
 * All memory owned by caller, non-overlap; failure invalidates output.
 * Scratch cap bounds explicit native work vectors; input/output/model
 * buffers excluded. One causal shell at a time, parallel stage contraction.
 * All buffers exact length. Only FS10 primary (clip-x), no thermal root.
 */
int ct_rt_pie_g_version(void);
int ct_rt_pie_g_solve(int64_t nel,int64_t ns,int64_t ng,int64_t nj,int64_t nx,int64_t n,
 ct_radial_input model,ct_radial_input cells,ct_radial_buffer result,
 uint64_t scratch_cap,int32_t threads);
#ifdef __cplusplus
}
#endif
#endif
