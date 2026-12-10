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
#ifdef __cplusplus
}
#endif
#endif
