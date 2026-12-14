/* M12.6g additive standalone C ABI, GPL-3.0-only.
 * Direct outward spherical absorption, fixed group opacity, IEEE binary64.
 * No atomic lookup, emission, scattering, species partition or hydro.
 */
#ifndef CT_RT_RADIAL_HPP
#define CT_RT_RADIAL_HPP
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
enum ct_radial_status { CT_RADIAL_OK=0, CT_RADIAL_ARGUMENT=1,
    CT_RADIAL_THREADS=2, CT_RADIAL_NUMERICAL=3 };
typedef struct ct_radial_input { const double* data; uint64_t size; } ct_radial_input;
typedef struct ct_radial_buffer { double* data; uint64_t size; } ct_radial_buffer;
/* Optional buffers have data=NULL,size=0; requested buffers must have exact
 * lengths. All input/output memory regions must be disjoint and live until
 * return. Caller owns buffers; no allocation or retained pointers.
 * Face [ns+1,ng], shell [ns,ng] row major; group vectors [ng].
 * Luminosities are photons/s (Q) and erg/s (L), mean flux per cm^2.
 * absorbed_fraction is the sum of shell absorption / incident (zero for
 * empty groups); closure = escaped/incident + absorbed_fraction - 1.
 * Optional L input enables independent energy moment; require no L outputs
 * when absent. Full diagnostics optional, escaped/fraction/closure required
 * for every supplied moment. Optical depths are dimensionless.
 * Argument/geometry/tau and thread errors leave buffers unchanged;
 * numerical output error invalidates ALL outputs (do not commit).
 * With disjoint buffers concurrent calls are supported. Independent groups
 * parallel, shells causal; threads=1 serial, 1..1024 OpenMP.
 */
typedef struct ct_radial_moment {
    ct_radial_buffer face, absorbed, mean_flux, escaped, absorbed_fraction, closure;
} ct_radial_moment;
typedef struct ct_radial_output {
    ct_radial_buffer width, volume, tau;
    ct_radial_moment photon, energy;
} ct_radial_output;
int ct_rt_radial_version(void);
int ct_rt_radial_march(int64_t ns, int64_t ng, ct_radial_input faces_cm,
    ct_radial_input opacity_cm1, ct_radial_input incident_photons_s,
    ct_radial_input incident_erg_s, const ct_radial_output* out, int32_t threads);
#ifdef __cplusplus
}
#endif
#endif
