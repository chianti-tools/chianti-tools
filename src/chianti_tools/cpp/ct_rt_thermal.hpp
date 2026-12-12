/* M12.5k.9 additive C ABI, GPL-3.0-only. No Python/hydro dependency.
 * Fixed-density, fixed-fraction, fixed heat-capacity source step in CGS.
 * Caller owns all cell buffers. No aliases; correctly sized contiguous arrays.
 * Shared immutable context: concurrent calls with disjoint outputs permitted;
 * destroy only after all calls finish. Never update hydro on failed cells.
 */
#ifndef CT_RT_THERMAL_HPP
#define CT_RT_THERMAL_HPP
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
enum ct_thermal_status {
    CT_THERMAL_SUCCESS=0, CT_THERMAL_BAD_STATE=1,
    CT_THERMAL_OUTSIDE=2, CT_THERMAL_STEP_LIMIT=3,
    CT_THERMAL_NUMERICAL=4
};
typedef struct ct_thermal_options {
    double floor_K, rtol, atol_K, max_fractional_step;
    int32_t max_trials;
} ct_thermal_options;
typedef struct ct_thermal_cell {
    double temperature_K, hydrogen_density_cm3, heat_capacity_erg_cm3_K,
           heating_erg_cm3_s, dt_s;
} ct_thermal_cell;
typedef struct ct_thermal_result {
    double temperature_K, electron_density_cm3, cooling_initial_erg_cm3_s,
           cooling_final_erg_cm3_s, heating_energy_erg_cm3,
           cooling_energy_erg_cm3, floor_energy_erg_cm3,
           thermal_delta_erg_cm3;
    int32_t accepted_steps, rejected_steps, status;
} ct_thermal_result;
/* ABI 1; call returns 0 on a valid dispatch, individual results status otherwise.
 * Return 1 bad call, 2 unsupported threads, 3 failed load/identity, 4 allocation.
 * Failed cells: all double outputs NaN, counters zero; do not commit any update.
 * No energy extrapolation. Initial T must be >= floor and within table domain.
 * dt>=0; nH>=0; CV>0; heating>=0; all finite. T floor explicitly projected
 * with nonnegative floor energy in discrete energy ledger:
 * delta = heat - cooling + floor. No upper clamp.
 */
int ct_rt_thermal_version(void);
int ct_rt_thermal_load_accepted(const char* path,void** handle);
/* Explicit unqualified in-memory table constructor for tests/general callers.
 * Same buffer contract as ct_rt_cooling_prepare; hardwired log-log. No provenance.
 */
int ct_rt_thermal_prepare(int64_t nt,const double*t,const double*c,
    const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,void** handle);
void ct_rt_thermal_destroy(void* handle);
uint64_t ct_rt_thermal_owned_bytes(const void* handle);
int ct_rt_thermal_is_accepted(const void* handle);
int ct_rt_thermal_bounds(const void* handle,double* lower_K,double* upper_K);
/* Rates for batch (same fixed charge fractions). Per-cell statuses; no heating
 * or integration. A failed cell yields NaN outputs; call errors leave outputs unchanged.
 */
int ct_rt_thermal_rates(const void* handle,int64_t nc,const double* temperature_K,
    const double* nH,const double* abundance,const double* fractions,
    double* ne,double* cooling,int32_t* status,int32_t threads);
/* abundance[10], fractions[nc,112] charge order H He C N O Ne Mg Si S Fe.
 * Per-cell dt, CV and heating. CV = du/dT for fixed density/composition,
 * supplied by caller; no EOS reconstruction or ionization energy update.
 */
int ct_rt_thermal_step(const void* handle,int64_t nc,const double* abundance,
    const double* fractions,const ct_thermal_cell* cells,
    const ct_thermal_options* options,ct_thermal_result* result,int32_t threads);
#ifdef __cplusplus
}
#include <stdexcept>
#include <utility>
namespace ct {
class ThermalTable {
    void* handle_=nullptr;
public:
    explicit ThermalTable(const char* path) {
        if(ct_rt_thermal_load_accepted(path,&handle_)) throw std::runtime_error("accepted thermal table load failed");
    }
    ~ThermalTable(){ct_rt_thermal_destroy(handle_);}
    ThermalTable(const ThermalTable&)=delete;
    ThermalTable& operator=(const ThermalTable&)=delete;
    ThermalTable(ThermalTable&& other) noexcept:handle_(std::exchange(other.handle_,nullptr)){}
    ThermalTable& operator=(ThermalTable&& other) noexcept {
        if(this!=&other){ct_rt_thermal_destroy(handle_);handle_=std::exchange(other.handle_,nullptr);}return *this;
    }
    const void* get() const noexcept{return handle_;}
};
}
#endif
#endif
