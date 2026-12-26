// M12.10.7b: declaration-only AMR/fused RT C ABI.
// Buffers caller-owned, contiguous; see Python wrappers for shape checks.
// Preserve the original exported symbols and argument types. Nonzero
// return invalidates results; no retention of caller-owned pointers.
#ifndef CT_RT_AMR_HPP
#define CT_RT_AMR_HPP
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif
int ct_rt_amr_version(void);
int ct_rt_amr_threads(int t);
int ct_rt_amr_count(int n,int64_t nl,int64_t nr,const int32_t* loc,const double* lo,
                        const double* hi,const double* o,const double* pts,int64_t* counts,int threads);
int ct_rt_amr_fill(int n,int64_t nl,int64_t nr,const int32_t* loc,const double* lo,
                       const double* hi,const double* o,const double* pts,const int64_t* off,
                       int64_t ns,int32_t* rows,double* ds,int threads);
int ct_rt_amr_columns(int64_t nr,int64_t nl,int64_t ni,int64_t ns,const int64_t* off,const int32_t* rows,
                         const double* ds,const double* density,double* col,int threads);
int ct_rt_amr_tau(int64_t nr,int64_t ni,int64_t ng,int64_t nrun,int64_t nz,const int64_t* ionoff,const int64_t* runoff,
                     const int32_t* start,const double* val,const double* col,double* tau,int threads);
int ct_rt_fused_version(void);
int ct_rt_fused_transport(int64_t first,int64_t last,int64_t nr,int64_t nl,int64_t ni,int64_t ng,int64_t nb,
    const int64_t* off,const int32_t* rows,const double* ds,const double* density,
    const int64_t* io,const int64_t* ro,const int32_t* st,const double* val,
    const int64_t* bi,const int64_t* br,const int32_t* bs,const double* bv,
    const double* incident_q,const double* incident_e,const double* area,
    double* scratch,double* rate,double* closure,double* tauout,double* qout,double* eout,
    int spectra,int threads);
int ct_rt_pie_residual(int64_t nc,int64_t ns,int64_t nel,int64_t nj,const int64_t* offsets,
    const int32_t* jl,const int32_t* jh,const int32_t* je,const double* fractions,
    const double* ne,const double* c,const double* r,const double* photo,const double* jumps,
    long double* scratch,double* residual,int threads);
int ct_rt_prepared_balance(int64_t nt,int64_t ns,int64_t nc,const double* nodes,const double* ln,
    const double* table,const double* logs,const uint8_t* tr,const double* temp,
    double* c,double* r,int threads);
int ct_rt_formal_path(int64_t n,int64_t g,const double* tau,const double* incident,
    const double* emitted,int has_emission,double* outgoing,double* removed,double* closure,int threads);
int ct_rt_voigt_args(int64_t n,int64_t g,const double* edges,const double* mid,
    const double* center,const double* width,double damping_f,double* z,int threads);
int ct_rt_voigt_scale(int64_t n,int64_t g,const double* z,const double* density,const double* width,
    double strength,double* out,int threads);
int ct_rt_emergent_march(int64_t n,int64_t nc,int64_t ng,const double* tau,const uint8_t* ok,
    const double* emitted,const double* incident,double* cur,double* absorbed,int threads);
int ct_rt_bvh_paths(int64_t nr,int64_t nn,int64_t nl,const double* bounds,const int64_t* meta,
    const int64_t* leafrows,const double* lo,const double* hi,const int64_t* ids,const double* rays,
    int64_t cap,const int64_t* offsets,int64_t* counts,int64_t* outrows,double* enters,double* exits,
    int64_t* stats,int fill,int threads);
int ct_rt_scatter_sweep(int64_t na,int64_t n,int64_t ng,const double* mu,const double* d,
    const double* t,const double* atten,const double* phi,const double* beta,const double* source,
    const double* left,const double* right,double* faces,double* avg,int threads);
#ifdef __cplusplus
}
#endif
#endif
