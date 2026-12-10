/* M12.1: native interface foundation, not yet an RT solver. GPL-3.0-only. */
#include "ct_rt_backend.hpp"
#include <cmath>
#include <cstddef>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559,
              "ct_rt ABI requires IEEE binary64");
extern "C" int ct_rt_abi_version(void) { return 1; }
extern "C" int ct_rt_openmp_version(void) {
#ifdef _OPENMP
    return _OPENMP;
#else
    return 0;
#endif
}
extern "C" int ct_rt_validate_layout(int64_t nelem, int64_t nstage, const int32_t* z) {
    if (!z || nelem<1 || nelem>118 || nstage<2 || z[0]!=1) return CT_RT_INVALID_ARGUMENT;
    int64_t total=0;
    for (int64_t e=0; e<nelem; ++e) {
        if (z[e]<1 || z[e]>118 || (e && z[e]<=z[e-1])) return CT_RT_INVALID_ARGUMENT;
        total += z[e]+1;
    }
    return total==nstage ? CT_RT_OK : CT_RT_INVALID_ARGUMENT;
}
extern "C" int ct_rt_electron_density(int64_t ncell, int64_t nelem, int64_t nstage,
    const int32_t* z, const double* abundance, const double* nH,
    const double* fraction, double* ne, int32_t* status, int32_t threads) {
    if (ct_rt_validate_layout(nelem,nstage,z)!=CT_RT_OK || !abundance || !nH ||
        !fraction || !ne || !status || ncell<1 ||
        static_cast<uint64_t>(ncell)>static_cast<uint64_t>(std::numeric_limits<std::ptrdiff_t>::max())/sizeof(double)/static_cast<uint64_t>(nstage))
        return CT_RT_INVALID_ARGUMENT;
    if (abundance[0]!=1.0) return CT_RT_INVALID_ARGUMENT;
    for (int64_t e=0; e<nelem; ++e)
        if (!std::isfinite(abundance[e]) || abundance[e]<0.0) return CT_RT_INVALID_ARGUMENT;
    if (threads<1 || threads>1024 || (ct_rt_openmp_version()==0 && threads!=1)) return CT_RT_THREADS;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for (int64_t i=0; i<ncell; ++i) {
        double charge=0.0;
        int32_t code=CT_RT_CELL_OK;
        if (!std::isfinite(nH[i]) || nH[i]<0.0) code=CT_RT_CELL_BAD_DENSITY;
        int64_t offset=0;
        for (int64_t e=0; e<nelem && code==CT_RT_CELL_OK; ++e) {
            double sum=0.0, qsum=0.0;
            for (int32_t q=0; q<=z[e]; ++q) {
                const double f=fraction[i*nstage+offset+q];
                if (!std::isfinite(f) || f<0.0 || f>1.0) {code=CT_RT_CELL_BAD_FRACTION; break;}
                sum+=f; qsum+=q*f;
            }
            if (code!=CT_RT_CELL_OK) break;
            if (std::abs(sum-1.0)>1e-10) {code=CT_RT_CELL_BAD_NORMALIZATION; break;}
            charge+=abundance[e]*qsum;
            offset+=z[e]+1;
        }
        double value=nH[i]*charge;
        if (code==CT_RT_CELL_OK && !std::isfinite(value)) code=CT_RT_CELL_OVERFLOW;
        ne[i]=code==CT_RT_CELL_OK ? value : std::numeric_limits<double>::quiet_NaN();
        status[i]=code;
    }
    return CT_RT_OK;
}
