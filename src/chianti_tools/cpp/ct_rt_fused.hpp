// M12.10.7a additive internal helpers. IEEE binary64, no fast-math.
#ifndef CT_RT_FUSED_HPP
#define CT_RT_FUSED_HPP
#include "ct_rt_amr.hpp"
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
using CTI=int64_t;
inline bool ct_threads(int t) {
#ifdef _OPENMP
    return t>=1 && t<=1024;
#else
    return t==1;
#endif
}
inline int ct_tid() {
#ifdef _OPENMP
    return omp_get_thread_num();
#else
    return 0;
#endif
}
inline double ct_transmit(double x,double t) {
    return t>700. && x>0. ? std::exp(std::log(x)-t) : x*std::exp(-t);
}
inline double ct_phi(double t) {return t==0.?1.:-std::expm1(-t)/t;}
inline double ct_one_minus_phi(double t,double p) {
    return t<1e-3?t*(.5+t*(-1./6+t*(1./24-t/120))):1-p;
}
inline bool ct_pos(double x) {return std::isfinite(x)&&x>=0.;}
#endif
