#include "ct_rt_fused.hpp"
// Support flags exactly as accepted known-path solver: opacity unknown
// resets known intensity, strict completeness/ledgers remain Python-owned.
extern "C" int ct_rt_emergent_march(CTI n,CTI nc,CTI ng,const double* tau,const uint8_t* ok,
    const double* emitted,const double* incident,double* cur,double* absorbed,int threads){
    if(n<0||nc<1||ng<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI j=0;j<nc*ng;++j){
        CTI g=j%ng;double v=j<ng?incident[g]:0.,a=0.;
        for(CTI i=0;i<n;++i){
            double t=tau[i*ng+g],e=emitted[i*nc*ng+j],p=ct_phi(t);
            a+=v*(-std::expm1(-t))+e*ct_one_minus_phi(t,p);
            v=ok[i*ng+g]?ct_transmit(v,t)+e*p:0.;
        }
        cur[j]=v;absorbed[j]=a;
        if(!ct_pos(v)||!ct_pos(a))bad=1;
    }
    return bad?2:0;
}
