#include "ct_rt_fused.hpp"
// Accepted static slab sweep, not frequency redistribution. q and factor
// arrays are already prepared, preserving existing angular quadrature.
extern "C" int ct_rt_scatter_sweep(CTI na,CTI n,CTI ng,const double* mu,const double* d,
    const double* t,const double* atten,const double* phi,const double* beta,const double* source,
    const double* left,const double* right,double* faces,double* avg,int threads){
    if(na<1||n<0||ng<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI j=0;j<na*ng;++j){
        CTI a=j/ng,g=j%ng;bool pos=mu[a]>0;
        CTI b=a*(n+1)*ng+g;double cur=pos?left[j]:right[j];
        faces[b+(pos?0:n)*ng]=cur;
        for(CTI s=0;s<n;++s){
            CTI x=pos?s:n-1-s,k=(a*n+x)*ng+g;
            double emit=source[k]*d[a*n+x];
            double tr=t[k]>700&&cur>0?std::exp(std::log(cur)-t[k]):cur*atten[k];
            avg[k]=cur*phi[k]+emit*beta[k];
            cur=tr+emit*phi[k];faces[b+(pos?x+1:x)*ng]=cur;
            if(!ct_pos(cur)||!ct_pos(avg[k]))bad=1;
        }
    }
    return bad?2:0;
}
