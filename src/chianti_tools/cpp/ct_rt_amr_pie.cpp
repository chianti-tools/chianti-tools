// Independent batched stationarity residual, direct adjacent + supplied
// upward jumps ONLY. Long double matches the diagnostic reference.
#include "ct_rt_fused.hpp"
extern "C" int ct_rt_pie_residual(CTI nc,CTI ns,CTI nel,CTI nj,const CTI* offsets,
    const int32_t* jl,const int32_t* jh,const int32_t* je,const double* fractions,
    const double* ne,const double* c,const double* r,const double* photo,const double* jumps,
    long double* scratch,double* residual,int threads){
    if(nc<0||ns<1||nel<1||nj<0||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=0;i<nc;++i){
        const double* f=fractions+i*ns;CTI base=i*ns;
        long double* net=scratch+CTI(ct_tid())*(ns+nel);long double* act=net+ns;
        std::fill(net,act+nel,0.L);
        for(CTI e=0;e<nel;++e)for(CTI k=offsets[e];k<offsets[e+1]-1;++k){
            long double u=(long double)f[k]*((long double)ne[i]*c[base+k]+photo[base+k]);
            long double d=(long double)f[k+1]*((long double)ne[i]*r[base+k+1]);
            net[k]+=d-u;net[k+1]+=u-d;act[e]+=u+d;
        }
        for(CTI j=0;j<nj;++j){long double v=(long double)f[jl[j]]*jumps[i*nj+j];net[jl[j]]-=v;net[jh[j]]+=v;act[je[j]]+=v;}
        long double mx=0.;
        for(CTI e=0;e<nel;++e){
            long double v=0;for(CTI k=offsets[e];k<offsets[e+1];++k)v+=std::abs(net[k]);
            if(act[e]>0)v/=act[e];else v=0;
            if(!std::isfinite(v))bad=1;
            mx=std::max(mx,v);
        }
        residual[i]=double(mx);
    }
    return bad?2:0;
}
