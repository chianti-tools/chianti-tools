/* M12.3 ground-state photoabsorption kernels. GPL-3.0-only.
 * Verner & Yakovlev 1995 A&AS 109,125; Verner et al. 1996 ApJ 465,487.
 * Cross sections cm^2; primary photoelectron excess-energy kernel erg cm^2.
 * No Auger yields, secondary ionization, or thermalization assumptions here.
 */
#include "ct_rt_backend.hpp"
#include <cmath>
#include <cstddef>
#include <limits>
namespace {
bool valid_size(int64_t a,int64_t b) {
    return a>0 && b>0 && static_cast<uint64_t>(a)<=static_cast<uint64_t>(std::numeric_limits<std::ptrdiff_t>::max())/sizeof(double)/static_cast<uint64_t>(b);
}
bool nonnegative(const double* a,int64_t n) {
    if (!a) return false;
    for(int64_t i=0;i<n;++i) if(!std::isfinite(a[i])||a[i]<0) return false;
    return true;
}
bool valid_threads(int32_t t) {return t>=1 && t<=1024 && (ct_rt_openmp_version()!=0 || t==1);}
bool valid_plasma(int64_t nc,int64_t ne,int64_t ns,const int32_t* z,const double* a,const double* nh,const double* f) {
    if(!valid_size(nc,ns)||ct_rt_validate_layout(ne,ns,z)||!nonnegative(a,ne)||a[0]!=1||!nonnegative(nh,nc)||!nonnegative(f,nc*ns)) return false;
    for(int64_t i=0;i<nc;++i) {
        int64_t s=0;
        for(int64_t e=0;e<ne;++e) {double sum=0; for(int q=0;q<=z[e];++q) {double v=f[i*ns+s++]; if(v>1) return false; sum+=v;} if(std::abs(sum-1)>1e-10) return false;}
    }
    return true;
}
constexpr double ev_erg=1.602176634e-12;
bool valid_moments(int64_t nc,int64_t ng,const double* phi,const double* energy,const double* edges) {
    if(!edges||!nonnegative(phi,nc*ng)||!nonnegative(energy,nc*ng)||!std::isfinite(edges[0])||edges[0]<=0) return false;
    for(int64_t g=0;g<ng;++g) if(!std::isfinite(edges[g+1])||edges[g+1]<=edges[g]||edges[g+1]>1e5) return false;
    for(int64_t i=0;i<nc;++i) for(int64_t g=0;g<ng;++g) {
        const double p=phi[i*ng+g],en=energy[i*ng+g];
        if((p==0)!=(en==0)) return false;
        if(p>0) {const double mean=(en/p)/ev_erg; if(!std::isfinite(mean)||mean<edges[g]*(1-1e-10)||mean>edges[g+1]*(1+1e-10)) return false;}
    }
    return true;
}
double excess_moment(double phi,double energy,double lo,double hi) {
    // Bound only roundoff consistent with the validated moment tolerance.
    const double d=energy-phi*(lo*ev_erg);
    const double upper=phi*((hi-lo)*ev_erg);
    return d<0?0:(d>upper?upper:d);
}
}
extern "C" int ct_rt_spectral_version(void) { return 1; }
extern "C" int ct_rt_verner(int64_t n,const double* energy,const double* p,int32_t kind,int32_t l,double* sigma) {
    // p=[Eth,Emax,E0,sigma0(Mb),ya,P,yw,y0,y1]. V95 ignores y0,y1.
    if(!valid_size(n,1)||!energy||!p||!sigma||(kind!=95&&kind!=96)||l<0||l>3||!nonnegative(p,9)||p[0]<=0||p[1]<p[0]||p[2]<=0||p[4]<=0||p[5]<=0) return 1;
    for(int64_t g=0;g<n;++g) if(!std::isfinite(energy[g])||energy[g]<=0||energy[g]>p[1]) return 1;
    for(int64_t g=0;g<n;++g) {
        const double E=energy[g];
        if(E<p[0]) {sigma[g]=0; continue;}
        const double x=E/p[2]-(kind==96?p[7]:0.0);
        const double y=kind==96?std::hypot(x,p[8]):x;
        const double exponent=0.5*p[5]-5.5-(kind==95?l:0);
        const double shape=(x-1)*(x-1)+p[6]*p[6];
        const double s=shape==0?0:p[3]*1e-18*std::exp(std::log(shape)+exponent*std::log(y)-p[5]*std::log1p(std::sqrt(y/p[4])));
        if(!std::isfinite(s)||s<0) return 3;
        sigma[g]=s;
    }
    return 0;
}
extern "C" int ct_rt_opacity(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* a,const double* nh,const double* f,const double* sigma,double* out,int32_t threads) {
    if(!valid_size(nc,ng)||!valid_size(ns,ng)||!valid_plasma(nc,ne,ns,z,a,nh,f)||!nonnegative(sigma,ns*ng)||!out) return 1;
    if(!valid_threads(threads)) return 2;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i) {
        for(int64_t g=0;g<ng;++g) out[i*ng+g]=0;
        int64_t s=0;
        for(int64_t e=0;e<ne;++e) for(int q=0;q<=z[e];++q,++s) {
            const double density=(nh[i]*f[i*ns+s])*a[e];
            for(int64_t g=0;g<ng;++g) out[i*ng+g]+=density*sigma[s*ng+g];
        }
        for(int64_t g=0;g<ng;++g) if(!std::isfinite(out[i*ng+g])) bad=1;
    }
    return bad?3:0;
}
extern "C" int ct_rt_spectral_rates(int64_t nc,int64_t ns,int64_t ng,const double* phi,const double* sigma,const double* excess,double* rate,double* primary,int32_t threads) {
    if(!valid_size(nc,ns)||!valid_size(nc,ng)||!valid_size(ns,ng)||!nonnegative(phi,nc*ng)||!nonnegative(sigma,ns*ng)||!nonnegative(excess,ns*ng)||!rate||!primary) return 1;
    if(!valid_threads(threads)) return 2;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i) for(int64_t s=0;s<ns;++s) {
        double r=0,h=0;
        for(int64_t g=0;g<ng;++g) {r+=phi[i*ng+g]*sigma[s*ng+g]; h+=phi[i*ng+g]*excess[s*ng+g];}
        rate[i*ns+s]=r; primary[i*ns+s]=h;
        if(!std::isfinite(r)||!std::isfinite(h)) bad=1;
    }
    return bad?3:0;
}

extern "C" int ct_rt_volume_rates(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* a,const double* nh,const double* f,const double* phi,const double* sigma,const double* excess,double* absorption,double* primary,int32_t threads) {
    if(!valid_size(nc,ng)||!valid_size(ns,ng)||!valid_plasma(nc,ne,ns,z,a,nh,f)||!nonnegative(phi,nc*ng)||!nonnegative(sigma,ns*ng)||!nonnegative(excess,ns*ng)||!absorption||!primary) return 1;
    if(!valid_threads(threads)) return 2;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i) {
        double ar=0,ah=0;
        int64_t s=0;
        for(int64_t e=0;e<ne;++e) for(int q=0;q<=z[e];++q,++s) {
            const double density=(nh[i]*f[i*ns+s])*a[e];
            if(density==0) continue;
            double r=0,h=0;
            for(int64_t g=0;g<ng;++g) {r+=phi[i*ng+g]*sigma[s*ng+g]; h+=phi[i*ng+g]*excess[s*ng+g];}
            ar+=density*r; ah+=density*h;
        }
        absorption[i]=ar; primary[i]=ah;
        if(!std::isfinite(ar)||!std::isfinite(ah)) bad=1;
    }
    return bad?3:0;
}

extern "C" int ct_rt_spectral_moment_rates(int64_t nc,int64_t ns,int64_t ng,const double* phi,const double* energy,const double* edges,const double* sigma,const double* lower,double* rate,double* primary,int32_t threads) {
    if(!valid_size(nc,ns)||!valid_size(nc,ng)||!valid_size(ns,ng)||!valid_size(ng+1,1)||!valid_moments(nc,ng,phi,energy,edges)||!nonnegative(sigma,ns*ng)||!nonnegative(lower,ns*ng)||!rate||!primary) return 1;
    if(!valid_threads(threads)) return 2;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i) for(int64_t s=0;s<ns;++s) {
        double r=0,h=0;
        for(int64_t g=0;g<ng;++g) {
            const double p=phi[i*ng+g],d=excess_moment(p,energy[i*ng+g],edges[g],edges[g+1]);
            r+=p*sigma[s*ng+g]; h+=p*lower[s*ng+g]+d*sigma[s*ng+g];
        }
        rate[i*ns+s]=r; primary[i*ns+s]=h;
        if(!std::isfinite(r)||!std::isfinite(h)) bad=1;
    }
    return bad?3:0;
}
extern "C" int ct_rt_volume_moment_rates(int64_t nc,int64_t ne,int64_t ns,int64_t ng,const int32_t* z,const double* a,const double* nh,const double* f,const double* phi,const double* energy,const double* edges,const double* sigma,const double* lower,double* absorption,double* primary,int32_t threads) {
    if(!valid_size(nc,ng)||!valid_size(ns,ng)||!valid_size(ng+1,1)||!valid_plasma(nc,ne,ns,z,a,nh,f)||!valid_moments(nc,ng,phi,energy,edges)||!nonnegative(sigma,ns*ng)||!nonnegative(lower,ns*ng)||!absorption||!primary) return 1;
    if(!valid_threads(threads)) return 2;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i) {
        double ar=0,ah=0;int64_t s=0;
        for(int64_t e=0;e<ne;++e) for(int q=0;q<=z[e];++q,++s) {
            const double density=(nh[i]*f[i*ns+s])*a[e];
            if(density==0) continue;
            double r=0,h=0;
            for(int64_t g=0;g<ng;++g) {
                const double p=phi[i*ng+g],d=excess_moment(p,energy[i*ng+g],edges[g],edges[g+1]);
                r+=p*sigma[s*ng+g]; h+=p*lower[s*ng+g]+d*sigma[s*ng+g];
            }
            ar+=density*r;ah+=density*h;
        }
        absorption[i]=ar;primary[i]=ah;
        if(!std::isfinite(ar)||!std::isfinite(ah)) bad=1;
    }
    return bad?3:0;
}
