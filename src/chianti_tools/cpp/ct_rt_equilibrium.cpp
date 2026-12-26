/* M12.4: low-density, supplied-rate equilibrium, GPL-3.0-only.
 * Stationary level-crossing equations, log-domain normalization and charge
 * neutrality. All upward multi-electron channels are explicitly supplied;
 * no inference of Auger branching from the total absorption rate.
 */
#include "ct_rt_backend.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
constexpr double neginf=-std::numeric_limits<double>::infinity();
constexpr double quiet_nan=std::numeric_limits<double>::quiet_NaN();
double logpos(double a) { return a==0 ? neginf : std::log(a); }
double logadd(double a,double b) {
    if (a==neginf) return b;
    if (b==neginf) return a;
    const double m=std::max(a,b);
    return m+std::log1p(std::exp(std::min(a,b)-m));
}
bool valid(double x) {return std::isfinite(x)&&x>=0;}
// For fixed electron density, every boundary has zero net probability flux.
// Downward moves are adjacent. Upward jumps can cross multiple boundaries.
// Unnormalized weights w[0]=1; accumulate contributions in log space.
double fractions(int64_t nelem,const int32_t* z,const double* a,
    const double* c,const double* r,const double* g,int64_t nj,
    const int32_t* lo,const int32_t* hi,const double* jump,double logne,double* out,
    const double* external_down=nullptr) {
    double logcharge=neginf;
    int64_t off=0;
    for (int64_t e=0;e<nelem;++e) {
        const int32_t n=z[e];
        std::array<double,119> w{},cross{};
        cross.fill(neginf);
        w[0]=0.;
        double norm=0.;
        for (int32_t q=0;q<n;++q) {
            // Divide the upward rate by ne before adding to the collisional rate.
            const double logup=logadd(logpos(c[off+q]),logpos(g[off+q])-logne);
            cross[q]=logadd(cross[q],w[q]+logup);
            for (int64_t j=0;j<nj;++j) if (lo[j]==off+q && jump[j]>0.) {
                const double f=w[q]+std::log(jump[j])-logne;
                for (int64_t k=q;k<hi[j]-off;++k) cross[k]=logadd(cross[k],f);
            }
            const double logdown=external_down?logadd(std::log(r[off+q+1]),logpos(external_down[off+q+1])-logne):std::log(r[off+q+1]);
            w[q+1]=cross[q]-logdown;
            norm=logadd(norm,w[q+1]);
        }
        for (int32_t q=0;q<=n;++q) {
            const double logf=w[q]-norm;
            if (out) out[off+q]=std::exp(logf);
            if (q>0 && a[e]>0.) logcharge=logadd(logcharge,std::log(a[e])+std::log(double(q))+logf);
        }
        off+=n+1;
    }
    return logcharge;
}
}
extern "C" int ct_rt_equilibrium_version(void) {return 1;}
extern "C" int ct_rt_equilibrium(int64_t nc,int64_t nelem,int64_t ns,
    const int32_t* z,const double* a,const double* nh,const double* c,
    const double* r,const double* g,int64_t nj,const int32_t* lo,const int32_t* hi,
    const double* jump,double tol,double* f,double* ne,double* charge_error,
    int32_t* iterations,int32_t* status,int32_t threads) {
    if (ct_rt_validate_layout(nelem,ns,z)!=0 || nc<1 || nj<0 || !a || !nh || !c || !r || !g ||
        !f || !ne || !charge_error || !iterations || !status || (nj && (!lo||!hi||!jump)) ||
        !(tol>=1e-13 && tol<=1e-4) || !std::isfinite(tol) || a[0]!=1. ||
        nc>std::numeric_limits<std::ptrdiff_t>::max()/int64_t(sizeof(double))/ns ||
        (nj && nc>std::numeric_limits<std::ptrdiff_t>::max()/int64_t(sizeof(double))/nj)) return CT_RT_INVALID_ARGUMENT;
    if (threads<1 || threads>1024 || (!ct_rt_openmp_version() && threads!=1)) return CT_RT_THREADS;
    double xmax=0.; int64_t off=0;
    for(int64_t e=0;e<nelem;++e) {
        if (!valid(a[e])) return CT_RT_INVALID_ARGUMENT;
        xmax+=z[e]*a[e]; off+=z[e]+1;
    }
    if (!std::isfinite(xmax)) return CT_RT_INVALID_ARGUMENT;
    for(int64_t j=0;j<nj;++j) {
        if(lo[j]<0 || hi[j]<=lo[j]+1 || hi[j]>=ns) return CT_RT_INVALID_ARGUMENT;
        bool ok=false; off=0;
        for(int64_t e=0;e<nelem;++e) {
            if(lo[j]>=off && hi[j]<off+z[e]+1) ok=true;
            off+=z[e]+1;
        }
        if(!ok) return CT_RT_INVALID_ARGUMENT;
    }
    const double logmax=std::log(xmax);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for(int64_t i=0;i<nc;++i) {
        double* row=f+i*ns;
        const double *ci=c+i*ns,*ri=r+i*ns,*gi=g+i*ns,*ji=nj?jump+i*nj:nullptr;
        int32_t code=0, niter=0;
        bool dark=true, charged_driver=false;
        if (!std::isfinite(nh[i]) || nh[i]<=0.) code=1;
        int64_t start=0;
        for(int64_t e=0;e<nelem && !code;++e) {
            for(int32_t q=0;q<=z[e];++q) {
                const int64_t k=start+q;
                if(!valid(ci[k])||!valid(ri[k])||!valid(gi[k])||(q==0?ri[k]!=0.:ri[k]<=0.) ||
                   (q==z[e] && (ci[k]!=0. || gi[k]!=0.))) {code=2;break;}
                if(gi[k]>0.) dark=false;
                if(q==0 && a[e]>0. && (ci[k]>0.||gi[k]>0.)) charged_driver=true;
            }
            start+=z[e]+1;
        }
        for(int64_t j=0;j<nj && !code;++j) {
            if(!valid(ji[j])) {code=2;break;}
            if(ji[j]>0.) {
                dark=false;
                start=0;
                for(int64_t e=0;e<nelem;++e) {
                    if(lo[j]==start && a[e]>0.) charged_driver=true;
                    start+=z[e]+1;
                }
            }
        }
        double value=quiet_nan,error=quiet_nan;
        if(!code) {
            const double lnh=std::log(nh[i]);
            if(dark) {
                // Conventional positive-electron CIE branch; density cancels.
                double lq=fractions(nelem,z,a,ci,ri,gi,nj,lo,hi,ji,0.,row);
                value=lq==neginf?0.:std::exp(lnh+lq);
                error=0.;
                if(lq!=neginf && value==0.) code=4;
            } else if(!charged_driver) {
                // No source reaches a charged state in any populated element.
                // Trace-ion radiation with ne=0 does not have the supported
                // positive-electron stationary solution. Do not invent a seed.
                code=3;
            } else {
                // For photo + electron-impact upward and electron recombination
                // downward, bracket the positive root in log(ne/nH). A dense
                // plasma does not require arbitrary absolute density floors.
                double high=logmax, low=logmax-1.;
                double fl=fractions(nelem,z,a,ci,ri,gi,nj,lo,hi,ji,lnh+low,nullptr)-low;
                for(int k=0;k<16 && fl<0.;++k) {
                    low=logmax-2.*(logmax-low);
                    fl=fractions(nelem,z,a,ci,ri,gi,nj,lo,hi,ji,lnh+low,nullptr)-low;
                }
                if(!(fl>=0.)) code=3;
                if(!code) {
                    for(niter=1;niter<=128;++niter) {
                        const double mid=low+(high-low)*.5;
                        const double res=fractions(nelem,z,a,ci,ri,gi,nj,lo,hi,ji,lnh+mid,nullptr)-mid;
                        if(res>0.) low=mid; else high=mid;
                        if(high-low<=tol || (mid==low && mid==high)) break;
                    }
                    const double mid=low+(high-low)*.5;
                    const double lq=fractions(nelem,z,a,ci,ri,gi,nj,lo,hi,ji,lnh+mid,row);
                    value=std::exp(lnh+mid);
                    error=std::abs(std::expm1(lq-mid));
                    if(niter>128 || !std::isfinite(error) || error>10.*tol) code=3;
                    if(value==0.) code=4;
                }
            }
            if(!std::isfinite(value) && !code) code=4;
        }
        if(code) {std::fill(row,row+ns,quiet_nan);value=quiet_nan;error=quiet_nan;}
        ne[i]=value; charge_error[i]=error; iterations[i]=niter; status[i]=code;
    }
    return CT_RT_OK;
}

namespace {
// Maximum per-element normalized stationary residual. Long double is used
// solely to reduce overflow/underflow in diagnostic event-flux products.
double stationarity(int64_t nel,const int32_t* z,const double* f,
    const double* c,const double* r,const double* up,const double* down,
    double ne,int64_t nj,const int32_t* lo,const int32_t* hi,const double* jrate) {
    int64_t off=0;double result=0.;
    for(int64_t e=0;e<nel;++e) {
        std::array<long double,119> net{}; long double activity=0.;
        for(int q=0;q<z[e];++q) {
            const int64_t k=off+q;
            long double u=static_cast<long double>(f[k])*(static_cast<long double>(ne)*c[k]+up[k]);
            long double d=static_cast<long double>(f[k+1])*(static_cast<long double>(ne)*r[k+1]+down[k+1]);
            net[q]+=d-u;net[q+1]+=u-d;activity+=u+d;
        }
        for(int64_t j=0;j<nj;++j) if(lo[j]>=off && hi[j]<off+z[e]+1) {
            long double v=static_cast<long double>(f[lo[j]])*jrate[j];
            net[lo[j]-off]-=v;net[hi[j]-off]+=v;activity+=v;
        }
        long double residual=0.;for(int q=0;q<=z[e];++q) residual+=std::abs(net[q]);
        if(!std::isfinite(residual)||!std::isfinite(activity)) return std::numeric_limits<double>::infinity();
        if(activity>0.) result=std::max(result,static_cast<double>(residual/activity));
        off+=z[e]+1;
    }
    return result;
}
}
extern "C" int ct_rt_cx_equilibrium(int64_t nc,int64_t nel,int64_t ns,
    const int32_t* z,const double* a,const double* nh,const double* c,const double* r,const double* g,
    int64_t nj,const int32_t* lo,const int32_t* hi,const double* jump,
    int64_t nr,const int32_t* recomb,const int32_t* ionize,const double* cx,
    double tol,double damping,int32_t maxiter,double* f,double* ne,double* residual,
    int32_t* iterations,int32_t* status,int32_t threads) {
    // A reaction transfers one electron between DISTINCT elements: initial
    // recomb stage q>0 goes down, initial ionize stage p<Z goes up. Both
    // species receive their partner-density-weighted frequency. This exactly
    // conserves total ionic charge for the CX event itself.
    if(ct_rt_validate_layout(nel,ns,z)!=0 || nr<1 || nc<1 || !recomb||!ionize||!cx ||
       nc>std::numeric_limits<std::ptrdiff_t>::max()/int64_t(sizeof(double))/nr ||
       !(damping>0. && damping<=1.) || maxiter<1 || maxiter>100000 ||
       !(tol>=1e-13 && tol<=1e-4)) return CT_RT_INVALID_ARGUMENT;
    try {
        std::vector<int32_t> owner(ns),charge(ns);
        int64_t k=0;
        for(int32_t e=0;e<nel;++e) for(int32_t q=0;q<=z[e];++q,++k) {owner[k]=e;charge[k]=q;}
        for(int64_t j=0;j<nr;++j) {
            const int32_t b=recomb[j],d=ionize[j];
            if(b<0||d<0||b>=ns||d>=ns||owner[b]==owner[d]||charge[b]<=0||charge[d]>=z[owner[d]]) return CT_RT_INVALID_ARGUMENT;
        }
        // Start at the no-CX charge-neutral solution. No arbitrary electron seed.
        int rc=ct_rt_equilibrium(nc,nel,ns,z,a,nh,c,r,g,nj,lo,hi,jump,std::max(1e-13,tol*.01),f,ne,residual,iterations,status,threads);
        if(rc) return rc;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
        for(int64_t i=0;i<nc;++i) {
            if(status[i]) continue;
            double* row=f+i*ns;
            const double *ci=c+i*ns,*ri=r+i*ns,*gi=g+i*ns,*ji=nj?jump+i*nj:nullptr,*ki=cx+i*nr;
            int code=0;bool any=false;
            for(int64_t j=0;j<nr;++j) {if(!valid(ki[j])) code=2;any=any||ki[j]>0.;}
            try {
                std::vector<double> up(ns),down(ns),next(ns);
                for(int step=1;!code && step<=maxiter;++step) {
                    iterations[i]=step;
                    long double xe=0.;
                    for(int64_t v=0;v<ns;++v) xe+=static_cast<long double>(a[owner[v]])*charge[v]*row[v];
                    const double density=static_cast<double>(xe*nh[i]);
                    if(!std::isfinite(density)) {code=4;break;}
                    ne[i]=density;
                    std::copy(gi,gi+ns,up.begin());std::fill(down.begin(),down.end(),0.);
                    for(int64_t j=0;j<nr;++j) if(ki[j]>0.) {
                        const int32_t b=recomb[j],d=ionize[j];
                        long double scale=static_cast<long double>(ki[j])*nh[i];
                        down[b]+=static_cast<double>(scale*a[owner[d]]*row[d]);
                        up[d]+=static_cast<double>(scale*a[owner[b]]*row[b]);
                    }
                    for(int64_t v=0;v<ns;++v) if(!valid(up[v])||!valid(down[v])) {code=4;break;}
                    if(code) break;
                    const double res=stationarity(nel,z,row,ci,ri,up.data(),down.data(),density,nj,lo,hi,ji);
                    residual[i]=res;
                    if(res<=tol) break;
                    if(!(density>0.) || !any || step==maxiter) {code=5;break;}
                    fractions(nel,z,a,ci,ri,up.data(),nj,lo,hi,ji,std::log(density),next.data(),down.data());
                    int64_t off=0;
                    for(int64_t e=0;e<nel;++e) {
                        double sum=0.;
                        for(int q=0;q<=z[e];++q) {const int64_t v=off+q;row[v]=(1-damping)*row[v]+damping*next[v];sum+=row[v];}
                        if(!std::isfinite(sum)||sum<=0.) {code=5;break;}
                        // Normalize roundoff only, not physical failures.
                        for(int q=0;q<=z[e];++q) row[off+q]/=sum;
                        off+=z[e]+1;
                    }
                }
            } catch(...) {code=6;}
            if(code) {std::fill(row,row+ns,quiet_nan);ne[i]=quiet_nan;residual[i]=quiet_nan;status[i]=code;}
        }
        return CT_RT_OK;
    } catch(...) {return CT_RT_INVALID_ARGUMENT;}
}

// Full RT builds expose the optional AMR rate helpers; core rt ABI unchanged.
#ifdef CT_RT_AMR_FUSED
#include "ct_rt_fused.hpp"
// Prepared bounded log interpolation. RR and DR interpolated independently;
// positive TR columns replace their sum, never add. Exact nodes retained.
extern "C" int ct_rt_prepared_balance(CTI nt,CTI ns,CTI nc,const double* nodes,const double* ln,
    const double* table,const double* logs,const uint8_t* tr,const double* temp,
    double* c,double* r,int threads) {
    if(nt<2||ns<1||nc<0||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=0;i<nc;++i){
        double t=temp[i];if(!std::isfinite(t)||t<nodes[0]||t>nodes[nt-1]){bad=1;continue;}
        CTI k=std::min(nt-2,CTI(std::upper_bound(nodes,nodes+nt,t)-nodes)-1);
        double w=(std::log(t)-ln[k])/(ln[k+1]-ln[k]);
        for(CTI j=0;j<ns;++j){
            auto interp=[&](CTI p){
                CTI a=(p*nt+k)*ns+j,b=a+ns;
                double x=table[a],y=table[b];
                if(t==nodes[k])return x;
                if(t==nodes[k+1])return y;
                return x>0&&y>0?std::exp((1-w)*logs[a]+w*logs[b]):(1-w)*x+w*y;
            };
            double x=interp(0),y=tr[j]?interp(3):interp(1)+interp(2);
            c[i*ns+j]=x;r[i*ns+j]=y;
            if(!ct_pos(x)||!ct_pos(y))bad=1;
        }
    }
    return bad?2:0;
}

// Independent batched stationarity residual, direct adjacent + supplied
// upward jumps ONLY. Long double matches the diagnostic reference.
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

#endif // CT_RT_AMR_FUSED
