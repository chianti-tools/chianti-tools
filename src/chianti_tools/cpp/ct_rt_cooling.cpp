/* M12.5k.5: fused warm six-process cooling, GPL-3.0-only.
 * No Python dependency. Guard cutoffs describe the first binary64 temperature
 * on the right branch, prepared from the qualified policy predicates.
 */
#include "ct_rt_backend.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
constexpr int NI=112, NP=6, NE=10;
constexpr int Z[NE]={1,2,6,7,8,10,12,14,16,26};
struct Table {
    int64_t n; const double *t,*c; const uint8_t *m,*g; const double *mc,*gc;
    int method;
    bool valid() const {
        if(n<2 || n>INT64_MAX/(NI*NP) || !t||!c||!m||!g||!mc||!gc||method<0||method>2) return false;
        for(int64_t i=0;i<n;++i) if(!std::isfinite(t[i])||t[i]<1e4||t[i]>1e8||(i&&t[i]<=t[i-1])) return false;
        for(int64_t i=0;i<n*NI*NP;++i) if(!std::isfinite(c[i])||c[i]<0) return false;
        for(int64_t i=0;i<n*NI;++i) if(m[i]>1||g[i]>1) return false;
        return true;
    }
    bool locate(double x,int64_t &lo,int64_t &hi,double &w) const {
        if(!std::isfinite(x)||x<t[0]||x>t[n-1]) return false;
        hi=std::lower_bound(t,t+n,x)-t;
        if(t[hi]==x){lo=hi;w=0;return true;}
        lo=hi-1;
        w=method==0?(x-t[lo])/(t[hi]-t[lo]):std::log1p((x-t[lo])/t[lo])/std::log1p((t[hi]-t[lo])/t[lo]);
        w=std::clamp(w,0.,1.);return true;
    }
    bool ion(double x,int64_t lo,int64_t hi,double w,int j,double *v,uint8_t &mm,uint8_t &gg) const {
        const auto a=lo*NI+j,b=hi*NI+j;
        mm=m[a];gg=g[a];
        if(lo==hi){std::copy_n(c+a*NP,NP,v);return true;}
        for(int k=0;k<NP;++k){const double l=c[a*NP+k],r=c[b*NP+k];
            v[k]=(method==2&&l>0&&r>0)?std::exp((1-w)*std::log(l)+w*std::log(r)):(1-w)*l+w*r;
        }
        for(int k=0;k<2;++k){const auto mask=k?g:m; const auto cut=k?gc:mc;
            if(mask[a]!=mask[b]){
                const double boundary=cut[a];
                if(!std::isfinite(boundary)||boundary<=t[lo]||boundary>t[hi]||(t[hi]-t[lo])/t[lo]>3e-10) return false;
                const bool right=x>=boundary;v[k?5:3]=c[(right?b:a)*NP+(k?5:3)];
                (k?gg:mm)=mask[right?b:a];
            }
        }
        for(int k=0;k<NP;++k)if(!std::isfinite(v[k])||v[k]<0)return false;
        return true;
    }
};
}
extern "C" int ct_rt_cooling_version(){return 1;}
extern "C" int ct_rt_cooling_coefficients(int64_t nt,const double*t,const double*c,const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,int32_t method,double x,double*out,uint8_t*mo,uint8_t*go){
    const Table tab{nt,t,c,m,g,mc,gc,method};int64_t lo,hi;double w;
    if(!out||!mo||!go||!tab.valid()||!tab.locate(x,lo,hi,w))return 1;
    for(int j=0;j<NI;++j)if(!tab.ion(x,lo,hi,w,j,out+j*NP,mo[j],go[j]))return 3;
    return 0;
}
extern "C" int ct_rt_cooling_evaluate(int64_t nt,const double*t,const double*c,const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,int32_t method,int64_t nc,const double*temp,const double*nh,const double*ab,const double*f,double*ne,double*p,double*total,uint8_t*mo,uint8_t*go,int32_t threads){
    const Table tab{nt,t,c,m,g,mc,gc,method};
    if(nc<1||nc>INT64_MAX/NI||!temp||!nh||!ab||!f||!ne||!p||!total||((mo==nullptr)!=(go==nullptr))||!tab.valid()||ab[0]!=1)return 1;
    for(int e=0;e<NE;++e)if(!std::isfinite(ab[e])||ab[e]<0)return 1;
    if(threads<1||threads>1024)return 2;
#ifndef _OPENMP
    if(threads!=1)return 2;
#endif
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t i=0;i<nc;++i){
        int64_t lo,hi;double w;
        if(!std::isfinite(nh[i])||nh[i]<0||!tab.locate(temp[i],lo,hi,w)){bad=1;continue;}
        double electron=0,acc[NP]={};int j=0;bool valid=true;
        for(int e=0;e<NE&&valid;++e){double norm=0;
            for(int q=0;q<=Z[e];++q,++j){const double frac=f[i*NI+j];
                if(!std::isfinite(frac)||frac<0||frac>1){valid=false;break;}
                norm+=frac;const double weight=ab[e]*frac;electron+=weight*q;
                double v[NP];uint8_t mm,gg;
                if(!tab.ion(temp[i],lo,hi,w,j,v,mm,gg)){valid=false;break;}
                for(int k=0;k<NP;++k)acc[k]+=weight*v[k];
                if(mo){mo[i*NI+j]=mm;go[i*NI+j]=gg;}
            }
            if(std::abs(norm-1)>1e-10)valid=false;
        }
        if(!valid){bad=1;continue;}
        ne[i]=nh[i]*electron;double sum=0;
        if(!std::isfinite(ne[i])){bad=1;continue;}
        for(int k=0;k<NP;++k){const double v=(acc[k]*nh[i])*ne[i];p[i*NP+k]=v;sum+=v;if(!std::isfinite(v)||v<0)valid=false;}
        total[i]=sum;if(!valid||!std::isfinite(sum))bad=1;
    }
    return bad?3:0;
}
