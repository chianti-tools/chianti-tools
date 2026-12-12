/* M12.5k.6: prepared exact total cooling, GPL-3.0-only.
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
#include <vector>
#include <memory>
namespace {
constexpr int NI=112, NP=6, NE=10;
constexpr int Z[NE]={1,2,6,7,8,10,12,14,16,26};
struct Table {
    int64_t n; const double *t,*c; const uint8_t *m,*g; const double *mc,*gc;
    int method; const double *logs=nullptr; const double *width=nullptr;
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
        w=method==0?(x-t[lo])/(t[hi]-t[lo]):std::log1p((x-t[lo])/t[lo])/(width?width[lo]:std::log1p((t[hi]-t[lo])/t[lo]));
        w=std::clamp(w,0.,1.);return true;
    }
    bool ion(double x,int64_t lo,int64_t hi,double w,int j,double *v,uint8_t &mm,uint8_t &gg) const {
        const auto a=lo*NI+j,b=hi*NI+j;
        mm=m[a];gg=g[a];
        if(lo==hi){std::copy_n(c+a*NP,NP,v);return true;}
        for(int k=0;k<NP;++k){const double l=c[a*NP+k],r=c[b*NP+k];
            v[k]=(method==2&&l>0&&r>0)?std::exp((1-w)*(logs?logs[a*NP+k]:std::log(l))+w*(logs?logs[b*NP+k]:std::log(r))):(1-w)*l+w*r;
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
struct Prepared {
    std::vector<double> t,c,mc,gc,logs,width;
    std::vector<uint8_t> m,g;
    Table tab{};
    uint64_t bytes() const {
        return sizeof(Prepared)+sizeof(double)*(t.capacity()+c.capacity()+mc.capacity()+gc.capacity()+logs.capacity()+width.capacity())+sizeof(uint8_t)*(m.capacity()+g.capacity());
    }
    bool init(const Table& source) {
        if(source.n<2 || uint64_t(source.n)>std::numeric_limits<size_t>::max()/(NI*NP*sizeof(double)) || source.n>INT64_MAX/(NI*NP) || !source.valid())return false;
        const auto n=source.n;
        for(int64_t i=0;i<n-1;++i)for(int j=0;j<NI;++j){
            const auto a=i*NI+j,b=a+NI;
            for(int k=0;k<2;++k){const auto mask=k?source.g:source.m;const auto cut=k?source.gc:source.mc;
                if(mask[a]!=mask[b]&&(!std::isfinite(cut[a])||cut[a]<=source.t[i]||cut[a]>source.t[i+1]||(source.t[i+1]-source.t[i])/source.t[i]>3e-10))return false;
            }
        }
        t.assign(source.t,source.t+n);c.assign(source.c,source.c+n*NI*NP);
        m.assign(source.m,source.m+n*NI);g.assign(source.g,source.g+n*NI);
        mc.assign(source.mc,source.mc+(n-1)*NI);gc.assign(source.gc,source.gc+(n-1)*NI);
        width.resize(n-1);for(int64_t i=0;i<n-1;++i)width[i]=std::log1p((t[i+1]-t[i])/t[i]);
        if(source.method==2){logs.resize(c.size());for(size_t i=0;i<c.size();++i)if(c[i]>0)logs[i]=std::log(c[i]);}
        tab=Table{n,t.data(),c.data(),m.data(),g.data(),mc.data(),gc.data(),source.method,logs.empty()?nullptr:logs.data(),width.data()};
        return true;
    }
};
}
extern "C" int ct_rt_cooling_total_version(){return 1;}
extern "C" int ct_rt_cooling_prepare(int64_t nt,const double*t,const double*c,const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,int32_t method,void** out){
    if(!out)return 1;
    *out=nullptr;
    try {auto p=std::make_unique<Prepared>();if(!p->init(Table{nt,t,c,m,g,mc,gc,method}))return 1;*out=p.release();return 0;}catch(...){return 4;}
}
extern "C" uint64_t ct_rt_cooling_prepared_bytes(const void* handle){return handle?static_cast<const Prepared*>(handle)->bytes():0;}
extern "C" void ct_rt_cooling_destroy(void* handle){delete static_cast<Prepared*>(handle);}
extern "C" int ct_rt_cooling_total(void* handle,int64_t nc,const double*temp,const double*nh,const double*ab,const double*f,double*ne,double*total,int32_t threads){
    if(!handle)return 1;
    const auto& tab=static_cast<const Prepared*>(handle)->tab;
    if(nc<1||nc>INT64_MAX/NI||!temp||!nh||!ab||!f||!ne||!total||ab[0]!=1)return 1;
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
            }
            if(std::abs(norm-1)>1e-10)valid=false;
        }
        if(!valid){bad=1;continue;}
        ne[i]=nh[i]*electron;double sum=0;
        if(!std::isfinite(ne[i])){bad=1;continue;}
        for(int k=0;k<NP;++k){const double v=(acc[k]*nh[i])*ne[i];sum+=v;if(!std::isfinite(v)||v<0)valid=false;}
        total[i]=sum;if(!valid||!std::isfinite(sum))bad=1;
    }
    return bad?3:0;
}
