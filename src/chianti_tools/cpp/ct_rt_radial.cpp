#include "ct_rt_radial.hpp"
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
namespace {
constexpr double pi=3.141592653589793238462643383279502884;
struct Region { uintptr_t lo,hi; };
struct Regions {
    Region v[20]; unsigned n=0;
    bool add(const double* p,uint64_t sz,uint64_t want,bool optional) noexcept {
        if(!p) return optional && sz==0;
        if(sz!=want || !sz || sz>SIZE_MAX/sizeof(double) ||
           sz>uint64_t(PTRDIFF_MAX)/sizeof(double)) return false;
        auto lo=reinterpret_cast<uintptr_t>(p);
        if(lo%alignof(double) || sz>(UINTPTR_MAX-lo)/sizeof(double)) return false;
        auto hi=lo+sz*sizeof(double);
        for(unsigned i=0;i<n;++i) if(lo<v[i].hi && v[i].lo<hi) return false;
        if(n>=20) return false;
        v[n++]={lo,hi};return true;
    }
};
bool moment(Regions& r,const ct_radial_moment& m,uint64_t faces,uint64_t cells,uint64_t groups,bool on) noexcept {
    if(!on) return !m.face.data&&!m.face.size&&!m.absorbed.data&&!m.absorbed.size&&
        !m.mean_flux.data&&!m.mean_flux.size&&!m.escaped.data&&!m.escaped.size&&
        !m.absorbed_fraction.data&&!m.absorbed_fraction.size&&!m.closure.data&&!m.closure.size;
    return r.add(m.face.data,m.face.size,faces,true)&&r.add(m.absorbed.data,m.absorbed.size,cells,true)&&
        r.add(m.mean_flux.data,m.mean_flux.size,cells,true)&&r.add(m.escaped.data,m.escaped.size,groups,false)&&
        r.add(m.absorbed_fraction.data,m.absorbed_fraction.size,groups,false)&&r.add(m.closure.data,m.closure.size,groups,false);
}
bool geometry(double lo,double hi,double& dr,double& volume) noexcept {
    if(!std::isfinite(lo)||!std::isfinite(hi)||lo<0||hi<=lo)return false;
    dr=hi-lo;double x=lo/hi;
    volume=((dr*hi)*hi)*((4*pi/3)*(1+x+x*x));
    return std::isfinite(volume)&&volume>0;
}
struct Sum {double v=0,c=0;void add(double x) noexcept {double y=x-c,t=v+y;c=(t-v)-y;v=t;}};
bool step(double& q,double q0,double tau,double frac,double dr,double vol,uint64_t i,uint64_t j,
          uint64_t ng,const ct_radial_moment& m,Sum& sum) noexcept {
    const auto k=i*ng+j;
    double a=q*frac;
    if(m.face.data)m.face.data[k]=q;
    if(m.absorbed.data)m.absorbed.data[k]=a;
    if(m.mean_flux.data){
        double phi=tau>0?frac/tau:1.;
        double flux=(q*phi)*(dr/vol);
        if(!std::isfinite(flux))return false;
        m.mean_flux.data[k]=flux;
    }
    if(q0>0)sum.add(a/q0);
    q=(tau>700 && q>0)?std::exp(std::log(q)-tau):q*std::exp(-tau);
    return std::isfinite(q)&&std::isfinite(a)&&q>=0&&a>=0;
}
void finish(double q,double q0,uint64_t ns,uint64_t ng,uint64_t j,const ct_radial_moment& m,const Sum& s) noexcept {
    if(m.face.data)m.face.data[ns*ng+j]=q;
    m.escaped.data[j]=q;m.absorbed_fraction.data[j]=s.v;
    m.closure.data[j]=q0>0?q/q0+s.v-1:0.;
}
}
extern "C" int ct_rt_radial_version(void){return 1;}
extern "C" int ct_rt_radial_march(int64_t ns0,int64_t ng0,ct_radial_input faces,ct_radial_input opacity,
    ct_radial_input q,ct_radial_input l,const ct_radial_output* out,int32_t threads){
    if(threads<1||threads>1024)return CT_RADIAL_THREADS;
#ifndef _OPENMP
    if(threads!=1)return CT_RADIAL_THREADS;
#endif
    if(!out||ns0<1||ng0<1)return CT_RADIAL_ARGUMENT;
    const uint64_t ns=uint64_t(ns0),ng=uint64_t(ng0);
    if(ns+1>uint64_t(PTRDIFF_MAX)/sizeof(double)/ng)return CT_RADIAL_ARGUMENT;
    const auto nf=(ns+1)*ng,nc=ns*ng;
    // Copy descriptor before writing. The descriptor itself must not alias
    // data buffers (caller contract); all double ranges checked below.
    const ct_radial_output o=*out;
    bool energy=l.data!=nullptr;
    Regions r;
    if(!r.add(faces.data,faces.size,ns+1,false)||!r.add(opacity.data,opacity.size,nc,false)||
       !r.add(q.data,q.size,ng,false)||!r.add(l.data,l.size,ng,true)||
       !r.add(o.width.data,o.width.size,ns,true)||!r.add(o.volume.data,o.volume.size,ns,true)||
       !r.add(o.tau.data,o.tau.size,nc,true)||!moment(r,o.photon,nf,nc,ng,true)||
       !moment(r,o.energy,nf,nc,ng,energy))return CT_RADIAL_ARGUMENT;
    for(uint64_t j=0;j<ng;++j)
        if(!std::isfinite(q.data[j])||q.data[j]<0||
           (energy&&(!std::isfinite(l.data[j])||l.data[j]<0)))return CT_RADIAL_ARGUMENT;
    // Validate entire grid and opacity before modifying any output.
    for(uint64_t i=0;i<ns;++i){
        double dr,vol;
        if(!geometry(faces.data[i],faces.data[i+1],dr,vol))return CT_RADIAL_ARGUMENT;
        for(uint64_t j=0;j<ng;++j){
            double k=opacity.data[i*ng+j],t=k*dr;
            if(!std::isfinite(k)||k<0||!std::isfinite(t)||(k>0&&t==0))return CT_RADIAL_ARGUMENT;
        }
    }
    for(uint64_t i=0;i<ns;++i){
        double dr=0,vol=0;geometry(faces.data[i],faces.data[i+1],dr,vol);
        if(o.width.data)o.width.data[i]=dr;
        if(o.volume.data)o.volume.data[i]=vol;
    }
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(int64_t group=0;group<ng0;++group){
        uint64_t j=uint64_t(group);double q0=q.data[j],qcur=q0,l0=energy?l.data[j]:0,lcur=l0;
        Sum qs,ls;bool ok=true;
        for(uint64_t i=0;i<ns;++i){
            double dr=0,vol=0;geometry(faces.data[i],faces.data[i+1],dr,vol);
            const double tau=opacity.data[i*ng+j]*dr, a=-std::expm1(-tau);
            if(o.tau.data)o.tau.data[i*ng+j]=tau;
            if(!step(qcur,q0,tau,a,dr,vol,i,j,ng,o.photon,qs)){ok=false;break;}
            if(energy&&!step(lcur,l0,tau,a,dr,vol,i,j,ng,o.energy,ls)){ok=false;break;}
        }
        if(!ok){bad=1;continue;}
        finish(qcur,q0,ns,ng,j,o.photon,qs);
        if(energy)finish(lcur,l0,ns,ng,j,o.energy,ls);
    }
    return bad?CT_RADIAL_NUMERICAL:CT_RADIAL_OK;
}
