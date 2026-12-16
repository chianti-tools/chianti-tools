// M12.8h.4 independent fixed-hydro-T cells. GPL-3.0-only.
// Accepted equations, tolerances, damping and limits; no thermal/RT evolution.
#include "ct_rt_backend.hpp"
#include <algorithm>
#include <cmath>
#include <vector>
#include <limits>
#include <cstdint>
#ifdef _OPENMP
#include <omp.h>
#endif
extern "C" int ct_rt_h4_equilibrium(int64_t,int64_t,int64_t,const int32_t*,const double*,const double*,const double*,const double*,const double*,int64_t,const int32_t*,const int32_t*,const double*,double,double*,double*,double*,int32_t*,int32_t*,int32_t);
extern "C" int ct_rt_h4_cx_equilibrium(int64_t,int64_t,int64_t,const int32_t*,const double*,const double*,const double*,const double*,const double*,int64_t,const int32_t*,const int32_t*,const double*,int64_t,const int32_t*,const int32_t*,const double*,double,double,int32_t,double*,double*,double*,int32_t*,int32_t*,int32_t);
extern "C" int ct_rt_bhw_h4_version(){return 1;}
// Inputs validated by Python adapter; lengths explicit by shape. Independent status per row.
extern "C" int ct_rt_bhw_h4(int64_t n,int64_t nel,int64_t ns,const int32_t*z,const double*a,
 const double*nh,const double*c,const double*r,const double*d,const double*g,
 int64_t nj,const int32_t*lo,const int32_t*hi,const double*j,
 int64_t nr,const int32_t*rec,const int32_t*ion,const double*cx,
 int64_t nx,const double*x,const double*channels,double y,
 double*f,double*ne,double*stat,double*charge,double*feedback,int32_t*steps,int32_t*status,
 int32_t maxiter,int32_t threads,int32_t schedule,int32_t grain){
 if(n<1||n>8192||ct_rt_validate_layout(nel,ns,z)||nx<2||nx>64||nj<0||nr<0||threads<1||threads>1024||(!ct_rt_openmp_version()&&threads!=1)||schedule<0||schedule>2||grain<1||maxiter<1||maxiter>100||!(y>0))return 1;
 std::vector<int> owner(ns),q(ns),off(nel+1); int k=0;
 for(int e=0;e<nel;e++){off[e]=k;for(int i=0;i<=z[e];i++,k++){owner[k]=e;q[k]=i;}}off[nel]=k;
 auto cell=[&](int64_t i){
  status[i]=1;steps[i]=0;
  try{
   // Workspaces are reused across all cells assigned to a worker.
   thread_local std::vector<double> curr,photo,actual,up,down;
   thread_local std::vector<long double> lu,ld,net,activity;
   curr.assign(ns,0);photo.resize(ns);actual.resize(ns);up.resize(ns);down.resize(ns);
   lu.resize(ns);ld.resize(ns);net.resize(ns);activity.resize(nel);
   const double *ci=c+i*ns,*ri=r+i*ns,*gi=g+i*ns,*ji=nj?j+i*nj:nullptr,*ki=nr?cx+i*nr:nullptr;
   double *fi=f+i*ns;double H=nh[i]; int32_t it=0,code=0; double err=0;
   for(int step=1;step<=maxiter;step++){
    for(int v=0;v<ns;v++)photo[v]=gi[v]+curr[v];
    int rc=nr?ct_rt_h4_cx_equilibrium(1,nel,ns,z,a,&H,ci,ri,photo.data(),nj,lo,hi,ji,nr,rec,ion,ki,1e-11,.2,2000,fi,ne+i,&err,&it,&code,1):
      ct_rt_h4_equilibrium(1,nel,ns,z,a,&H,ci,ri,photo.data(),nj,lo,hi,ji,1e-11,fi,ne+i,&err,&it,&code,1);
    if(rc||code){status[i]=2;return;}
    double xx=std::clamp(fi[1],x[0],x[nx-1]);
    int ix=std::min(int(nx)-2,int(std::upper_bound(x,x+nx,xx)-x)-1);
    double w=(xx-x[ix])/(x[ix+1]-x[ix]),p0[3]{},p1[3]{};
    for(int v=0;v<ns;v++){double den=fi[v]*a[owner[v]];
     for(int t=0;t<3;t++){p0[t]+=den*channels[(ix*ns+v)*3+t];p1[t]+=den*channels[((ix+1)*ns+v)*3+t];}}
    std::fill(actual.begin(),actual.end(),0.);
    const int targets[3]={0,2,3};const double refs[3]={1-xx,y*(1-xx),y*xx};
    const double ev[3]={13.6,24.6,54.4};
    for(int t=0;t<(nel>1&&z[1]==2?3:1);t++){int v=targets[t];double den=fi[v]*a[owner[v]],dd=std::max(den,refs[t])*ev[t]*1.602176634e-12;
      actual[v]=(den>0&&dd>0)?((p0[t]*(1-w)+p1[t]*w)*d[i])/dd:0.;}
    // Independent long-double reaction diagnostic, same terms as Python ledger.
    double ferr=0,pred=0;
    for(int v=0;v<ns;v++){
     double scale=gi[v]+ne[i]*ci[v]+std::max(curr[v],actual[v]);
     if(scale>0)ferr=std::max(ferr,std::abs(actual[v]-curr[v])/scale);
     if(!std::isfinite(actual[v])||actual[v]<0||!std::isfinite(fi[v])||fi[v]<0){status[i]=3;return;}
     lu[v]=(long double)ne[i]*ci[v]+double(gi[v]+actual[v]);ld[v]=(long double)ne[i]*ri[v];
     pred+=fi[v]*(a[owner[v]]*q[v]);}
    pred*=H; double ce=std::max(pred,ne[i])>0?std::abs(pred-ne[i])/std::max(pred,ne[i]):0;
    if(!nr)ce=std::max(ce,err);
    for(int64_t u=0;u<nr;u++){int b=rec[u],v=ion[u];ld[b]+=(long double)ki[u]*((long double)H*a[owner[v]]*fi[v]);lu[v]+=(long double)ki[u]*((long double)H*a[owner[b]]*fi[b]);}
    std::fill(net.begin(),net.end(),0);std::fill(activity.begin(),activity.end(),0);
    for(int e=0;e<nel;e++)for(int v=off[e];v<off[e+1]-1;v++){long double u=fi[v]*lu[v],l=fi[v+1]*ld[v+1];net[v]+=l-u;net[v+1]+=u-l;activity[e]+=u+l;}
    for(int64_t u=0;u<nj;u++){long double v=(long double)fi[lo[u]]*ji[u];net[lo[u]]-=v;net[hi[u]]+=v;activity[owner[lo[u]]]+=v;}
    double res=0;for(int e=0;e<nel;e++){long double sum=0;for(int v=off[e];v<off[e+1];v++)sum+=std::abs(net[v]);if(activity[e]>0)res=std::max(res,double(sum/activity[e]));}
    if(!std::isfinite(res)||!std::isfinite(ce)||!std::isfinite(ferr)||!(ne[i]>0)){status[i]=3;return;}
    stat[i]=res;charge[i]=ce;feedback[i]=ferr;steps[i]=step;
    if(res<=1e-9&&ferr<=1e-9&&ce<=2e-10){status[i]=0;return;}
    for(int v=0;v<ns;v++)curr[v]=.5*curr[v]+.5*actual[v];
   }
   status[i]=4;
  }catch(...){status[i]=5;}
 };
 // No process-global omp_set_schedule; each invocation selects its own policy.
 if(schedule==0){
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
 for(int64_t i=0;i<n;i++)cell(i);
 }else if(schedule==1){
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic,grain) num_threads(threads)
#endif
 for(int64_t i=0;i<n;i++)cell(i);
 }else{
#ifdef _OPENMP
#pragma omp parallel for schedule(guided,grain) num_threads(threads)
#endif
 for(int64_t i=0;i<n;i++)cell(i);
 }
 return 0;
}
