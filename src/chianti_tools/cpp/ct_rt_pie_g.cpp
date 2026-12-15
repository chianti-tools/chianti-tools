#include "ct_rt_pie_g.hpp"
#include "ct_rt_backend.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>
#include <cstdint>
#include <stdexcept>
namespace {
constexpr double ev=1.602176634e-12, inf=std::numeric_limits<double>::infinity();
const double lq=std::log10(std::numeric_limits<double>::denorm_min());
void need(bool v){if(!v)throw std::runtime_error("invalid or unrepresentable PIE");}
bool pos(double x){return std::isfinite(x)&&x>=0;}
double rel(double a,double b){double d=std::max(a,b); return d?std::abs(a-b)/d:0;}
double bound(double num,double den){need(den>0&&std::isfinite(den)); double b=num-std::log10(den);need(b<=-14);return b;}
bool overlap(const double* a,uint64_t n,const double* b,uint64_t m){
 auto x=reinterpret_cast<uintptr_t>(a),y=reinterpret_cast<uintptr_t>(b);
 return x<=y?y-x<n*sizeof(double):x-y<m*sizeof(double);
}
}
extern "C" int ct_rt_pie_g_version(){return 1;}
extern "C" int ct_rt_pie_g_solve(int64_t nel,int64_t ns,int64_t ng,int64_t nj,int64_t nx,int64_t n,
 ct_radial_input model,ct_radial_input cells,ct_radial_buffer result,uint64_t cap,int32_t threads){
 // Bounded dimension products (all sizes computed after these checks).
 if(nel<1||nel>118||ns<2||ns>4096||ng<1||ng>16384||nj<0||nj>16384||nx<2||nx>64||n<1||n>1000000||threads<1||threads>1024||(!ct_rt_openmp_version()&&threads!=1))return 1;
 const uint64_t w=1+6*nx, block=ns*ng*w, stride=ns+10+ng;
 auto region=[](const double* p,uint64_t n){auto b=reinterpret_cast<uintptr_t>(p);return p&&b%alignof(double)==0&&n<=uint64_t(PTRDIFF_MAX)/sizeof(double)&&n<=(UINTPTR_MAX-b)/sizeof(double);};
 if(model.size!=2*nel+ng+1+2*ns*ng+2*nj+nj*ng+nx+2*block+1 ||
    cells.size!=uint64_t(n+1+n+2*n*ns+2*ng) || result.size!=n*stride+2*ng ||
    !region(model.data,model.size)||!region(cells.data,cells.size)||!region(result.data,result.size)||overlap(model.data,model.size,cells.data,cells.size)||overlap(model.data,model.size,result.data,result.size)||overlap(cells.data,cells.size,result.data,result.size))return 1;
 // Upper bound includes all vector payloads plus a conservative allowance
 // for the inherited serial equilibrium stack and allocation bookkeeping.
 if(cap<8*(ns*(w+20)+ng*12+nj*4+nel*4)+65536)return 2;
 try{
 const double *p=model.data,*zd=p;p+=nel;const double*a=p;p+=nel;const double*edges=p;p+=ng+1;
 const double*sig=p;p+=ns*ng;const double*adj=p;p+=ns*ng;const double*lod=p;p+=nj;const double*hid=p;p+=nj;const double*js=p;p+=nj*ng;
 const double*x=p;p+=nx;const double*kl=p;p+=block;const double*ku=p;p+=block;const double y=*p;
 for(uint64_t i=0;i<model.size;i++)need(pos(model.data[i]));
 for(uint64_t i=0;i<cells.size;i++)need(pos(cells.data[i]));
 std::vector<int32_t> z(nel),lo(nj),hi(nj),owner(ns),charge(ns),off(nel+1);
 int64_t st=0;
 for(int e=0;e<nel;e++){need(zd[e]>=1&&zd[e]<=118&&std::floor(zd[e])==zd[e]&&a[e]>0&&(e==0?zd[e]==1:zd[e]>zd[e-1]));z[e]=int32_t(zd[e]);off[e]=st;for(int j=0;j<=z[e];j++){need(st<ns);owner[st]=e;charge[st++]=j;}}
 off[nel]=st;need(st==ns&&a[0]==1&&y>0&&x[0]>=0&&x[nx-1]<1);for(int i=1;i<nx;i++)need(x[i]>x[i-1]);for(int j=0;j<ng;j++)need(edges[j]>0&&edges[j+1]>edges[j]);
 for(int j=0;j<nj;j++){need(lod[j]<ns&&hid[j]<ns&&std::floor(lod[j])==lod[j]&&std::floor(hid[j])==hid[j]);lo[j]=int32_t(lod[j]);hi[j]=int32_t(hid[j]);need(hi[j]>lo[j]+1&&owner[lo[j]]==owner[hi[j]]);}
 for(int i=0;i<ns;i++)for(int j=0;j<ng;j++){
  double sum=adj[i*ng+j];for(int k=0;k<nj;k++)if(lo[k]==i)sum+=js[k*ng+j];need(rel(sum,sig[i*ng+j])<=2e-12);
 }
 const double *faces=cells.data,*nh=faces+n+1,*C=nh+n,*A=C+n*ns,*q0=A+n*ns,*l0=q0+ng;
 for(int k=0;k<ng;k++){need((q0[k]==0)==(l0[k]==0));if(q0[k])need(l0[k]/q0[k]>=edges[k]*ev*(1-2e-12)&&l0[k]/q0[k]<=edges[k+1]*ev*(1+2e-12));}
 std::vector<double> Q(q0,q0+ng),L(l0,l0+ng),guess(ng),op(ng),ph(ng),en(ng),lower(ng),upper(ng),
 rates(ns*w),g(ns),jrate(nj),sec(ns),current(ns),photo(ns),den(ns),f(ns),base(ns);
 std::vector<long double> net(ns),activity(nel);
 auto field=[&](const std::vector<double>& k,double dr,double V){
  for(int j=0;j<ng;j++){double tau=k[j]*dr;need(pos(tau)&&!(k[j]>0&&tau==0));double phi=tau?-std::expm1(-tau)/tau:1;ph[j]=(Q[j]*phi)*(dr/V);en[j]=(L[j]*phi)*(dr/V);need(pos(ph[j])&&pos(en[j])&&!(Q[j]>0&&(ph[j]==0||en[j]==0))&&((Q[j]==0)==(L[j]==0)));
   upper[j]=std::min(ph[j],std::max(0.,en[j]-ph[j]*(edges[j]*ev))/((edges[j+1]-edges[j])*ev));lower[j]=ph[j]-upper[j];}
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
  for(int i=0;i<ns;i++){double* dst=rates.data()+i*w;std::fill(dst,dst+w,0.);double a0=0;
   for(int j=0;j<ng;j++){a0+=ph[j]*adj[i*ng+j];const double* a1=kl+(i*ng+j)*w;const double* b1=ku+(i*ng+j)*w;
    for(uint64_t r=0;r<w;r++)dst[r]+=lower[j]*a1[r]+upper[j]*b1[r];}g[i]=a0;}
  for(int k=0;k<nj;k++){double s=0;for(int j=0;j<ng;j++)s+=ph[j]*js[k*ng+j];jrate[k]=s;}
  for(double v:rates)need(pos(v));
  for(int i=0;i<ns;i++)for(int b=0;b<nx;b++){double sum=0;for(int k=0;k<5;k++)sum+=rates[i*w+1+b*6+k];need(sum<=rates[i*w]*(1+2e-12));}
 };
 auto feedback=[&](double H){
  for(int i=0;i<ns;i++){need(pos(f[i])&&f[i]<=1);den[i]=base[i]*f[i];}for(int e=0;e<nel;e++){double sum=0;for(int i=off[e];i<off[e+1];i++)sum+=f[i];need(std::abs(sum-1)<=1e-10);}
  double xx=std::clamp(f[1],x[0],x[nx-1]);int ix=std::min(int(nx)-2,int(std::upper_bound(x,x+nx,xx)-x)-1);double t=(xx-x[ix])/(x[ix+1]-x[ix]);double nominal[6]{},total=0;
  for(int i=0;i<ns;i++){const double* r=rates.data()+i*w;total+=den[i]*r[0];for(int k=0;k<6;k++)nominal[k]+=den[i]*(r[1+ix*6+k]*(1-t)+r[1+(ix+1)*6+k]*t);}
  std::fill(sec.begin(),sec.end(),0.);double cost=0;const double ion[3]={13.6,24.6,54.4};int count=nel>1&&z[1]==2?3:1;
  for(int k=0;k<count;k++){int i=k==0?0:k+1;double ref=k==0?H*(1-xx):H*y*(k==1?1-xx:xx);double d=std::max(den[i],ref)*ion[k]*ev;
   sec[i]=(d>0&&den[i]>0)?nominal[k]/d:0;need(pos(sec[i]));cost+=den[i]*sec[i]*ion[k]*ev;}
  double neutral=std::min(den[0]/(H*(1-xx)),1.);double remainder=total-cost-nominal[3]-nominal[4]*neutral;
  double absorbed=0;for(int i=0;i<ns;i++){double rate=0;for(int j=0;j<ng;j++)rate+=en[j]*sig[i*ng+j];absorbed+=den[i]*rate;}need(pos(absorbed)&&total<=absorbed*(1+2e-12));
  need(pos(total)&&pos(nominal[3])&&std::isfinite(remainder)&&remainder>=-2e-12*total);return nominal[3];
 };
 auto residual=[&](const double*c,const double*r,double ne){
  std::fill(net.begin(),net.end(),0);std::fill(activity.begin(),activity.end(),0);
  for(int i=0;i<ns;i++)if(charge[i]<z[owner[i]]){long double u=(long double)f[i]*((long double)ne*c[i]+double(g[i]+sec[i]));long double d=(long double)f[i+1]*ne*r[i+1];net[i]+=d-u;net[i+1]+=u-d;activity[owner[i]]+=u+d;}
  for(int k=0;k<nj;k++){long double v=(long double)f[lo[k]]*jrate[k];net[lo[k]]-=v;net[hi[k]]+=v;activity[owner[lo[k]]]+=v;}
  double worst=0;for(int e=0;e<nel;e++){long double a0=0;for(int i=off[e];i<off[e+1];i++)a0+=std::abs(net[i]);double v=activity[e]?double(a0/activity[e]):0;need(pos(v));worst=std::max(worst,v);}return worst;
 };
 for(int64_t s=0;s<n;s++){
  double dr=faces[s+1]-faces[s],hi0=faces[s+1],ratio=faces[s]/hi0,V=((dr*hi0)*hi0)*(4*std::acos(-1.)/3*(1+ratio+ratio*ratio));need(dr>0&&V>0&&std::isfinite(V));
  const double H=nh[s],*c=C+s*ns,*r=A+s*ns;double* out=result.data+s*stride;double ne=0,heat=0,res=0,ce=0,pb=-inf,db=-inf,cb=-inf;uint64_t pc=0,dc=0;int outer=0;
  std::fill(op.begin(),op.end(),0.);std::fill(guess.begin(),guess.end(),0.);
  if(H==0){std::fill(f.begin(),f.end(),std::numeric_limits<double>::quiet_NaN());res=ce=std::numeric_limits<double>::quiet_NaN();}
  else{
   for(int i=0;i<ns;i++){base[i]=H*a[owner[i]];need(base[i]>0&&std::isfinite(base[i]));}
   for(outer=1;outer<=512;outer++){
    field(guess,dr,V);std::fill(current.begin(),current.end(),0.);
    int inner=0;for(inner=1;inner<=512;inner++){
     for(int i=0;i<ns;i++)photo[i]=g[i]+current[i];
     double err;int32_t it,status;int rc=ct_rt_equilibrium(1,nel,ns,z.data(),a,&H,c,r,photo.data(),nj,lo.data(),hi.data(),jrate.data(),1e-11,f.data(),&ne,&err,&it,&status,1);need(!rc&&!status&&err<=2e-10);
     heat=feedback(H);double rateerr=0;for(int i=0;i<ns;i++){double scale=g[i]+ne*c[i]+std::max(current[i],sec[i]);if(scale)rateerr=std::max(rateerr,std::abs(current[i]-sec[i])/scale);}
     if(std::max(rateerr,residual(c,r,ne))<=1e-10)break;
     for(int i=0;i<ns;i++)current[i]=.5*current[i]+.5*sec[i];
    }need(inner<=512);
    for(int i=0;i<ns;i++)den[i]=base[i]*f[i];
    uint64_t dcount=0;double charged=0,lostcharge=0;
    for(int e=0;e<nel;e++){int cnt=0;double dsum=0;for(int i=off[e];i<off[e+1];i++){dsum+=den[i];charged+=den[i]*charge[i];if(f[i]>0&&den[i]==0){cnt++;lostcharge+=charge[i];}}if(cnt)db=std::max(db,bound(lq+std::log10(cnt),dsum));dcount+=cnt;}
    dc+=dcount;if(lostcharge)cb=std::max(cb,bound(lq+std::log10(lostcharge),charged));
    for(int j=0;j<ng;j++){double sum=0,mx=0;int cnt=0,lc=0;for(int i=0;i<ns;i++){double cross=sig[i*ng+j],v=den[i]*cross;sum+=v;if(den[i]>0&&cross>0&&v==0)cnt++;if(f[i]>0&&den[i]==0&&cross>0){lc++;mx=std::max(mx,cross);}}
     need(pos(sum));op[j]=sum;pc+=cnt;
     if(cnt||lc){double a0=cnt?lq+std::log10(cnt):-inf,b0=lc?lq+std::log10(mx)+std::log10(lc):-inf;pb=std::max(pb,bound(std::max(a0,b0)+(cnt&&lc?std::log10(2.):0),sum));}}
    field(op,dr,V);heat=feedback(H);res=residual(c,r,ne);double pred=0;for(int i=0;i<ns;i++)pred+=f[i]*a[owner[i]]*charge[i];ce=rel(pred*H,ne);
    if(std::max(res,ce)<=1e-9)break;
    for(int j=0;j<ng;j++)guess[j]=.5*guess[j]+.5*op[j];
   }need(outer<=512);
  }
  std::copy(f.begin(),f.end(),out);double scalar[]={ne,heat,res,ce,double(pc),double(dc),pb,db,cb,double(outer)};std::copy(scalar,scalar+10,out+ns);std::copy(op.begin(),op.end(),out+ns+10);
  for(int j=0;j<ng;j++){double tau=op[j]*dr;Q[j]=(tau>700&&Q[j]>0)?std::exp(std::log(Q[j])-tau):Q[j]*std::exp(-tau);L[j]=(tau>700&&L[j]>0)?std::exp(std::log(L[j])-tau):L[j]*std::exp(-tau);need(pos(Q[j])&&pos(L[j]));}
 }
 std::copy(Q.begin(),Q.end(),result.data+n*stride);std::copy(L.begin(),L.end(),result.data+n*stride+ng);
 return 0;
 }catch(...){return 3;}
}
