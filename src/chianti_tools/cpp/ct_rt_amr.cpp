// M12.10.7 optional aligned dyadic ray ABI. No atomic data or physics changes.
// Caller validates buffer sizes; all indices and finite outputs checked here.
#include "ct_rt_fused.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif
#if defined(_WIN32)
#define API extern "C" __declspec(dllexport)
#else
#define API extern "C" __attribute__((visibility("default")))
#endif
using I = int64_t;
constexpr int MAX_N=64;
API int ct_rt_amr_version(){return 1;}

API int ct_rt_amr_threads(int t){
    if(!ct_threads(t))return 0;
    int used=1;
#ifdef _OPENMP
#pragma omp parallel num_threads(t)
    {
#pragma omp single
        used=omp_get_num_threads();
    }
#endif
    return used;
}
// Same normalized plane intersections, high-side midpoint ownership and
// physical lengths as the accepted NumPy reference; zero intervals skipped.
// Consecutive identical physical owners are merged (not a new geometry).
static int path(int n,const int32_t* loc,const double* lo,const double* hi,
                const double* o,const double* p,I limit,int32_t* rows,double* ds){
    std::array<double,3*MAX_N+2> cuts{};
    int nc=1;cuts[0]=0.;
    double u[3],v[3],d[3];
    for(int a=0;a<3;++a){
        if(!std::isfinite(p[a])||p[a]<lo[a]||p[a]>hi[a])return -1;
        u[a]=(o[a]-lo[a])/(hi[a]-lo[a]);
        v[a]=(p[a]-lo[a])/(hi[a]-lo[a])-u[a];d[a]=p[a]-o[a];
        if(v[a]==0.){
            if(u[a]==1.)return -1;
            continue;
        }
        for(int j=1;j<n;++j){
            double t=(double(j)/n-u[a])/v[a];
            if(t>0.&&t<1.)cuts[nc++]=t;
        }
    }
    cuts[nc++]=1.;std::sort(cuts.begin(),cuts.begin()+nc);
    double len=std::hypot(std::hypot(d[0],d[1]),d[2]);
    if(!std::isfinite(len)||len<=0.)return -1;
    int k=0,prev=-1;double sum=0.;
    for(int j=0;j<nc-1;++j){
        double dt=cuts[j+1]-cuts[j];if(dt<=0.)continue;
        double mid=cuts[j]+dt/2;int q[3];
        for(int a=0;a<3;++a)q[a]=std::max(0,std::min(n-1,int(std::floor((u[a]+v[a]*mid)*n))));
        int row=loc[(q[0]*n+q[1])*n+q[2]];
        double w=dt*len;
        if(!std::isfinite(w)||w<=0.)return -1;
        sum+=w;
        if(row==prev){if(ds)ds[k-1]+=w;}
        else{
            if(k>=limit)return -1;
            if(rows){rows[k]=row;ds[k]=w;}
            ++k;prev=row;
        }
    }
    if(std::abs(sum/len-1.)>2e-12)return -1;
    return k;
}
static bool geometry(int n,I nl,I nr,const int32_t* loc,const double* lo,const double* hi,const double* o,int threads){
    if(n<1||n>MAX_N||nl<1||nl>INT32_MAX||nr<0||!ct_threads(threads))return false;
    for(int a=0;a<3;++a)
        if(!std::isfinite(lo[a])||!std::isfinite(hi[a])||!std::isfinite(hi[a]-lo[a])||hi[a]<=lo[a]||
           !std::isfinite(o[a])||o[a]<lo[a]||o[a]>hi[a])return false;
    for(int i=0;i<n*n*n;++i)if(loc[i]<0||loc[i]>=nl)return false;
    return true;
}
API int ct_rt_amr_count(int n,I nl,I nr,const int32_t* loc,const double* lo,
                        const double* hi,const double* o,const double* pts,I* counts,int threads){
    if(!geometry(n,nl,nr,loc,lo,hi,o,threads))return 1;
    int err=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:err)
#endif
    for(I i=0;i<nr;++i){
        int k=path(n,loc,lo,hi,o,pts+3*i,3*n+1,nullptr,nullptr);
        counts[i]=k;if(k<1)err=1;
    }
    return err?2:0;
}
API int ct_rt_amr_fill(int n,I nl,I nr,const int32_t* loc,const double* lo,
                       const double* hi,const double* o,const double* pts,const I* off,
                       I ns,int32_t* rows,double* ds,int threads){
    if(!geometry(n,nl,nr,loc,lo,hi,o,threads)||ns<0||off[0]!=0||off[nr]!=ns)return 1;
    for(I i=0;i<nr;++i)if(off[i+1]<=off[i]||off[i+1]>ns||off[i+1]-off[i]>3*n+1)return 1;
    int err=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:err)
#endif
    for(I i=0;i<nr;++i){
        I j=off[i],k=off[i+1]-j;
        if(path(n,loc,lo,hi,o,pts+3*i,k,rows+j,ds+j)!=k)err=1;
    }
    return err?2:0;
}
// Rank-local, batch-local columns. Unit-stride ion axis and deterministic
// order of accumulation per ray; no parallel reduction of floating values.
API int ct_rt_amr_columns(I nr,I nl,I ni,I ns,const I* off,const int32_t* rows,
                         const double* ds,const double* density,double* col,int threads){
    if(nr<0||nl<1||ni<1||ns<0||!ct_threads(threads)||off[0]!=0||off[nr]!=ns)return 1;
    for(I i=0;i<nr;++i)if(off[i+1]<=off[i]||off[i+1]>ns)return 1;
    for(I j=0;j<ns;++j)if(rows[j]<0||rows[j]>=nl||!std::isfinite(ds[j])||ds[j]<=0)return 1;
    int err=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:err)
#endif
    for(I i=0;i<nr;++i){
        double* out=col+i*ni;std::fill(out,out+ni,0.);
        for(I j=off[i];j<off[i+1];++j){
            const double* d=density+I(rows[j])*ni;double w=ds[j];
#ifdef _OPENMP
#pragma omp simd
#endif
            for(I k=0;k<ni;++k)out[k]+=w*d[k];
        }
        for(I k=0;k<ni;++k)if(!std::isfinite(out[k])||out[k]<0.)err=1;
    }
    return err?2:0;
}
// Exact sparse cross sections, grouped into contiguous nonzero runs so
// SIMD acts along frequency. No threshold pruning or lossy compression.
API int ct_rt_amr_tau(I nr,I ni,I ng,I nrun,I nz,const I* ionoff,const I* runoff,
                     const int32_t* start,const double* val,const double* col,double* tau,int threads){
    if(nr<0||ni<1||ng<1||nrun<0||nz<0||!ct_threads(threads)||
       ionoff[0]!=0||ionoff[ni]!=nrun||runoff[0]!=0||runoff[nrun]!=nz)return 1;
    for(I k=0;k<ni;++k)if(ionoff[k+1]<ionoff[k]||ionoff[k+1]>nrun)return 1;
    for(I j=0;j<nrun;++j)if(runoff[j+1]<=runoff[j]||runoff[j+1]>nz||
       start[j]<0||I(start[j])+runoff[j+1]-runoff[j]>ng)return 1;
    int err=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:err)
#endif
    for(I i=0;i<nr;++i){
        double* out=tau+i*ng;std::fill(out,out+ng,0.);
        for(I k=0;k<ni;++k){
            double c=col[i*ni+k];if(c==0.)continue;
            for(I j=ionoff[k];j<ionoff[k+1];++j){
                const double* s=val+runoff[j];double* o=out+start[j];I len=runoff[j+1]-runoff[j];
#ifdef _OPENMP
#pragma omp simd
#endif
                for(I g=0;g<len;++g)o[g]+=c*s[g];
            }
        }
        for(I g=0;g<ng;++g)if(!std::isfinite(out[g])||out[g]<0.)err=1;
    }
    return err?2:0;
}

// M12.10.7a fused transport (relocated unchanged in M12.10.7b).
// Prepared CSR ray geometry, exact sparse opacity, source moments and
// photoionization rates in a single parallel ray loop. Caller owns scratch.
extern "C" int ct_rt_fused_version(){return 1;}
// Offsets are global; [first,last) may be processed without rebasing/copying.
// Both opacity matrices use contiguous nonzero runs on the frequency axis.
// spectra=0 leaves tau/q/L only in thread scratch; outputs may be null.
// Immutable inputs/CSR bounds are checked once by the Python preparation layer.
extern "C" int ct_rt_fused_transport(CTI first,CTI last,CTI nr,CTI nl,CTI ni,CTI ng,CTI nb,
    const CTI* off,const int32_t* rows,const double* ds,const double* density,
    const CTI* io,const CTI* ro,const int32_t* st,const double* val,
    const CTI* bi,const CTI* br,const int32_t* bs,const double* bv,
    const double* incident_q,const double* incident_e,const double* area,
    double* scratch,double* rate,double* closure,double* tauout,double* qout,double* eout,
    int spectra,int threads) {
    if(first<0||last<first||last>nr||nl<1||ni<1||ng<1||nb<1||!ct_threads(threads)||spectra<0||spectra>1)return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=first;i<last;++i) {
        double* col=scratch+CTI(ct_tid())*(ni+2*ng);
        double* tau=col+ni;double* q=tau+ng;
        std::fill(col,col+ni+2*ng,0.);
        for(CTI j=off[i];j<off[i+1];++j) {
            const double* d=density+CTI(rows[j])*ni;double w=ds[j];
#ifdef _OPENMP
#pragma omp simd
#endif
            for(CTI k=0;k<ni;++k)col[k]+=w*d[k];
        }
        for(CTI k=0;k<ni;++k) {
            if(!ct_pos(col[k])){bad=1;continue;}
            if(col[k]==0.)continue;
            for(CTI j=io[k];j<io[k+1];++j) {
                double* dest=tau+st[j];const double* s=val+ro[j];CTI n=ro[j+1]-ro[j];
#ifdef _OPENMP
#pragma omp simd
#endif
                for(CTI g=0;g<n;++g)dest[g]+=col[k]*s[g];
            }
        }
        CTI a=i-first;double qe=0.,ee=0.;
        for(CTI g=0;g<ng;++g) {
            double t=tau[g];
            if(!ct_pos(t)||!std::isfinite(area[i])||area[i]<=0.){bad=1;continue;}
            double tr=std::exp(-t),loss=-std::expm1(-t);
            double iq=incident_q[g],ie=incident_e[g];
            double oq=t>700&&iq>0?std::exp(std::log(iq)-t):iq*tr;
            double oe=t>700&&ie>0?std::exp(std::log(ie)-t):ie*tr;
            q[g]=oq/area[i];double e=oe/area[i];
            if(!ct_pos(q[g])||!ct_pos(e)){bad=1;continue;}
            if(iq>0.)qe=std::max(qe,std::abs(oq/iq+(iq*loss)/iq-1.));
            if(ie>0.)ee=std::max(ee,std::abs(oe/ie+(ie*loss)/ie-1.));
            if(spectra){tauout[a*ng+g]=t;qout[a*ng+g]=q[g];eout[a*ng+g]=e;}
        }
        for(CTI k=0;k<nb;++k) {
            double sum=0.;
            // Same increasing group summation order as existing spectral ABI.
            for(CTI j=bi[k];j<bi[k+1];++j) {
                const double* p=q+bs[j];const double* s=bv+br[j];
                for(CTI g=0;g<br[j+1]-br[j];++g)sum+=p[g]*s[g];
            }
            rate[a*nb+k]=sum;
            if(!ct_pos(sum))bad=1;
        }
        closure[2*a]=qe;closure[2*a+1]=ee;
    }
    return bad?2:0;
}
