// Prepared CSR ray geometry, exact sparse opacity, source moments and
// photoionization rates in a single parallel ray loop. Caller owns scratch.
#include "ct_rt_fused.hpp"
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
