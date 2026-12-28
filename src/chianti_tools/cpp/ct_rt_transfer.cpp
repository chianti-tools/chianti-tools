// M12.10.7b: formal direct transfer, bound-bound opacity and emergent intensity.
#include "ct_rt_fused.hpp"
// Formal transfer with optional integrated local emission j ds; group
// parallelism preserves ordered segment march. No scattering/redistribution.
extern "C" int ct_rt_formal_path(CTI n,CTI g,const double* tau,const double* incident,
    const double* emitted,int has_emission,double* outgoing,double* removed,double* closure,int threads){
    if(n<0||g<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI j=0;j<g;++j){
        double cur=incident[j],rem=0.,supply=cur;
        for(CTI i=0;i<n;++i){
            double t=tau[i*g+j],e=has_emission?emitted[i*g+j]:0.,p=ct_phi(t);
            rem+=cur*(-std::expm1(-t))+e*ct_one_minus_phi(t,p);
            cur=ct_transmit(cur,t)+e*p;supply+=e;
        }
        outgoing[j]=cur;removed[j]=rem;
        closure[j]=supply>0?(cur+rem-supply)/supply:0.;
        if(!ct_pos(cur)||!ct_pos(rem)||!std::isfinite(closure[j])||std::abs(closure[j])>2e-12)bad=1;
    }
    return bad?2:0;
}
// Generate resolved Voigt arguments and scale the *existing* Faddeeva result.
// Python calls SciPy's compiled wofz on the bounded complex tile in-place.
// This keeps the qualified Faddeeva algorithm rather than inventing a fit.
extern "C" int ct_rt_voigt_args(CTI n,CTI g,const double* edges,const double* mid,
    const double* center,const double* width,double damping_f,double* z,int threads){
    if(n<0||g<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=0;i<n;++i){
        double c=center[i],b=width[i],a=damping_f/b;
        for(CTI k=0;k<g;++k){
            if(edges[k]<c+6*b&&edges[k+1]>c-6*b&&edges[k+1]-edges[k]>b/4*(1+1e-8))bad=1;
            double x=(mid[k]-c)/b;CTI j=2*(i*g+k);
            z[j]=x;z[j+1]=a;
            if(!std::isfinite(x)||!ct_pos(a))bad=1;
        }
    }
    return bad?2:0;
}
extern "C" int ct_rt_voigt_scale(CTI n,CTI g,const double* z,const double* density,const double* width,
    double strength,double* out,int threads){
    if(n<0||g<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=0;i<n;++i){
        double scale=density[i]*strength/width[i];
        for(CTI k=0;k<g;++k){double x=scale*z[2*(i*g+k)];out[i*g+k]=x;if(!ct_pos(x))bad=1;}
    }
    return bad?2:0;
}

// Support flags exactly as accepted known-path solver: opacity unknown
// resets known intensity, strict completeness/ledgers remain Python-owned.
extern "C" int ct_rt_emergent_march(CTI n,CTI nc,CTI ng,const double* tau,const uint8_t* ok,
    const double* emitted,const double* incident,double* cur,double* absorbed,int threads){
    if(n<0||nc<1||ng<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI j=0;j<nc*ng;++j){
        CTI g=j%ng;double v=j<ng?incident[g]:0.,a=0.;
        for(CTI i=0;i<n;++i){
            double t=tau[i*ng+g],e=emitted[i*nc*ng+j],p=ct_phi(t);
            a+=v*(-std::expm1(-t))+e*ct_one_minus_phi(t,p);
            v=ok[i*ng+g]?ct_transmit(v,t)+e*p:0.;
        }
        cur[j]=v;absorbed[j]=a;
        if(!ct_pos(v)||!ct_pos(a))bad=1;
    }
    return bad?2:0;
}

// M12.12.6 additive ABI: ordered mechanism-resolved axial ray batches.
// Input sources are angle-integrated density; group opacity is shared across
// independent component tracers. No scattering reinjection or foreground.
extern "C" int ct_rt_observer_batch_version(){return 1;}
extern "C" int ct_rt_observer_batch(CTI nr,CTI nl,CTI nc,CTI ng,
    const CTI* off,const CTI* rows,const double* ds,const double* src,const uint8_t* sok,
    const double* bf,const double* bb,const double* sc,const uint8_t* bfok,const uint8_t* bbok,const uint8_t* scok,
    const double* incident,double* out,uint8_t* support,int threads){
    if(nr<1||nl<1||nc<1||ng<1||!ct_threads(threads))return 1;
    const CTI n=nc*ng;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI a=0;a<nr*n;++a){
        CTI r=a/n,j=a%n,g=j%ng;
        double I=incident[j],v[2]={I,0.},rem[2][3]={{0.,0.,0.},{0.,0.,0.}},supply=0.;
        bool k_ok=true,j_ok=true;
        for(CTI i=off[r];i<off[r+1];++i){
            CTI row=rows[i];
            if(row<0||row>=nl||!(ds[i]>0.)||!std::isfinite(ds[i])){bad=1;break;}
            CTI q=row*ng+g,p=row*n+j;
            double t[3]={bfok[q]?bf[q]*ds[i]:0.,bbok[q]?bb[q]*ds[i]:0.,scok[q]?sc[q]*ds[i]:0.};
            bool ok=bfok[q]&&bbok[q]&&scok[q];
            double tau=t[0]+t[1]+t[2],e=src[p]*ds[i]/(4.*3.14159265358979323846);
            if(!ct_pos(tau)||!ct_pos(e)||
               (bfok[q]&&bf[q]>0.&&t[0]==0.)||(bbok[q]&&bb[q]>0.&&t[1]==0.)||
               (scok[q]&&sc[q]>0.&&t[2]==0.)){bad=1;break;}
            double phi=ct_phi(tau),loss=-std::expm1(-tau),om=ct_one_minus_phi(tau,phi);
            supply+=e;
            for(int c=0;c<2;++c){
                double emit=c?e:0.,removed=v[c]*loss+emit*om;
                for(int m=0;m<3;++m)if(tau>0.)rem[c][m]+=removed*(t[m]/tau);
                v[c]=ok?ct_transmit(v[c],tau)+emit*phi:0.;
            }
            k_ok=k_ok&&ok;j_ok=j_ok&&sok[p];
        }
        double* z=out+10*a;
        z[0]=I;z[1]=supply;z[2]=v[0];z[3]=v[1];
        for(int c=0;c<2;++c)for(int m=0;m<3;++m)z[4+3*c+m]=rem[c][m];
        support[3*a]=k_ok;support[3*a+1]=k_ok&&j_ok;support[3*a+2]=j_ok;
        for(int k=0;k<10;++k)if(!ct_pos(z[k]))bad=1;
        for(int c=0;c<2;++c)if(k_ok&&(!c||j_ok)){
            double total=c?supply:I;
            if(std::abs(total-v[c]-rem[c][0]-rem[c][1]-rem[c][2])>2e-12*total)bad=1;
        }
    }
    return bad?2:0;
}
