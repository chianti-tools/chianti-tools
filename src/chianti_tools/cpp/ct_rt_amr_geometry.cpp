#include "ct_rt_fused.hpp"
#include <array>
#include <vector>
// Flat BVH from validated LeafIndex. Half-open slabs, exact ordering,
// reject collapsed positive chords rather than perturbing coordinates.
static int slab(const double* lo,const double* hi,const double* o,const double* d,double& a,double& b){
    for(int k=0;k<3;++k){
        if(d[k]==0.){if(!(lo[k]<=o[k]&&o[k]<hi[k]))return 0;continue;}
        double x=lo[k]-o[k],y=hi[k]-o[k];
        if(!std::isfinite(x)||!std::isfinite(y))return -1;
        double u=x/d[k],v=y/d[k];
        if(u==v&&std::isfinite(u)&&a<=u&&u<=b)return -1;
        a=std::max(a,std::min(u,v));b=std::min(b,std::max(u,v));
        if(b<=a)return 0;
    }
    return 1;
}
struct Hit{double a,b;CTI row;};
// Two-pass count/fill, each local ray has a cap; no dense finest grid.
extern "C" int ct_rt_bvh_paths(CTI nr,CTI nn,CTI nl,const double* bounds,const CTI* meta,
    const CTI* leafrows,const double* lo,const double* hi,const CTI* ids,const double* rays,
    CTI cap,const CTI* offsets,CTI* counts,CTI* outrows,double* enters,double* exits,
    CTI* stats,int fill,int threads){
    if(nr<0||nn<0||nl<0||cap<1||!ct_threads(threads))return 1;
    int bad=0;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) reduction(|:bad)
#endif
    for(CTI i=0;i<nr;++i){
        try{
            const double* p=rays+8*i;std::vector<CTI> stack;std::vector<Hit> hit;
            CTI visited=0,tested=0;if(nn)stack.push_back(0);
            while(!stack.empty()){
                CTI k=stack.back();stack.pop_back();++visited;
                double a=p[6],b=p[7];int rc=slab(bounds+6*k,bounds+6*k+3,p,p+3,a,b);
                if(rc<0){bad=1;break;}if(rc==0)continue;
                const CTI* m=meta+4*k;
                if(m[2]<0){stack.push_back(m[0]);stack.push_back(m[1]);}
                else for(CTI j=m[2];j<m[3];++j){
                    CTI r=leafrows[j];++tested;a=p[6];b=p[7];rc=slab(lo+3*r,hi+3*r,p,p+3,a,b);
                    if(rc<0){bad=1;break;}
                    if(rc>0){if(CTI(hit.size())>=cap){bad=1;break;}hit.push_back({a,b,r});}
                }
                if(bad)break;
            }
            if(bad)continue;
            if(fill){
                std::sort(hit.begin(),hit.end(),[&](const Hit& a,const Hit& b){return a.a!=b.a?a.a<b.a:(a.b!=b.b?a.b<b.b:ids[a.row]<ids[b.row]);});
                if(CTI(hit.size())!=offsets[i+1]-offsets[i]){bad=1;continue;}
                CTI j=offsets[i];for(auto h:hit){outrows[j]=h.row;enters[j]=h.a;exits[j++]=h.b;}
            }else counts[i]=CTI(hit.size());
            stats[2*i]=tested;stats[2*i+1]=visited;
        }catch(...){bad=1;}
    }
    return bad?2:0;
}
