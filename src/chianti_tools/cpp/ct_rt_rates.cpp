// Prepared bounded log interpolation. RR and DR interpolated independently;
// positive TR columns replace their sum, never add. Exact nodes retained.
#include "ct_rt_fused.hpp"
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
