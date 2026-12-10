/* Standalone C++ example with a single neutral-H group; no Python or Athena. */
#include "ct_rt_backend.hpp"
#include <cstdio>
#include <cmath>
int main() {
    const double E[]={20.0};
    const double fit[]={13.6,50000.,.4298,54750.,32.88,2.963,0.,0.,0.};
    double s[1]; if(ct_rt_verner(1,E,fit,96,0,s)) return 1;
    const int32_t z[]={1};const double a[]={1.},nh[]={100.},f[]={1.,0.};
    const double sigma[]={s[0],0.},k[]={s[0]*(20.-13.6)*1.602176634e-12,0.},phi[]={1e8};
    double opacity[1],rate[2],primary[2],ar[1],pr[1];
    if(ct_rt_opacity(1,1,2,1,z,a,nh,f,sigma,opacity,1)||
       ct_rt_spectral_rates(1,2,1,phi,sigma,k,rate,primary,1)||
       ct_rt_volume_rates(1,1,2,1,z,a,nh,f,phi,sigma,k,ar,pr,1)) return 2;
    if(std::abs(ar[0]/(opacity[0]*phi[0])-1)>1e-12||rate[1]!=0||primary[1]!=0) return 3;
    std::printf("sigma %.16e cm^2, opacity %.16e cm^-1, rate %.16e s^-1, primary %.16e erg/s/ion\n",s[0],opacity[0],rate[0],primary[0]);
    return 0;
}
