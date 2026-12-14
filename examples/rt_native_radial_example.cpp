#include "ct_rt_radial.hpp"
#include <cmath>
#include <cstdio>
#include <limits>
int main(){
    const double r[]={1,2,3},k[]={0,1,2,0},q[]={1e50,1e40},l[]={3e40,2e30};
    double ef[2],af[2],cf[2],el[2],al[2],cl[2],face[6],abs[4],flux[4],tau[4],v[2],w[2];
    ct_radial_output o{};
    o.width={w,2};o.volume={v,2};o.tau={tau,4};
    o.photon={{face,6},{abs,4},{flux,4},{ef,2},{af,2},{cf,2}};
    o.energy.escaped={el,2};o.energy.absorbed_fraction={al,2};o.energy.closure={cl,2};
    if(ct_rt_radial_version()!=1 || ct_rt_radial_march(2,2,{r,3},{k,4},{q,2},{l,2},&o,1))return 1;
    if(std::abs(ef[0]/q[0]-std::exp(-2.))>1e-14 || std::abs(el[1]/l[1]-std::exp(-1.))>1e-14 ||
       std::abs(cf[0])>1e-14||std::abs(cl[1])>1e-14||tau[0]!=0||w[0]!=1)return 2;
    double keep=ef[0];o.photon.face.size=5;
    if(ct_rt_radial_march(2,2,{r,3},{k,4},{q,2},{l,2},&o,1)!=CT_RADIAL_ARGUMENT||ef[0]!=keep)return 3;
    o.photon.face.size=6;o.photon.absorbed={face,4};
    if(ct_rt_radial_march(2,2,{r,3},{k,4},{q,2},{l,2},&o,1)!=CT_RADIAL_ARGUMENT||ef[0]!=keep)return 4;
    std::puts("PASS standalone radial ABI dual moment, closure, invalid length and alias rejection");return 0;
}
