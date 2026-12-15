#include "ct_rt_pie_g.hpp"
#include <cmath>
#include <iostream>
#include <vector>
int main(){
 constexpr double ev=1.602176634e-12;const int ns=2,ng=1,nx=2,w=13,n=2;
 // Pure H, one photon group, no jumps, supplied FS10 endpoint
 // coefficients with all kinetic energy in heat for this soft fixture.
 std::vector<double> m={1,1,13.6,20, 1e-18,0, 1e-18,0, .001,.999};
 std::vector<double> lo(ns*ng*w),hi(lo.size());
 hi[0]=6.4*ev*1e-18;hi[4]=hi[10]=hi[0];
 m.insert(m.end(),lo.begin(),lo.end());m.insert(m.end(),hi.begin(),hi.end());m.push_back(.083);
 std::vector<double> c={1e18,1.01e18,1.02e18,1.,1., 1e-13,0,1e-13,0, 0,2e-13,0,2e-13, 1e44,1e44*16*ev};
 std::vector<double> out(n*(ns+10+ng)+2*ng);
 auto run=[&](uint64_t cap){return ct_rt_pie_g_solve(1,ns,ng,0,nx,n,{m.data(),m.size()},{c.data(),c.size()},{out.data(),out.size()},cap,1);};
 if(ct_rt_pie_g_version()!=1||run(1)!=2||run(1000000)!=0)return 1;
 for(int i=0;i<n;i++){auto a=out.data()+i*(ns+10+ng);if(std::abs(a[0]+a[1]-1)>1e-10||a[2]<=0||a[3]<=0||a[4]>1e-8||a[5]>1e-8)return 2;}
 if(!(out[out.size()-2]>0&&out[out.size()-2]<1e44))return 3;
 if(ct_rt_pie_g_solve(1,ns,ng,0,nx,n,{m.data(),m.size()},{c.data(),c.size()},{out.data(),out.size()-1},1000000,1)!=1)return 4;
 std::cout<<"PASS standalone native PIE ABI, populations, heat, stationarity, charge, escape, cap and length\n";
}
