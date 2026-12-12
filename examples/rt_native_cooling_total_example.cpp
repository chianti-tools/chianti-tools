/* Standalone owned-handle smoke test; no Python or atomic database. */
#include "ct_rt_backend.hpp"
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
int main(){
    constexpr int N=112; std::array<double,2> t{1e4,1e5};
    std::array<double,2*N*6> c{};std::array<uint8_t,2*N> m{},g{};
    std::array<double,N> cut{},f{};cut.fill(std::numeric_limits<double>::quiet_NaN());
    std::array<double,10> a{1,0,0,0,0,0,0,0,0,0};
    int z[]={1,2,6,7,8,10,12,14,16,26};int j=0;for(int v:z){f[j+v]=1;j+=v+1;}
    c[1*6+5]=1e-23;c[(N+1)*6+5]=1e-23;
    void* handle=nullptr;
    if(ct_rt_cooling_total_version()!=1||ct_rt_cooling_prepare(2,t.data(),c.data(),m.data(),g.data(),cut.data(),cut.data(),2,&handle)||!handle)return 1;
    const auto bytes=ct_rt_cooling_prepared_bytes(handle);
    // The native handle must own its inputs, not borrow these caller arrays.
    c.fill(0);t.fill(0);double temp=3e4,h=2,ne=0,total=0;
    int rc=ct_rt_cooling_total(handle,1,&temp,&h,a.data(),f.data(),&ne,&total,1);
    ct_rt_cooling_destroy(handle);
    if(rc||bytes==0||ne!=2||std::abs(total/4e-23-1)>1e-12)return 1;
    std::cout<<"PASS standalone prepared total cooling ABI: ne="<<ne<<", cooling="<<total<<", owned_bytes="<<bytes<<"\n";return 0;
}
