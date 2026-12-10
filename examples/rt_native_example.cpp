// M12.1 standalone C++ example. Does not import Python or an Athena header.
// From repository root:
// make -C src/chianti_tools/cpp rt-static OPENMP=0
// c++ -std=c++17 -I src/chianti_tools/cpp examples/rt_native_example.cpp \
//     src/chianti_tools/cpp/libctrt.a -o /tmp/ct_rt_example
// /tmp/ct_rt_example
#include "ct_rt_backend.hpp"
#include <cmath>
#include <iostream>
int main() {
    const int32_t z[] = {1,2};
    const double abundance[] = {1.,0.1};
    const double nh[] = {10.,20.};
    const double fraction[] = {0.,1.,0.,0.,1., 1.,0.,0.,1.,0.};
    double ne[2]; int32_t status[2];
    if (ct_rt_abi_version()!=1 || ct_rt_validate_layout(2,5,z)!=0 ||
        ct_rt_electron_density(2,2,5,z,abundance,nh,fraction,ne,status,1)!=0 ||
        status[0]!=0 || status[1]!=0 || std::abs(ne[0]-12.)>1e-13 ||
        std::abs(ne[1]-2.)>1e-13) return 1;
    std::cout << "ABI " << ct_rt_abi_version() << ", OpenMP " << ct_rt_openmp_version()
              << ", electron densities [cm^-3]: " << ne[0] << " " << ne[1] << "\n";
    return 0;
}
