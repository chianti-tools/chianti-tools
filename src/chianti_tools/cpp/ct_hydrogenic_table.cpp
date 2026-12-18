// Scoped coefficient lookup on verified arrays; Python handles manifest validation.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
extern "C" int ct_hydrogenic_eval(std::size_t n,const double *t,const double *v,
    const uint8_t *scope,const uint8_t *interval,std::size_t m,const double *q,
    int interp,double *out,uint8_t *status) {
    if (!n || !t || !v || !scope || !q || !out || !status || (n>1&&!interval)) return 1;
    for(std::size_t k=0;k<m;++k) {
        out[k]=std::numeric_limits<double>::quiet_NaN();status[k]=0;
        const double x=q[k];if(!std::isfinite(x)||x<=0)continue;
        const auto j=static_cast<std::size_t>(std::lower_bound(t,t+n,x)-t);
        if(j<n&&t[j]==x){out[k]=v[j];status[k]=scope[j];continue;}
        if(!interp||j==0||j==n||!interval[j-1]) continue;
        const auto i=j-1;
        if(scope[i]!=scope[j]||(scope[i]!=1&&scope[i]!=2))return 2;
        const auto w=std::log(x/t[i])/std::log(t[j]/t[i]);
        out[k]=std::exp((1-w)*std::log(v[i])+w*std::log(v[j]));
        status[k]=scope[i]==1?5:6;
    }
    return 0;
}
