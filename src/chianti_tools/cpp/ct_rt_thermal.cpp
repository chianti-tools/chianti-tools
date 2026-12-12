/* Additive fixed-state thermal integrator. GPL-3.0-only.
 * Uses the unchanged accepted prepared total kernel. No Python or EOS code.
 */
#include "ct_rt_thermal.hpp"
#include "ct_rt_backend.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <fstream>
#include <limits>
#include <memory>
#include <vector>
#include <utility>
namespace {
constexpr int NI=112, NE=10, NP=6, NN=809;
constexpr size_t FILE_SIZE=5984820;
constexpr double NANV=std::numeric_limits<double>::quiet_NaN();
constexpr int Z[NE]={1,2,6,7,8,10,12,14,16,26};
/* FIPS 180-4 SHA-256, used only at initialization. */
uint32_t rotr(uint32_t a,unsigned n){return (a>>n)|(a<<(32-n));}
std::array<uint32_t,8> sha256(const std::vector<uint8_t>& b){
    static constexpr uint32_t k[64]={
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
    std::array<uint32_t,8> h={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
    const size_t size=b.size(), padded=((size+9+63)/64)*64;
    const uint64_t bits=uint64_t(size)*8;
    for(size_t off=0;off<padded;off+=64){
        uint32_t w[64]={};
        for(size_t i=0;i<64;++i){
            const size_t p=off+i;
            uint8_t x=p<size?b[p]:(p==size?0x80:(p>=padded-8?uint8_t(bits>>(8*(padded-1-p))):0));
            w[i/4]=(w[i/4]<<8)|x;
        }
        for(int i=16;i<64;++i){
            auto a=w[i-15],d=w[i-2];
            w[i]=w[i-16]+(rotr(a,7)^rotr(a,18)^(a>>3))+w[i-7]+(rotr(d,17)^rotr(d,19)^(d>>10));
        }
        uint32_t a=h[0],c=h[1],d=h[2],e=h[3],f=h[4],g=h[5],j=h[6],l=h[7];
        for(int i=0;i<64;++i){
            uint32_t q=l+(rotr(f,6)^rotr(f,11)^rotr(f,25))+((f&g)^(~f&j))+k[i]+w[i];
            uint32_t r=(rotr(a,2)^rotr(a,13)^rotr(a,22))+((a&c)^(a&d)^(c&d));
            l=j;j=g;g=f;f=e+q;e=d;d=c;c=a;a=q+r;
        }
        h[0]+=a;h[1]+=c;h[2]+=d;h[3]+=e;h[4]+=f;h[5]+=g;h[6]+=j;h[7]+=l;
    }
    return h;
}
constexpr std::array<uint32_t,8> ACCEPTED={0x9475db0e,0x41d6a611,0x1df37151,0x18aa63ec,0x458b6ea3,0xf34ca972,0x0e9650eb,0x5957aba7};
struct Context{
    void* p=nullptr;double lo=0,hi=0;bool accepted=false;
    ~Context(){ct_rt_cooling_destroy(p);}
};
bool finite(double x){return std::isfinite(x);}
bool abundance_ok(const double* a){
    if(!a||a[0]!=1)return false;
    for(int i=0;i<NE;++i)if(!finite(a[i])||a[i]<0)return false;
    return true;
}
bool fractions_ok(const double* f){
    int i=0;
    for(int z:Z){double sum=0;for(int q=0;q<=z;++q,++i){if(!finite(f[i])||f[i]<0||f[i]>1)return false;sum+=f[i];}if(std::abs(sum-1)>1e-10)return false;}
    return true;
}
bool supported_threads(int t){return t>=1&&t<=1024&&(t==1||ct_rt_openmp_version()!=0);}
int get_rate(const Context& c,double t,double nh,const double* a,const double* f,double& ne,double& loss){
    if(!finite(t)||!finite(nh)||nh<0||!fractions_ok(f))return CT_THERMAL_BAD_STATE;
    if(t<c.lo||t>c.hi)return CT_THERMAL_OUTSIDE;
    return ct_rt_cooling_total(c.p,1,&t,&nh,a,f,&ne,&loss,1)?CT_THERMAL_NUMERICAL:CT_THERMAL_SUCCESS;
}
ct_thermal_result failed(int status){
    return {NANV,NANV,NANV,NANV,NANV,NANV,NANV,NANV,0,0,status};
}
struct Step {double t,loss;long double heat,cool,floor;};
/* Backward Euler root on a directional, locally limited interval.
 * At a floor projection account for the discrete energy supplied by the floor.
 * No branch inference at discontinuities: reject if residual isn't resolved.
 */
bool implicit(const Context& c,const ct_thermal_cell& cell,const ct_thermal_options& o,
              const double* a,const double* f,double t,double loss,double h,Step& s){
    const long double cv=cell.heat_capacity_erg_cm3_K,H=cell.heating_erg_cm3_s;
    const long double heat=H*h;
    auto finish=[&](double x,double L,bool floor){
        const long double cool=static_cast<long double>(L)*h;
        const long double delta=cv*(static_cast<long double>(x)-t);
        const long double correction=floor?delta-heat+cool:0;
        if(!std::isfinite(heat)||!std::isfinite(cool)||!std::isfinite(correction)||correction<0)return false;
        s={x,L,heat,cool,correction};return true;
    };
    const long double net=H-loss;
    if(net==0)return finish(t,loss,false);
    if(t==o.floor_K&&net<0)return finish(t,loss,true);
    if(t==c.hi&&net>0)return false;
    double edge=net>0?std::min(c.hi,t*(1+o.max_fractional_step)):std::max(o.floor_K,t*(1-o.max_fractional_step));
    if(edge==t)return false;
    auto residual=[&](double x,double& L,long double& r){
        double ne;
        if(get_rate(c,x,cell.hydrogen_density_cm3,a,f,ne,L))return false;
        r=(static_cast<long double>(x)-t)-(static_cast<long double>(h)/cv)*(H-L);
        return std::isfinite(r);
    };
    double Ledge;long double re;
    if(!residual(edge,Ledge,re))return false;
    if(net<0&&edge==o.floor_K&&re>=0)return finish(edge,Ledge,true);
    if((net>0&&re<0)||(net<0&&re>0))return false;
    // Signs: residual at lower <=0, upper >=0.
    double lo=std::min(t,edge),hi=std::max(t,edge),L=loss,x=t;
    const long double eps=8*std::numeric_limits<double>::epsilon()*t;
    for(int i=0;i<90;++i){
        x=lo+(hi-lo)/2;long double r;
        if(!residual(x,L,r))return false;
        if(std::abs(r)<=eps)return finish(x,L,false);
        if(x==lo||x==hi){
            // For very stiff stationary roots, temperature rounding can
            // amplify the residual. Choose only a representable root whose
            // *energy* residual can meet the requested tolerance, otherwise
            // reject and reduce h; do not silently lose energy.
            return false;
        }
        if(r>0)hi=x;else lo=x;
    }
    return false;
}
ct_thermal_result evolve(const Context& c,const ct_thermal_cell& cell,
    const ct_thermal_options& o,const double* a,const double* f){
    double t=cell.temperature_K,ne,loss;
    if(!finite(cell.heat_capacity_erg_cm3_K)||cell.heat_capacity_erg_cm3_K<=0||
       !finite(cell.heating_erg_cm3_s)||cell.heating_erg_cm3_s<0||!finite(cell.dt_s)||cell.dt_s<0)
        return failed(CT_THERMAL_BAD_STATE);
    int st=get_rate(c,t,cell.hydrogen_density_cm3,a,f,ne,loss);
    if(st)return failed(st);
    if(t<o.floor_K)return failed(CT_THERMAL_OUTSIDE);
    const double initial=t,initial_loss=loss;
    long double heat=0,cool=0,floor=0;
    double remain=cell.dt_s,h=remain;
    int accepted=0,rejected=0;
    for(int trial=0;remain>0;++trial){
        if(trial>=o.max_trials)return failed(CT_THERMAL_STEP_LIMIT);
        if(t==c.hi&&cell.heating_erg_cm3_s>loss)return failed(CT_THERMAL_OUTSIDE);
        h=std::min(h,remain);
        if(!(h>0)||h/2==0)return failed(CT_THERMAL_NUMERICAL);
        Step full{},half{},last{};
        const bool ok=implicit(c,cell,o,a,f,t,loss,h,full)&&
            implicit(c,cell,o,a,f,t,loss,h/2,half)&&
            implicit(c,cell,o,a,f,half.t,half.loss,h/2,last);
        double err=ok?std::abs(last.t-full.t)/(o.atol_K+o.rtol*std::max(t,last.t)):std::numeric_limits<double>::infinity();
        if(ok){
            // Also control the separate cooling and floor quadratures, even
            // when both trial endpoint temperatures project to the floor.
            const long double cv=cell.heat_capacity_erg_cm3_K;
            for(auto pair:{std::pair<long double,long double>{full.cool,half.cool+last.cool},
                           {full.floor,half.floor+last.floor}}){
                const long double scale=cv*o.atol_K+o.rtol*std::max({cv*t,std::abs(pair.first),std::abs(pair.second)});
                err=std::max(err,double(std::abs(pair.first-pair.second)/scale));
            }
        }
        if(!finite(err)||err>1){
            ++rejected;h*=std::clamp(0.8/std::sqrt(err),0.1,0.5);continue;
        }
        const double next=remain-h;
        if(next==remain)return failed(CT_THERMAL_NUMERICAL);
        remain=next; t=last.t;loss=last.loss;
        heat+=half.heat+last.heat;cool+=half.cool+last.cool;floor+=half.floor+last.floor;
        ++accepted;h*=err==0?2:std::clamp(0.9/std::sqrt(err),0.5,2.);
    }
    const long double delta=static_cast<long double>(cell.heat_capacity_erg_cm3_K)*(static_cast<long double>(t)-initial);
    // Independent changes from T and quadrature must agree to rounding plus
    // the requested absolute/relative scale. Never manufacture a balancing term.
    const long double scale=std::max({std::abs(heat),std::abs(cool),std::abs(floor),std::abs(delta),
                                       static_cast<long double>(cell.heat_capacity_erg_cm3_K)*initial});
    if(std::abs(delta-(heat-cool+floor))>128*std::numeric_limits<double>::epsilon()*scale*(accepted+1))
        return failed(CT_THERMAL_NUMERICAL);
    ct_thermal_result r={t,ne,initial_loss,loss,double(heat),double(cool),double(floor),double(delta),accepted,rejected,CT_THERMAL_SUCCESS};
    if(!finite(r.heating_energy_erg_cm3)||!finite(r.cooling_energy_erg_cm3)||!finite(r.floor_energy_erg_cm3)||!finite(r.thermal_delta_erg_cm3))return failed(CT_THERMAL_NUMERICAL);
    return r;
}
bool options_ok(const Context& c,const ct_thermal_options* o){
    return o&&finite(o->floor_K)&&o->floor_K>=c.lo&&o->floor_K<c.hi&&finite(o->rtol)&&o->rtol>=1e-12&&o->rtol<=0.1&&
           finite(o->atol_K)&&o->atol_K>=0&&o->atol_K<=c.hi&&finite(o->max_fractional_step)&&
           o->max_fractional_step>=1e-6&&o->max_fractional_step<=0.25&&o->max_trials>0&&o->max_trials<=1000000;
}
}
extern "C" int ct_rt_thermal_version(){return 1;}
extern "C" int ct_rt_thermal_prepare(int64_t nt,const double*t,const double*c,const uint8_t*m,const uint8_t*g,const double*mc,const double*gc,void** out){
    if(!out)return 1;
    *out=nullptr;
    try{
        auto h=std::make_unique<Context>();
        int rc=ct_rt_cooling_prepare(nt,t,c,m,g,mc,gc,2,&h->p);
        if(rc)return rc;
        h->lo=t[0];h->hi=t[nt-1];*out=h.release();return 0;
    }catch(...){return 4;}
}
extern "C" int ct_rt_thermal_load_accepted(const char* path,void** out){
    if(!out)return 1;
    *out=nullptr;if(!path)return 1;
    try{
        static_assert(sizeof(double)==8&&std::numeric_limits<double>::is_iec559,"binary64 required");
        std::ifstream f(path,std::ios::binary|std::ios::ate);
        if(!f||f.tellg()!=std::streamoff(FILE_SIZE))return 3;
        std::vector<uint8_t> b(FILE_SIZE);f.seekg(0);
        if(!f.read(reinterpret_cast<char*>(b.data()),b.size())||sha256(b)!=ACCEPTED||std::memcmp(b.data(),"CTTHRM01",8))return 3;
        size_t pos=8;uint32_t nt=0;
        for(int j=0;j<4;++j)nt|=uint32_t(b[pos++])<<(8*j);
        if(nt!=NN)return 3;
        auto doubles=[&](size_t n){std::vector<double> v(n);for(auto& x:v){uint64_t bits=0;for(int i=0;i<8;++i)bits|=uint64_t(b[pos++])<<(i*8);std::memcpy(&x,&bits,8);}return v;};
        auto bytes=[&](size_t n){std::vector<uint8_t> v(b.begin()+pos,b.begin()+pos+n);pos+=n;return v;};
        auto t=doubles(NN);auto c=doubles(NN*NI*NP);auto m=bytes(NN*NI);auto g=bytes(NN*NI);auto mc=doubles((NN-1)*NI);auto gc=doubles((NN-1)*NI);
        if(pos!=b.size())return 3;
        int rc=ct_rt_thermal_prepare(NN,t.data(),c.data(),m.data(),g.data(),mc.data(),gc.data(),out);
        if(!rc)static_cast<Context*>(*out)->accepted=true;
        return rc;
    }catch(...){return 4;}
}
extern "C" void ct_rt_thermal_destroy(void* h){delete static_cast<Context*>(h);}
extern "C" uint64_t ct_rt_thermal_owned_bytes(const void* h){return h?sizeof(Context)+ct_rt_cooling_prepared_bytes(static_cast<const Context*>(h)->p):0;}
extern "C" int ct_rt_thermal_is_accepted(const void* h){return h&&static_cast<const Context*>(h)->accepted;}
extern "C" int ct_rt_thermal_bounds(const void* h,double* lo,double* hi){
    if(!h||!lo||!hi)return 1;
    const auto& c=*static_cast<const Context*>(h);*lo=c.lo;*hi=c.hi;return 0;
}
extern "C" int ct_rt_thermal_rates(const void* h,int64_t nc,const double* t,const double* nh,const double* a,const double* f,double* ne,double* cool,int32_t* status,int32_t threads){
    if(!h||nc<1||nc>INT64_MAX/NI||!t||!nh||!abundance_ok(a)||!f||!ne||!cool||!status)return 1;
    if(!supported_threads(threads))return 2;
    const auto& c=*static_cast<const Context*>(h);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for(int64_t i=0;i<nc;++i){
        status[i]=get_rate(c,t[i],nh[i],a,f+i*NI,ne[i],cool[i]);
        if(status[i])ne[i]=cool[i]=NANV;
    }
    return 0;
}
extern "C" int ct_rt_thermal_step(const void* h,int64_t nc,const double* a,const double* f,const ct_thermal_cell* cells,const ct_thermal_options* o,ct_thermal_result* result,int32_t threads){
    if(!h||nc<1||nc>INT64_MAX/NI||!abundance_ok(a)||!f||!cells||!result)return 1;
    if(!supported_threads(threads))return 2;
    const auto& c=*static_cast<const Context*>(h);
    if(!options_ok(c,o))return 1;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads)
#endif
    for(int64_t i=0;i<nc;++i)result[i]=evolve(c,cells[i],*o,a,f+i*NI);
    return 0;
}
