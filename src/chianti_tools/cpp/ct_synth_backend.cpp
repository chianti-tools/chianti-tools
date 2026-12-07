// M11.9: bounded, deterministic synthesis deposition kernels.
// Each output row (line or velocity channel) has a single writer. Preserve
// the input pair order inside each row; no atomics or thread-private cubes.
#include <cstdint>
#include <cmath>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
extern "C" {
int ct_synth_abi() { return 1; }
const char* ct_synth_compiler() { return __VERSION__; }
int ct_synth_openmp_version() {
#ifdef _OPENMP
 return _OPENMP;
#else
 return 0;
#endif
}
int ct_synth_observed_threads(int requested) {
#ifdef _OPENMP
 int used=1;
 #pragma omp parallel num_threads(requested)
 {
 #pragma omp single
   used=omp_get_num_threads();
 }
 return used;
#else
 (void)requested;
 return 1;
#endif
}
int ct_synth_openmp() {
#ifdef _OPENMP
 return 1;
#else
 return 0;
#endif
}
void ct_synth_maps(double* power, double* volume, const double* e,
 const int64_t* ids, const int64_t* pixels, const double* dv,
 int64_t lines, int64_t cells, int64_t npix, int64_t pairs, int threads) {
#ifndef _OPENMP
 (void)threads;
#endif
 #ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(std::min<int64_t>(threads,lines+1)) if(threads>1 && pairs>=4096)
 #endif
 for (int64_t j=-1; j<lines; ++j) {
   double* out=j<0 ? volume : power+j*npix;
   for (int64_t i=0;i<pairs;++i)
     out[pixels[i]] += j<0 ? dv[i] : dv[i]*e[j*cells+ids[i]];
 }
}
// Tail-stable Gaussian CDF differences: identical mathematical convention
// to SciPy ndtr; erfc implementation may differ at floating-point roundoff.
void ct_synth_gaussian(double* cube, const double* edges, const double* vel,
 const double* sigma, const int64_t* pixels, const double* power,
 int64_t channels, int64_t npix, int64_t pairs, int threads) {
#ifndef _OPENMP
 (void)threads;
#endif
 const double invsqrt2=1.0/std::sqrt(2.0);
 #ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(std::min<int64_t>(threads,channels)) if(threads>1 && pairs>=256)
 #endif
 for (int64_t k=0;k<channels;++k) {
   double* out=cube+k*npix;
   for (int64_t i=0;i<pairs;++i) {
     const double lo=(edges[k]-vel[i])/sigma[i], hi=(edges[k+1]-vel[i])/sigma[i];
     const double prob=lo>=0 ? 0.5*(std::erfc(lo*invsqrt2)-std::erfc(hi*invsqrt2)) :
                              0.5*(std::erfc(-hi*invsqrt2)-std::erfc(-lo*invsqrt2));
     out[pixels[i]]+=power[i]*std::max(0.0,prob);
   }
 }
}
}

extern "C" {
// The Python reference computes validated leaf edges, clipping fractions,
// searchsorted pixel bounds, and prefix sums. Enumerate the same bounded
// positive-overlap pairs without materializing per-pair intermediate arrays.
void ct_synth_pairs(const double* a,const double* b,const double* f,const double* g,
 const double* wx,const double* wy,const double* q,const int64_t* i0,const int64_t* j0,
 const int64_t* nx,const int64_t* ends,const int64_t* active,const double* he,const double* ve,
 int64_t cells,int64_t nh,int64_t start,int64_t pairs,
 int64_t* ids,int64_t* pixels,double* dv,int threads) {
#ifndef _OPENMP
 (void)threads;
#endif
 const int64_t blocks=(pairs>=4096 && threads>1) ? std::min<int64_t>(threads,pairs) : 1;
 #ifdef _OPENMP
 #pragma omp parallel for schedule(static) num_threads(blocks) if(blocks>1)
 #endif
 for (int64_t block=0;block<blocks;++block) {
   const int64_t begin=block*pairs/blocks, end=(block+1)*pairs/blocks;
   int64_t c=std::upper_bound(ends,ends+cells,start+begin)-ends;
   for (int64_t k=begin;k<end;++k) {
     const int64_t flat=start+k;
     while (flat>=ends[c]) ++c;
     const int64_t off=flat-(c==0?0:ends[c-1]);
     const int64_t i=i0[c]+off%nx[c], j=j0[c]+off/nx[c];
     const double dx=std::max(0.,std::min(b[c],he[i+1])-std::max(a[c],he[i]));
     const double dy=std::max(0.,std::min(g[c],ve[j+1])-std::max(f[c],ve[j]));
     ids[k]=active[c]; pixels[k]=i+nh*j; dv[k]=q[c]*(dx/wx[c])*(dy/wy[c]);
   }
 }
}
// Unbroadened deposition: retain original pair order, no atomics.
void ct_synth_delta(double* cube,const int64_t* channel,const int64_t* pixels,
 const double* power,int64_t npix,int64_t pairs) {
 for (int64_t i=0;i<pairs;++i) cube[channel[i]*npix+pixels[i]]+=power[i];
}
}
