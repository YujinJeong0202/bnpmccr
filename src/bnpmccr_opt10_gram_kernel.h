#ifndef BNPMCCR_OPT10_GRAM_KERNEL_H
#define BNPMCCR_OPT10_GRAM_KERNEL_H
#include <cstddef>
#include <vector>
#if !defined(BNPMCCR_OPT10_FORCE_SCALAR) && (defined(__SSE2__) || defined(_M_X64))
#include <emmintrin.h>
#define BNPMCCR_OPT10_HAS_SSE2 1
#else
#define BNPMCCR_OPT10_HAS_SSE2 0
#endif
namespace bnpmccr_opt10 {
// Four independent lane sums reduce the serial dependency. No fast-math,
// FMA requirement, thread, or float narrowing. Order differs from scalar BLAS.
inline double dot_four_lanes(const double* a,const double* b,std::size_t n) {
  std::size_t k=0;double v;
#if BNPMCCR_OPT10_HAS_SSE2
  __m128d u=_mm_setzero_pd(),w=_mm_setzero_pd();
  for(;k+3<n;k+=4) {
    u=_mm_add_pd(u,_mm_mul_pd(_mm_loadu_pd(a+k),_mm_loadu_pd(b+k)));
    w=_mm_add_pd(w,_mm_mul_pd(_mm_loadu_pd(a+k+2),_mm_loadu_pd(b+k+2)));
  }
  double z[4];_mm_storeu_pd(z,u);_mm_storeu_pd(z+2,w);
  v=((z[0]+z[1])+z[2])+z[3];
#else
  double a0=0,a1=0,a2=0,a3=0;
  for(;k+3<n;k+=4){a0+=a[k]*b[k];a1+=a[k+1]*b[k+1];a2+=a[k+2]*b[k+2];a3+=a[k+3]*b[k+3];}
  v=((a0+a1)+a2)+a3;
#endif
  for(;k<n;++k) {
    v+=a[k]*b[k];
  }
  return v;
}
inline void dot_four_columns(const double* a0,const double* a1,const double* a2,const double* a3,
                             const double* b,std::size_t n,double* out) {
#if BNPMCCR_OPT10_HAS_SSE2
  __m128d u0=_mm_setzero_pd(),v0=u0,u1=u0,v1=u0,u2=u0,v2=u0,u3=u0,v3=u0;
  std::size_t k=0;
  for(;k+3<n;k+=4){
    const __m128d w0=_mm_loadu_pd(b+k),w1=_mm_loadu_pd(b+k+2);
    u0=_mm_add_pd(u0,_mm_mul_pd(_mm_loadu_pd(a0+k),w0));v0=_mm_add_pd(v0,_mm_mul_pd(_mm_loadu_pd(a0+k+2),w1));
    u1=_mm_add_pd(u1,_mm_mul_pd(_mm_loadu_pd(a1+k),w0));v1=_mm_add_pd(v1,_mm_mul_pd(_mm_loadu_pd(a1+k+2),w1));
    u2=_mm_add_pd(u2,_mm_mul_pd(_mm_loadu_pd(a2+k),w0));v2=_mm_add_pd(v2,_mm_mul_pd(_mm_loadu_pd(a2+k+2),w1));
    u3=_mm_add_pd(u3,_mm_mul_pd(_mm_loadu_pd(a3+k),w0));v3=_mm_add_pd(v3,_mm_mul_pd(_mm_loadu_pd(a3+k+2),w1));
  }
  double z[4];
  _mm_storeu_pd(z,u0);_mm_storeu_pd(z+2,v0);out[0]=((z[0]+z[1])+z[2])+z[3];
  _mm_storeu_pd(z,u1);_mm_storeu_pd(z+2,v1);out[1]=((z[0]+z[1])+z[2])+z[3];
  _mm_storeu_pd(z,u2);_mm_storeu_pd(z+2,v2);out[2]=((z[0]+z[1])+z[2])+z[3];
  _mm_storeu_pd(z,u3);_mm_storeu_pd(z+2,v3);out[3]=((z[0]+z[1])+z[2])+z[3];
  for(;k<n;++k){out[0]+=a0[k]*b[k];out[1]+=a1[k]*b[k];out[2]+=a2[k]*b[k];out[3]+=a3[k]*b[k];}
#else
  out[0]=dot_four_lanes(a0,b,n);out[1]=dot_four_lanes(a1,b,n);
  out[2]=dot_four_lanes(a2,b,n);out[3]=dot_four_lanes(a3,b,n);
#endif
}
}
#endif
