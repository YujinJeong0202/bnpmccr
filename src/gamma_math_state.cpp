#include "bnpmccr_gamma_math_api.h"
#include <cmath>
#include <limits>
#include <cstring>
namespace {
thread_local int warned=0;
struct PoisCache {bool valid=false;double x=0,lambda=0,value=0;int log=0;};
thread_local PoisCache pois;
bool same_bits(double a,double b) {return std::memcmp(&a,&b,sizeof(double))==0;}
thread_local double cached_shape=0, cached_s0=0, cached_s1=0;
}
extern "C" {
void bnpmccr_math_set_shape(double a,double s0,double s1) {
  cached_shape=a;cached_s0=s0;cached_s1=s1;warned=0;pois.valid=false;
}
void bnpmccr_math_reset_warning(void) {warned=0;pois.valid=false;}
double bnpmccr_math_cached_dpois_raw(double x,double lambda,int log) {
  // One row only. Cache successful finite values with bit-exact inputs.
  // Warnings are never suppressed by replaying a cache entry from another row.
  if(pois.valid && pois.log==log && same_bits(x,pois.x) && same_bits(lambda,pois.lambda))return pois.value;
  const double ans=bnpmccr_math_dpois_raw(x,lambda,log);
  if(!warned && std::isfinite(ans)) {
    pois.valid=true;pois.x=x;pois.lambda=lambda;pois.log=log;pois.value=ans;
  } else pois.valid=false;
  return ans;
}
void bnpmccr_math_note_warning(void) {warned=1;}
int bnpmccr_math_has_warning(void) {return warned;}
double bnpmccr_math_cached_stirlerr(double x) {
  if(x==cached_shape)return cached_s0;
  if(x==cached_shape-1)return cached_s1;
  warned=1;return std::numeric_limits<double>::quiet_NaN();
}
double bnpmccr_math_unexpected_sinpi(double) {
  warned=1;return std::numeric_limits<double>::quiet_NaN();
}
}
