#ifndef BNPMCCR_KNOT_MIXTURE_H
#define BNPMCCR_KNOT_MIXTURE_H
#include <cmath>
#include <stdexcept>
namespace bnpmccr_knot_mix {
inline const char* version() { return "native_gaussian_bridge_tempered_mixture_v1_20261029"; }
// The probability is fixed for the entire fit and independent of the state.
// Endpoints consume no selector RNG, permitting exact standalone comparisons.
template<class Uniform> bool choose_bridge(double probability,Uniform& uniform) {
  if(!std::isfinite(probability) || probability<0 || probability>1)
    throw std::runtime_error("Gaussian bridge probability must be in [0,1].");
  if(probability==0)return false;
  if(probability==1)return true;
  return uniform()<probability;
}
}
#endif
