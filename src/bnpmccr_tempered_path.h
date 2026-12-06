#ifndef BNPMCCR_TEMPERED_PATH_H
#define BNPMCCR_TEMPERED_PATH_H
#include <vector>
#include <cmath>
#include <stdexcept>

// Likelihood-only tempering: pi_T(x) propto L(x)^(1/T) prior(x).
// Inner must be reversible at the supplied inverse temperature. A fixed
// random mixture of reversible kernels qualifies; an arbitrary ordered
// composition does not. The state may include a discrete model indicator.
namespace bnpmccr_tpath {
template<class State> struct Proposal {
  State state;
  double log_ratio = 0;
  double likelihood_path_reverse = 0;
  double algebra_error = 0;
  std::vector<double> up, down;
};
template<class State, class LogLikelihood, class Inner>
Proposal<State> propose(const State& initial, const std::vector<double>& temperatures,
                        int inner, LogLikelihood loglike, Inner move) {
  if (temperatures.size()<2 || temperatures[0]!=1 || inner<1)
    throw std::invalid_argument("Invalid tempered path controls");
  for (size_t i=1;i<temperatures.size();++i)
    if (!std::isfinite(temperatures[i]) || temperatures[i]<=temperatures[i-1])
      throw std::invalid_argument("Temperature ladder must strictly increase");
  Proposal<State> out{initial};
  const int levels=int(temperatures.size())-1;
  out.up.resize(levels); out.down.resize(levels);
  const double start=loglike(out.state);
  auto step=[&](int i) {
    const double beta=1/temperatures[i];
    for(int j=0;j<inner;++j) {
      const double before=loglike(out.state);
      move(out.state,beta,i);
      out.likelihood_path_reverse += beta*(before-loglike(out.state));
    }
  };
  for(int i=1;i<=levels;++i) {out.up[i-1]=loglike(out.state);step(i);}
  for(int i=levels;i>=1;--i) {step(i);out.down[i-1]=loglike(out.state);}
  for(int i=1;i<=levels;++i)
    out.log_ratio += (1/temperatures[i]-1/temperatures[i-1])*(out.up[i-1]-out.down[i-1]);
  out.algebra_error=std::abs(out.log_ratio-(loglike(out.state)-start+out.likelihood_path_reverse));
  return out;
}
} // namespace bnpmccr_tpath
#endif
