#ifndef BNPMCCR_KNOT_TEMPERED_H
#define BNPMCCR_KNOT_TEMPERED_H
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

// Pure C++ core: a palindromic tempered transition on the FINITE knot-set
// space. Score includes the original integrated coefficient and knot priors.
// Every inner kernel is reversible at exp(score / temperature). Neither
// knot count nor the endpoint count difference is constrained.
namespace bnpmccr_tempered {
using Knots = std::vector<int>;
inline const char* version() { return "native_gaussian_tempered_knots_v1_20261029"; }
inline void require(bool ok,const char* text) { if(!ok)throw std::runtime_error(text); }
struct Move {
  Knots proposed;
  bool attempted=false,accepted=false;
  int flips=0,inner_changes=0,count_steps=0,swap_steps=0,min_K=0,max_K=0;
  double log_ratio=0,endpoint_delta=0,path_reverse_ratio=0,algebra_error=0;
};
template<class Uniform> int index(int n,Uniform& uniform) {
  require(n>0,"Empty tempered random index.");
  return std::min(n-1,int(uniform()*n));
}
template<class Uniform> int categorical(const std::vector<double>& scores,double beta,Uniform& uniform) {
  require(!scores.empty(),"Empty tempered candidate set.");
  double maximum=*std::max_element(scores.begin(),scores.end());
  require(std::isfinite(maximum),"Nonfinite tempered score.");
  std::vector<double> w(scores.size());long double total=0;
  for(size_t j=0;j<scores.size();++j) {
    require(std::isfinite(scores[j]),"Nonfinite tempered score.");
    w[j]=std::exp(beta*(scores[j]-maximum));total+=w[j];
  }
  long double u=uniform()*total,cumulative=0;
  for(size_t j=0;j<w.size();++j){cumulative+=w[j];if(u<cumulative)return int(j);}
  return int(w.size())-1;
}
template<class Score,class Uniform>
void inner_move(Knots& g,const Knots& pool,double beta,Score& score,Uniform& uniform,Move& m) {
  const Knots before=g;
  const double old=score(g);
  // State-independent mixture weights are essential: both components are
  // separately reversible. Boundary swap attempts are self transitions.
  if(uniform()<.5) {
    ++m.count_steps;
    const int j=pool[index(int(pool.size()),uniform)];
    Knots other=g;auto it=std::lower_bound(other.begin(),other.end(),j);
    if(it!=other.end() && *it==j)other.erase(it);else other.insert(it,j);
    const std::vector<double> scores{old,score(other)};
    if(categorical(scores,beta,uniform)==1)g=std::move(other);
  } else {
    ++m.swap_steps;
    if(!g.empty()) {
      Knots kept=g;kept.erase(kept.begin()+index(int(kept.size()),uniform));
      std::vector<Knots> candidates;std::vector<double> scores;
      for(int j:pool)if(!std::binary_search(kept.begin(),kept.end(),j)) {
        Knots candidate=kept;
        candidate.insert(std::lower_bound(candidate.begin(),candidate.end(),j),j);
        scores.push_back(score(candidate));candidates.push_back(std::move(candidate));
      }
      // Includes the removed position: an augmented retained-subset Gibbs
      // update, reversible within the current count for this temperature.
      g=candidates[categorical(scores,beta,uniform)];
    }
  }
  if(g!=before)++m.inner_changes;
  m.min_K=std::min(m.min_K,int(g.size()));m.max_K=std::max(m.max_K,int(g.size()));
  // log K_beta(new,old)/K_beta(old,new), by reversibility. The same
  // identity applies to the mixture and its repeated powers.
  m.path_reverse_ratio+=beta*(old-score(g));
}
template<class Score,class Uniform>
Move propose(const Knots& current,const Knots& pool,const std::vector<double>& temperature,
             int inner,Score& score,Uniform& uniform) {
  Move m;m.proposed=current;m.min_K=m.max_K=int(current.size());
  require(temperature.size()>=2 && temperature[0]==1 && inner>=1,"Invalid tempered ladder.");
  for(size_t j=1;j<temperature.size();++j)
    require(std::isfinite(temperature[j]) && temperature[j]>temperature[j-1],"Temperature ladder must increase.");
  if(pool.empty())return m;
  m.attempted=true;
  const int levels=int(temperature.size())-1;
  Knots g=current;std::vector<double> up(levels),down(levels);
  const double start=score(g);
  for(int i=1;i<=levels;++i) {
    up[i-1]=score(g);
    for(int j=0;j<inner;++j)inner_move(g,pool,1/temperature[i],score,uniform,m);
  }
  for(int i=levels;i>=1;--i) {
    for(int j=0;j<inner;++j)inner_move(g,pool,1/temperature[i],score,uniform,m);
    down[i-1]=score(g);
  }
  // Neal's path acceptance ratio. Unknown normalizers cancel. Centered
  // differences avoid subtracting large accumulated log densities.
  for(int i=1;i<=levels;++i)
    m.log_ratio+=(1/temperature[i]-1/temperature[i-1])*(up[i-1]-down[i-1]);
  m.endpoint_delta=score(g)-start;
  m.algebra_error=std::abs(m.log_ratio-(m.endpoint_delta+m.path_reverse_ratio));
  require(std::isfinite(m.log_ratio) && m.algebra_error<1e-7*(1+std::abs(m.log_ratio)),
          "Tempered path acceptance identity failed.");
  m.proposed=g;m.accepted=std::log(uniform())<std::min(0.0,m.log_ratio);
  if(m.accepted) {
    for(int j:pool)if(std::binary_search(current.begin(),current.end(),j)!=
                     std::binary_search(g.begin(),g.end(),j))++m.flips;
  }
  return m;
}
}
#endif
