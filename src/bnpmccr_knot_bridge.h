#ifndef BNPMCCR_KNOT_BRIDGE_H
#define BNPMCCR_KNOT_BRIDGE_H
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

// Auxiliary up / reversible random-scan shuffle / down proposal.
// This file is independent of R and of the data likelihood. Score is an
// unnormalized log target on sorted knot subsets. No knot count is fixed
// across the enclosing sampler: this is an additional within-count kernel.
namespace bnpmccr_bridge {
typedef std::vector<int> Knots;
inline const char* version() { return "native_gaussian_aux_bridge_v1_20261028"; }
inline void require(bool yes,const char* msg) { if(!yes)throw std::runtime_error(msg); }
struct Candidates { std::vector<Knots> knots; std::vector<double> scores; double logsum; };
inline double logsumexp(const std::vector<double>& a) {
  require(!a.empty(),"Empty bridge candidate set.");
  double m=*std::max_element(a.begin(),a.end()),s=0;
  require(std::isfinite(m),"Nonfinite bridge score.");
  for(double v:a) {require(std::isfinite(v),"Nonfinite bridge score.");s+=std::exp(v-m);}
  return m+std::log(s);
}
template<class Score> Candidates additions(const Knots& g,const Knots& pool,Score& score) {
  Candidates c;
  for(int j:pool) if(!std::binary_search(g.begin(),g.end(),j)) {
    Knots z=g;z.insert(std::lower_bound(z.begin(),z.end(),j),j);
    c.knots.push_back(z);c.scores.push_back(score(z));
  }
  c.logsum=logsumexp(c.scores);return c;
}
template<class Score> Candidates deletions(const Knots& g,Score& score) {
  Candidates c;
  for(size_t j=0;j<g.size();++j) {
    Knots z=g;z.erase(z.begin()+j);c.knots.push_back(z);c.scores.push_back(score(z));
  }
  c.logsum=logsumexp(c.scores);return c;
}
template<class Uniform> size_t choose(const Candidates& c,Uniform& uniform) {
  double u=uniform(),sum=0;
  require(u>=0 && u<1,"Invalid bridge uniform variate.");
  for(size_t j=0;j<c.scores.size();++j) {
    sum+=std::exp(c.scores[j]-c.logsum);if(u<sum)return j;
  }
  return c.scores.size()-1; // rounding of a normalized cumulative probability
}
struct Move {
  Knots proposed,upper_before,upper_after;
  bool attempted=false,accepted=false;
  int moved=0,inner_changes=0;
  double log_ratio=0,endpoint_delta=0,up_forward=0,up_reverse=0,down_forward=0,down_reverse=0;
  double upper_delta=0,algebra_error=0;
};
template<class Score,class Uniform>
Move propose(const Knots& g,const Knots& pool,int inner,Score& score,Uniform& uniform) {
  require(inner>=1,"Bridge inner sweeps must be positive.");
  require(std::is_sorted(g.begin(),g.end()) && std::is_sorted(pool.begin(),pool.end()),
          "Bridge subsets must be sorted.");
  require(std::includes(pool.begin(),pool.end(),g.begin(),g.end()),"Bridge subset outside pool.");
  Move m;m.proposed=g;
  if(g.empty() || g.size()==pool.size())return m;
  m.attempted=true;
  const double sg=score(g);
  const Candidates up=additions(g,pool,score);
  const size_t a=choose(up,uniform);
  Knots u=up.knots[a];m.upper_before=u;
  const double su=up.scores[a];m.up_forward=su-up.logsum;
  const Candidates down0=deletions(u,score);m.down_reverse=sg-down0.logsum;
  // Each identical random-scan heat-bath kernel is reversible at K+1.
  // Its r-th power is reversible too. A deterministic scan is NOT substituted.
  for(int r=0;r<inner;++r) {
    size_t at=static_cast<size_t>(uniform()*u.size());
    Knots retained=u;retained.erase(retained.begin()+at);
    const Candidates c=additions(retained,pool,score);
    Knots next=c.knots[choose(c,uniform)];m.inner_changes+=(next!=u);u=next;
  }
  m.upper_after=u;
  const double sup=score(u);
  const Candidates down=deletions(u,score);
  const size_t b=choose(down,uniform);
  m.proposed=down.knots[b];const double sp=down.scores[b];
  m.down_forward=sp-down.logsum;
  const Candidates reverse_up=additions(m.proposed,pool,score);
  m.up_reverse=sup-reverse_up.logsum;
  m.endpoint_delta=sp-sg;m.upper_delta=sup-su;
  m.log_ratio=m.endpoint_delta-m.upper_delta+m.up_reverse-m.up_forward+
    m.down_reverse-m.down_forward;
  // Independently simplified expression; useful for catching q-sign errors.
  const double simplified=up.logsum-reverse_up.logsum+down.logsum-down0.logsum;
  m.algebra_error=std::abs(m.log_ratio-simplified);
  require(std::isfinite(m.log_ratio) && m.algebra_error<1e-6,"Bridge acceptance algebra failure.");
  m.accepted=std::log(uniform())<std::min(0.0,m.log_ratio);
  if(m.accepted)for(int v:g)m.moved+=!std::binary_search(m.proposed.begin(),m.proposed.end(),v);
  return m;
}
}
#endif
