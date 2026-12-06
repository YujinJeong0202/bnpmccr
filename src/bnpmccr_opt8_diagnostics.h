#ifndef BNPMCCR_OPT8_DIAGNOSTICS_H
#define BNPMCCR_OPT8_DIAGNOSTICS_H
#include "bnpmccr_block_timing.h"
#include <algorithm>
#include <string>
#include <cmath>
namespace bnpmccr_opt8 {
// Aggregate only; no trace, data, proposal adaptation or RNG is introduced.
inline void record_mh(int k,bool accepted,double ratio,double prior,double proposal,
                      double knot,double likelihood) {
  auto& state=bnpmccr_timing::state();
  if(!state.enabled || !state.running || state.stack.empty()) return;
  const std::string path=state.nodes[state.stack.back().id].path;
  const std::string phase=path.find("/burnin/")!=std::string::npos ? "burnin" :
    (path.find("/sampling/")!=std::string::npos?"sampling":"other");
  const std::string prefix="mh/"+phase+"/margin_"+std::to_string(k+1)+"/";
  const char* terms[]={"accepted","log_ratio","log_prior","log_proposal","log_knot","log_likelihood"};
  const double values[]={accepted?1.:0.,ratio,prior,proposal,knot,likelihood};
  for(int j=0;j<6;++j) {
    const std::string key=prefix+terms[j]+"/";
    const double x=values[j];
    auto& c=state.counters;
    const bool first=(c[key+"n"]==0);c[key+"n"]+=1;c[key+"sum"]+=x;
    c[key+"minimum"]=first?x:std::min(c[key+"minimum"],x);
    c[key+"maximum"]=first?x:std::max(c[key+"maximum"],x);
  }
}
}
#endif
