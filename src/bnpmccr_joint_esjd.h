#ifndef BNPMCCR_JOINT_ESJD_H
#define BNPMCCR_JOINT_ESJD_H
#include <chrono>
void setJointEsjdProbeMode(bool);
namespace bnpmccr_joint_esjd {
// Save the live C RNG state, not an out-of-date .Random.seed. Each candidate
// receives the same normals, count auxiliary draws and MH uniform. Restoring
// the checkpoint isolates diagnostics from the production RNG stream.
struct ProbeRng {
  Rcpp::IntegerVector seed;
  ProbeRng():seed(0) {
    PutRNGstate();seed=Rcpp::clone(Rcpp::as<Rcpp::IntegerVector>(Rcpp::Environment::global_env()[".Random.seed"]));
    GetRNGstate();setJointEsjdProbeMode(true);
  }
  void reset() {
    PutRNGstate();Rcpp::Environment::global_env()[".Random.seed"]=Rcpp::clone(seed);GetRNGstate();
  }
  ~ProbeRng(){reset();setJointEsjdProbeMode(false);}
};
template<class Evaluate>
void probe(Rcpp::Environment frame,int margin,int iteration,int burnin,
           const std::vector<double>& eta,int old_dimension,int new_dimension,
           Evaluate evaluate) {
  using namespace Rcpp;
  if(!frame.exists("joint_esjd_state"))return;
  Environment e=frame["joint_esjd_state"];
  if(!as<bool>(e["enabled"])||iteration>burnin)return;
  List c=e["control"];
  if(iteration<as<int>(c["start"]) ||
     (iteration%as<int>(c["every"])!=0 && iteration!=burnin))return;
  NumericVector scales=c["scales"];NumericMatrix score=e["score_sum"],seconds=e["seconds_sum"];
  IntegerVector counts=e["probe_count"];int k=margin-1,K=scales.size();
  List rows=e["rows"];int at=as<int>(e["at"]);
  {
    ProbeRng rng;
    for(int turn=0;turn<K;++turn) {
      int j=(turn+counts[k])%K; // balance first-candidate cache/timing effects
      rng.reset();auto begin=std::chrono::steady_clock::now();
      List candidate=evaluate(scales[j]);
      double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
      NumericVector proposed=candidate["eta_prop"];
      double jump=0;for(int i=0;i<proposed.size();++i){double z=proposed[i]-eta[i];jump+=z*z;}
      jump/=proposed.size();double ratio=as<double>(candidate["logAccRatio"]);
      double alpha=std::exp(std::min(0.0,ratio)),value=alpha*jump;
      if(!R_FINITE(value)||!R_FINITE(elapsed)||elapsed<=0)stop("Nonfinite ESJD probe.");
      score(k,j)+=value;seconds(k,j)+=elapsed;
      rows.push_back(List::create(_["iteration"]=iteration,_["margin"]=margin,
        _["scale"]=scales[j],_["old_dimension"]=old_dimension,_["new_dimension"]=new_dimension,
        _["move"]=new_dimension==old_dimension?"same":new_dimension>old_dimension?"birth":"death",
        _["alpha"]=alpha,_["eta_jump_squared"]=jump,_["expected_jump"]=value,
        _["seconds"]=elapsed,_["log_ratio"]=ratio));++at;
    }
  }
  ++counts[k];e["rows"]=rows;e["at"]=at;
  if(as<bool>(c["select"]) &&
     (iteration%as<int>(c["update_every"])==0||iteration==burnin)) {
    int best=0;double maximum=-1;
    for(int j=0;j<K;++j) {
      double value=score(k,j)/(as<bool>(c["cost_adjust"])?seconds(k,j):double(counts[k]));
      if(value>maximum){maximum=value;best=j;}
    }
    NumericVector current=frame["coefficient_proposal_var"];double before=current[k];
    // All proposals at this iteration still use the old scale. The selected
    // fixed value takes effect at the next iteration, including burnin+1.
    if(maximum>0)current[k]=scales[best];
    List selections=e["selections"];
    selections.push_back(List::create(_["iteration"]=iteration,_["margin"]=margin,
      _["before"]=before,_["after"]=current[k],_["score"]=maximum,
      _["paired_states"]=counts[k],_["grid_boundary"]=best==0||best==K-1));
    e["selections"]=selections;e["selection_at"]=as<int>(e["selection_at"])+1;
  }
}
}
#endif
