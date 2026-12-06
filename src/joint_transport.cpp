// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_joint_transport.h"
#include "bnpmccr_tail_math.h"
#include <chrono>
#include <numeric>
using namespace Rcpp;
namespace joint_transport {
using arma::mat; using arma::vec; using arma::uvec;
const double log2pi = 1.83787706640934548356;
void need(bool x, const char* s) { if (!x) stop("Joint Gaussian/latent transport: %s",s); }
double logadd(double x,double y) {
  if (x==R_NegInf) return y; if(y==R_NegInf) return x;
  double hi=std::max(x,y),lo=std::min(x,y); return hi+std::log1p(std::exp(lo-hi));
}
// Stable Rmath log-tail difference; use the existing narrow-interval routine
// only if the subtraction is ill conditioned. No clipping or probability floor.
double interval(double lo,double hi,double mean,double sd) {
  bnpmccr_c4::validate_interval(lo,hi,mean,sd);
  if(lo==R_NegInf && hi==R_PosInf) return 0;
  double a=(lo-mean)/sd,b=(hi-mean)/sd,large,small;
  if(a>=0) { large=R::pnorm(a,0,1,false,true);small=R::pnorm(b,0,1,false,true); }
  else { large=R::pnorm(b,0,1,true,true);small=R::pnorm(a,0,1,true,true); }
  if(std::isfinite(large) && (small==R_NegInf || small-large < -1e-8))
    return bnpmccr_c4::log_subtract(large,small);
  return bnpmccr_c4::normal_log_interval(lo,hi,mean,sd);
}
struct Transport {
  mat z;
  double log_mass_ratio=0,log_jacobian=0,min_margin=R_PosInf;
};
struct Conditional {
  mat regression,L;
  vec gaussian_regression;
  double gaussian_variance;
};
std::vector<Conditional> conditionals(const List& correlations,const uvec& continuous,
                                     const uvec& discrete,int gaussian) {
  std::vector<Conditional> out(correlations.size());
  for(int h=0;h<correlations.size();++h) {
    mat R=as<mat>(correlations[h]); auto& a=out[h];
    mat cc=R.submat(continuous,continuous),invcc;
    need(arma::inv_sympd(invcc,cc),"continuous correlation block is not positive definite");
    a.regression=R.submat(discrete,continuous)*invcc;
    mat covariance=R.submat(discrete,discrete)-a.regression*R.submat(continuous,discrete);
    covariance=.5*(covariance+covariance.t());
    need(arma::chol(a.L,covariance,"lower"),"discrete conditional covariance is not positive definite");
    // continuous[0] is the Gaussian being updated; the remaining continuous
    // scores are held fixed (e.g. the Gamma probability-integral transform).
    if(continuous.n_elem==1) {
      a.gaussian_regression.set_size(0);a.gaussian_variance=R(gaussian,gaussian);
    } else {
      uvec others=continuous.tail(continuous.n_elem-1);
      mat sub=R.submat(others,others),isub;
      need(arma::inv_sympd(isub,sub),"other continuous covariance is not positive definite");
      vec cross=R.submat(others,uvec{static_cast<arma::uword>(gaussian)});
      a.gaussian_regression=isub*cross;
      a.gaussian_variance=R(gaussian,gaussian)-arma::dot(cross,a.gaussian_regression);
    }
    need(std::isfinite(a.gaussian_variance)&&a.gaussian_variance>0,"invalid conditional Gaussian variance");
  }
  return out;
}
Transport transport(const mat& Z,const vec& new_gaussian,const mat& lower,const mat& upper,
                    const IntegerVector& labels,int gaussian,const uvec& continuous,
                    const uvec& discrete,const std::vector<Conditional>& cond) {
  Transport out;out.z=Z;out.z.col(gaussian)=new_gaussian;
  long double lm=0,lj=0;
  for(arma::uword i=0;i<Z.n_rows;++i) {
    int h=labels[i]-1;need(h>=0&&h<int(cond.size()),"invalid component label");
    const auto& a=cond[h];
    vec oc(continuous.n_elem),nc(continuous.n_elem);
    for(arma::uword j=0;j<continuous.n_elem;++j)oc[j]=Z(i,continuous[j]);
    nc=oc;nc[0]=new_gaussian[i];
    vec om=a.regression*oc,nm=a.regression*nc;
    vec oe(discrete.n_elem,arma::fill::zeros),ne=oe;
    for(arma::uword j=0;j<discrete.n_elem;++j) {
      int col=discrete[j]; double oldmean=om[j],newmean=nm[j],sd=a.L(j,j);
      for(arma::uword k=0;k<j;++k) {oldmean+=a.L(j,k)*oe[k];newmean+=a.L(j,k)*ne[k];}
      double lo=lower(i,col),hi=upper(i,col),z=Z(i,col);
      need(z>lo&&z<hi,"current discrete latent value violates its bounds");
      double oldmass=interval(lo,hi,oldmean,sd),newmass=interval(lo,hi,newmean,sd);
      double logu=interval(lo,z,oldmean,sd)-oldmass;
      double logv=interval(z,hi,oldmean,sd)-oldmass;
      // Both tails are carried in log form; inverse CDF uses the smaller tail.
      double logF=logadd(R::pnorm(lo,newmean,sd,true,true),logu+newmass);
      double logS=logadd(R::pnorm(hi,newmean,sd,false,true),logv+newmass);
      bool use_lower=logF<=bnpmccr_c4::log_half();
      double lp=use_lower?logF:logS;
      need(std::isfinite(lp)&&lp<0,"transport quantile cannot be represented");
      double zz=R::qnorm(lp,newmean,sd,use_lower,true);
      need(std::isfinite(zz)&&zz>lo&&zz<hi,"transport rounded to/outside a bound; no clipping used");
      out.z(i,col)=zz;oe[j]=(z-oldmean)/sd;ne[j]=(zz-newmean)/sd;
      lm+=(long double)newmass-oldmass;
      lj+=.5L*((long double)ne[j]*ne[j]-(long double)oe[j]*oe[j])+newmass-oldmass;
      out.min_margin=std::min(out.min_margin,std::min(zz-lo,hi-zz));
    }
    if((i&1023U)==0)checkUserInterrupt();
  }
  out.log_mass_ratio=double(lm);out.log_jacobian=double(lj);return out;
}
struct Model {
  uvec selected;mat X,P,U,transform;vec mean,prior_mean;double score,logdetP,logdetH,log_coordinate_jacobian;
  vec draw() const {
    vec z(mean.n_elem);for(arma::uword j=0;j<z.n_elem;++j)z[j]=R::rnorm(0,1);
    return arma::solve(arma::trimatu(transform),mean+arma::solve(arma::trimatu(U),z));
  }
  double logprior(const vec& b) const {
    vec theta=transform*b-prior_mean;return .5*logdetP+log_coordinate_jacobian-
      .5*theta.n_elem*log2pi-.5*arma::as_scalar(theta.t()*P*theta);
  }
  double logq(const vec& b) const {
    vec e=U*(transform*b-mean);return .5*logdetH+log_coordinate_jacobian-
      .5*e.n_elem*log2pi-.5*arma::dot(e,e);
  }
};
struct State {
  bool enabled=false,verify=false,intercept_only=true;int every=1,start=1,radius=1,max_swaps=1;
  int gaussian=0,p=0,nb=0,burnin=0;double local_probability=.8;
  mat design,gram,fixed;uvec continuous,discrete;
  double seconds=0,max_inverse_error=0,max_balance_error=0;
  int scheduled=0,proposed=0,accepted=0,post_proposed=0,post_accepted=0,checks=0;
  std::vector<int> iter,k_count,swaps,changed,accept,reverse_order;
  std::vector<double> score_ratio,mass_ratio,log_alpha,inverse_error,balance_error,eta_jump,z_jump,wall;
  std::vector<std::string> before_masks,after_masks;
  explicit State(Environment frame) {
    List control=frame["gaussian_latent_transport_control"];
    enabled=as<bool>(control["enabled"]);if(!enabled)return;
    verify=as<bool>(control["verify"]);every=as<int>(control["every"]);start=as<int>(control["start"]);
    intercept_only=as<std::string>(control["coefficient_blocks"])=="intercept";
    radius=as<int>(control["radius"]);max_swaps=as<int>(control["max_swaps"]);
    local_probability=as<double>(control["local_probability"]);
    p=as<int>(frame["p"]);nb=as<int>(frame["num_basis"]);burnin=as<int>(frame["burnin"]);
    design=as<mat>(frame["totalW"]);gram=design.t()*design;fixed=as<mat>(frame["blockPriorInv"]);
    CharacterVector type=frame["responseType"];std::vector<arma::uword> c,d;
    int ng=0;for(int j=0;j<type.size();++j)if(as<std::string>(type[j])=="Gaussian") {gaussian=j;++ng;}
    need(ng==1,"exactly one Gaussian margin is required");c.push_back(gaussian);
    for(int j=0;j<type.size();++j)if(j!=gaussian) {
      std::string s=as<std::string>(type[j]);
      if(s=="gamma")c.push_back(j);
      else {need(s=="binary"||s=="ordinal"||s=="binomial"||s=="negative binomial","unsupported margin");d.push_back(j);}
    }
    continuous=uvec(c);discrete=uvec(d);need(!d.empty(),"a discrete margin is required");
    need(design.n_cols==arma::uword(p*nb),"unexpected design layout");
  }
  bool updated_column(int j) const {return !intercept_only||j==0||(j>=p&&j<p+nb-1);}
  Model model(const vec& indicator,const vec& g,const vec& weights,const vec& yadj,const vec& current_b) const {
    Model a;std::vector<arma::uword> selected;
    for(int j=0;j<p*nb;++j)if(indicator[j]>0&&updated_column(j))selected.push_back(j);
    a.selected=uvec(selected);mat raw=design.cols(a.selected);
    vec scales=arma::sqrt(arma::sum(arma::square(raw),0).t());
    need(arma::all(scales>0),"zero design column");mat scaled=raw;scaled.each_row()/=scales.t();
    // Work in QR function coordinates, avoiding squared spline condition
    // numbers. This is an exact coordinate change, not a ridge or new prior.
    need(arma::qr_econ(a.X,a.transform,scaled),"proposal design QR failed");
    a.transform.each_row()%=scales.t();
    a.log_coordinate_jacobian=arma::sum(arma::log(arma::abs(a.transform.diag())));
    int d=a.selected.n_elem;
    mat inv_transform=arma::solve(arma::trimatu(a.transform),arma::eye<mat>(d,d));
    vec prior_b(d,arma::fill::zeros);
    if(intercept_only) {
      mat constants=inv_transform.row(0);
      a.P=fixed(0,0)*(constants.t()*constants);
      for(int j=1;j<p;++j)prior_b[0]-=fixed(0,j)*current_b[j]/fixed(0,0);
    } else {
      mat constants=inv_transform.rows(0,p-1);
      a.P=constants.t()*fixed*constants;
    }
    a.prior_mean=a.transform*prior_b;
    for(int block=0;block<p;++block) {
      std::vector<arma::uword> pp;
      for(int j=0;j<d;++j)if(a.selected[j]>=arma::uword(p+block*(nb-1))&&
                            a.selected[j]<arma::uword(p+(block+1)*(nb-1)))pp.push_back(j);
      if(pp.empty())continue;
      uvec positions(pp);mat functions=raw.cols(positions)*inv_transform.rows(positions);
      a.P+=(functions.t()*functions)/g[block];
    }
    a.P=.5*(a.P+a.P.t());
    mat prior_chol;need(arma::chol(prior_chol,a.P),"coefficient prior is not positive definite");
    a.logdetP=2*arma::sum(arma::log(prior_chol.diag()));
    mat H=a.X.t()*(a.X.each_col()%weights)+a.P;
    H=.5*(H+H.t());need(arma::chol(a.U,H),"proposal precision is not positive definite");
    a.logdetH=2*arma::sum(arma::log(a.U.diag()));
    vec rhs=a.X.t()*(weights%yadj)+a.P*a.prior_mean;
    a.mean=arma::solve(arma::trimatu(a.U),arma::solve(arma::trimatl(a.U.t()),rhs));
    vec residual=yadj-a.X*a.mean;
    // Remove the common y'Wy constant before differencing collapsed scores.
    a.score=.5*(a.logdetP-a.logdetH)-.5*(arma::dot(weights,arma::square(residual))+
      arma::as_scalar((a.mean-a.prior_mean).t()*a.P*(a.mean-a.prior_mean)));
    need(std::isfinite(a.score),"nonfinite continuous-data score");return a;
  }
  std::string mask(const vec& indicator) const {
    std::string s;for(int j=1;j<nb-1;++j)s+=indicator[p+j]>0?'1':'0';return s;
  }
  void step(Environment frame,int iteration) {
    if(!enabled||iteration<start||(iteration-start)%every)return;
    auto begin=std::chrono::steady_clock::now();++scheduled;
    NumericVector allb=frame["beta_current"],allg=frame["g"];
    IntegerVector allI=as<IntegerVector>(frame["gamma_current"]);
    int offset=gaussian*p*nb;vec b(p*nb),indicator(p*nb),g(p);
    for(int j=0;j<p*nb;++j){b[j]=allb[offset+j];indicator[j]=allI[offset+j];}
    for(int j=0;j<p;++j)g[j]=allg[gaussian*p+j];
    int K=0;for(int j=1;j<nb-1;++j)K+=indicator[p+j]>0;
    if(K==0||K==nb-2)return;
    // Symmetric position kernel on all K-subsets: mixture of uniform swaps and
    // grid-local swaps (invalid local destinations are self-transitions).
    // A random power of this SAME symmetric kernel remains symmetric.
    int repeats=1+int(R::runif(0,max_swaps));vec candidate=indicator;
    for(int r=0;r<repeats;++r) {
      std::vector<int> on,off;
      for(int j=1;j<nb-1;++j)(candidate[p+j]>0?on:off).push_back(j);
      int from=on[int(R::runif(0,on.size()))],to;
      if(R::runif(0,1)<local_probability) {
        int shift=1+int(R::runif(0,radius));if(R::runif(0,1)<.5)shift=-shift;
        to=from+shift;if(to<1||to>=nb-1||candidate[p+to]>0)continue;
      } else to=off[int(R::runif(0,off.size()))];
      candidate[p+from]=0;candidate[p+to]=1;
    }
    bool differs=arma::any(candidate!=indicator);
    if(!differs)return;
    ++proposed;if(iteration>burnin)++post_proposed;
    bool backwards=R::runif(0,1)<.5;uvec order=backwards?arma::reverse(discrete):discrete;
    List R=frame["RCurr"],invR=frame["invRCurr"];
    IntegerVector labels=frame["component_membership"];
    mat Z=as<mat>(frame["latent_z"]),Y=as<mat>(frame["Y"]),eta=as<mat>(frame["linear_predictor_current"]);
    mat lower=as<mat>(frame["TL"]),upper=as<mat>(frame["TU"]);
    NumericVector d=frame["d"];double sd=d[gaussian];
    auto cond=conditionals(R,continuous,order,gaussian);
    vec weights(Z.n_rows),yadj(Z.n_rows);
    vec other_beta=b;for(int j=0;j<p*nb;++j)if(updated_column(j))other_beta[j]=0;
    vec other_eta=design*other_beta;
    for(arma::uword i=0;i<Z.n_rows;++i) {
      const auto& a=cond[labels[i]-1];double mean=0;
      for(arma::uword j=1;j<continuous.n_elem;++j)mean+=a.gaussian_regression[j-1]*Z(i,continuous[j]);
      weights[i]=1/(sd*sd*a.gaussian_variance);yadj[i]=Y(i,gaussian)-sd*mean-other_eta[i];
    }
    Model old=model(indicator,g,weights,yadj,b),next=model(candidate,g,weights,yadj,b);
    vec new_selected=next.draw(),old_selected=b.elem(old.selected);
    vec new_eta=other_eta+design.cols(next.selected)*new_selected;
    vec new_z=(Y.col(gaussian)-new_eta)/sd;
    Transport moved=transport(Z,new_z,lower,upper,labels,gaussian,continuous,order,cond);
    double score=next.score-old.score,logr=score+moved.log_mass_ratio;
    need(std::isfinite(logr),"nonfinite MH ratio");
    double inverse=NA_REAL,balance=NA_REAL;
    if(verify&&(proposed<=20||proposed%100==0)) {
      // Triangular conditional-CDF transport is inverted using the SAME order
      // and exchanged Gaussian endpoints (unlike full-conditional sweeps).
      Transport back=transport(moved.z,Z.col(gaussian),lower,upper,labels,gaussian,continuous,order,cond);
      inverse=arma::abs(back.z-Z).max();long double joint=0;
      std::vector<mat> precisions(invR.size());for(int h=0;h<invR.size();++h)precisions[h]=as<mat>(invR[h]);
      for(arma::uword i=0;i<Z.n_rows;++i) {
        vec delta=(moved.z.row(i)-Z.row(i)).t(),added=(moved.z.row(i)+Z.row(i)).t();
        joint-=.5L*arma::dot(delta,precisions[labels[i]-1]*added);
      }
      double direct=double(joint)+next.logprior(new_selected)-old.logprior(old_selected)+
        old.logq(old_selected)-next.logq(new_selected)+moved.log_jacobian;
      balance=std::abs(direct-logr);
      need(inverse<1e-7,"inverse transport check failed");
      need(std::abs(back.log_jacobian+moved.log_jacobian)<1e-6,"inverse Jacobian check failed");
      need(std::abs(back.log_mass_ratio+moved.log_mass_ratio)<1e-6,"inverse mass ratio check failed");
      if(balance>=1e-4) stop("Joint MH mismatch: iteration=%d, K=%d, direct=%.12g, simplified=%.12g, difference=%.12g, continuous=%.12g, interval=%.12g, prior=%.12g, proposal=%.12g, joint=%.12g, Jacobian=%.12g", iteration,K,direct,logr,balance,score,moved.log_mass_ratio,next.logprior(new_selected)-old.logprior(old_selected),old.logq(old_selected)-next.logq(new_selected),double(joint),moved.log_jacobian);
      max_inverse_error=std::max(max_inverse_error,inverse);max_balance_error=std::max(max_balance_error,balance);++checks;
    }
    bool take=std::log(R::runif(0,1))<logr;
    double ej=std::sqrt(arma::mean(arma::square(new_eta-eta.col(gaussian))));
    double zj=std::sqrt(arma::accu(arma::square(moved.z.cols(discrete)-Z.cols(discrete)))/(Z.n_rows*discrete.n_elem));
    if(take) {
      ++accepted;if(iteration>burnin)++post_accepted;
      NumericVector bet=clone(allb);IntegerVector ind=clone(allI);
      for(int j=0;j<p*nb;++j){if(updated_column(j))bet[offset+j]=0;ind[offset+j]=int(candidate[j]);}
      for(arma::uword j=0;j<next.selected.n_elem;++j)bet[offset+next.selected[j]]=new_selected[j];
      eta.col(gaussian)=new_eta;
      mat working=as<mat>(frame["latent_linear_predictor"]);
      for(arma::uword j=0;j<discrete.n_elem;++j)working.col(discrete[j])=eta.col(discrete[j])+moved.z.col(discrete[j]);
      working.col(gaussian)=Y.col(gaussian);
      // Commit once. All calculations above owned their buffers; rejection
      // leaves every frame object and every marginal owner unchanged.
      frame["beta_current"]=bet;frame["gamma_current"]=ind;
      frame["linear_predictor_current"]=wrap(eta);frame["latent_z"]=wrap(moved.z);
      frame["latent_linear_predictor"]=wrap(working);
    }
    double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();seconds+=elapsed;
    iter.push_back(iteration);k_count.push_back(K);swaps.push_back(repeats);changed.push_back(differs);
    accept.push_back(take);reverse_order.push_back(backwards);score_ratio.push_back(score);
    mass_ratio.push_back(moved.log_mass_ratio);log_alpha.push_back(logr);
    inverse_error.push_back(inverse);balance_error.push_back(balance);eta_jump.push_back(ej);z_jump.push_back(zj);wall.push_back(elapsed);
    before_masks.push_back(mask(indicator));after_masks.push_back(mask(candidate));
  }
  List info() const {
    List trace=List::create(_["iteration"]=iter,_["K"]=k_count,_["swap_power"]=swaps,
      _["accepted"]=accept,_["reverse_order"]=reverse_order,_["log_continuous_ratio"]=score_ratio,
      _["log_interval_ratio"]=mass_ratio,_["log_acceptance_ratio"]=log_alpha,
      _["inverse_error"]=inverse_error,_["balance_error"]=balance_error,
      _["eta_jump_rms"]=eta_jump,_["latent_jump_rms"]=z_jump,_["seconds"]=wall,
      _["mask_before"]=before_masks,_["mask_proposed"]=after_masks);
    trace.attr("class")="data.frame";trace.attr("row.names")=IntegerVector::create(NA_INTEGER,-int(iter.size()));
    return List::create(_["version"]="gaussian_discrete_rank_transport_v1_20261031",
      _["coefficient_blocks"]=intercept_only?"intercept":"all",
      _["enabled"]=enabled,_["scheduled"]=scheduled,_["proposed"]=proposed,_["accepted"]=accepted,
      _["post_proposed"]=post_proposed,_["post_accepted"]=post_accepted,
      _["seconds"]=seconds,_["verification_checks"]=checks,_["max_inverse_error"]=max_inverse_error,
      _["max_full_MH_error"]=max_balance_error,_["trace"]=trace);
  }
};
} // namespace joint_transport
SEXP nativeJointTransportCreate(Environment frame) {
  return XPtr<joint_transport::State>(new joint_transport::State(frame),true);
}
void nativeJointTransportStep(SEXP handle,Environment frame,int iteration) {
  XPtr<joint_transport::State>(handle)->step(frame,iteration);
}
List nativeJointTransportInfo(SEXP handle) {return XPtr<joint_transport::State>(handle)->info();}
void nativeJointTransportProgress(SEXP handle) {
  auto& s=*XPtr<joint_transport::State>(handle);
  if(s.enabled) REprintf("  Joint transport accepted %d / %d; post-burn-in %d / %d.\n",
    s.accepted,s.proposed,s.post_accepted,s.post_proposed);
}

// [[Rcpp::export(rng = false)]]
std::string nativeJointTransportVersion() {return "gaussian_discrete_rank_transport_v1_20261031";}

// A deterministic, small-system test interface; not used inside the MCMC loop.
// [[Rcpp::export(rng = false)]]
List jointTransportMapTest(const arma::mat& Z,const arma::vec& gaussian_proposed,
                          const arma::mat& lower,const arma::mat& upper,const List& correlations,
                          const IntegerVector& labels,bool reverse=false) {
  joint_transport::need(Z.n_cols==6,"test interface requires the six-margin toy order");
  arma::uvec c={0,1},d={2,3,4,5};if(reverse)d=arma::reverse(d);
  auto cond=joint_transport::conditionals(correlations,c,d,0);
  auto result=joint_transport::transport(Z,gaussian_proposed,lower,upper,labels,0,c,d,cond);
  return List::create(_["Z"]=result.z,_["log_jacobian"]=result.log_jacobian,
                     _["log_mass_ratio"]=result.log_mass_ratio,_["min_margin"]=result.min_margin);
}
