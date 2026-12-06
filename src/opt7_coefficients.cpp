// Probe evaluations do not append production MH audit records.
static bool joint_esjd_probe_mode=false;
void setJointEsjdProbeMode(bool x){joint_esjd_probe_mode=x;}
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
#include "bnpmccr_opt7_core.h"
#include "bnpmccr_block_timing.h"
#include "bnpmccr_opt4_mode.h"
#include "bnpmccr_opt5_proposals.h"
#include <memory>
#include "bnpmccr_opt8_diagnostics.h"
#include "bnpmccr_speed5_workspace.h"

namespace {
using bnpmccr_opt7::require;
using bnpmccr_opt7::Precision;
using bnpmccr_timing::Scope;

arma::mat prior_precision(const arma::uvec& selected,const arma::mat& W,
                         const arma::mat& fixed,int p,int num_basis,
                         const arma::vec& g,bnpmccr_opt2::Workspace* cache) {
  require(selected.n_elem>=static_cast<arma::uword>(p),"missing fixed effects.");
  for(int j=0;j<p;++j) require(selected[j]==static_cast<arma::uword>(j),"fixed effects must remain included.");
  bnpmccr_opt4::PriorBlocks out(fixed,selected.n_elem,bnpmccr_opt4::FAST);
  for(int q=0;q<p;++q) {
    std::vector<arma::uword> block;
    const arma::uword lo=q*(num_basis-1), hi=(q+1)*(num_basis-1);
    for(arma::uword j=p;j<selected.n_elem;++j) {
      const arma::uword index=selected[j]-p;
      if(index>=lo && index<hi) block.push_back(index);
    }
    if(!block.empty()) out.append(bnpmccr_opt2::scaled_gram(cache,W,arma::uvec(block),1/g[q]));
  }
  return out.finish();
}

arma::vec interval_values(const arma::vec& lower,const arma::vec& upper,
                         const arma::vec& means,const arma::vec& sds,
                         bnpmccr_opt2::Workspace* cache) {
  return bnpmccr_opt2::interval_values(cache,lower,upper,means,sds);
}

double gamma_likelihood(const arma::mat& Y,const arma::vec& eta,
                        const arma::mat& z,const arma::vec& active,
                        const arma::ivec& membership,const std::vector<arma::mat>& prec,
                        int k,double shape,bnpmccr_opt2::Workspace* cache) {
  const arma::uword n=z.n_rows,m=z.n_cols;
  arma::vec first(n,arma::fill::zeros),second(n,arma::fill::zeros);
  for(arma::uword i=0;i<n;++i)
    first[i]+=std::pow(active[i],2.0)*(1.0-prec[membership[i]-1](k,k));
  // Keep the scalar product and per-row accumulation order of computeZetaGamma2.
  for(arma::uword j=0;j<m;++j) if(j!=static_cast<arma::uword>(k))
    for(arma::uword i=0;i<n;++i)
      second[i]+=active[i]*z(i,j)*prec[membership[i]-1](k,j);
  const arma::vec density=bnpmccr_opt2::gamma(cache,Y.colptr(k),eta.memptr(),n,shape,true);
  return bnpmccr_opt7::finite_sum(density)+0.5*bnpmccr_opt7::finite_sum(first)-
    bnpmccr_opt7::finite_sum(second);
}
}

// [[Rcpp::export(rng = false)]]
std::string coefficientMHOptimizationVersion() {return bnpmccr_opt7::version();}

// Only nonconjugate coefficients use this opt-in engine. Current R state is
// read-only. R commits the selected state and performs the UNCHANGED adaptation,
// g, shape/size, cutpoint, and final latent updates in their original order.
Rcpp::List updateCoefficientMHOpt7(
    int k, std::string responseType,
    const arma::mat& ZCurr, const arma::mat& WB,
    const Rcpp::List& invRCurr, const arma::ivec& membership,
    const Rcpp::List& RCurr,
    const arma::vec& gamma_current, const arma::vec& gamma_proposed,
    const arma::vec& beta_current,
    const arma::mat& totalW, const arma::mat& W,
    int p, int num_basis, const arma::vec& sub_g,
    const arma::mat& blockPriorInv, const arma::vec& Rh,
    const arma::mat& Y, const arma::vec& proposal_scale,
    const arma::vec& dcorrection, double parameter, double logpriorgamma,
    SEXP opt2_cache=R_NilValue, SEXP opt3d_cache=R_NilValue,
    SEXP opt4_margin=R_NilValue, bool verify=false, SEXP opt9_design=R_NilValue, SEXP speed5_design=R_NilValue) {
  using namespace bnpmccr_opt7;
  Scope total_timer("cpp_coefficient_mh");
  const arma::uword n=ZCurr.n_rows,m=ZCurr.n_cols;
  const bool gamma=responseType=="gamma", binomial=responseType=="binomial";
  require(gamma || binomial || responseType=="negative binomial","unsupported coefficient response.");
  require(k>=0 && k<static_cast<int>(m) && n>0,"invalid coefficient margin.");
  require(Y.n_rows==n && Y.n_cols==m && WB.n_rows==n && WB.n_cols==m &&
    membership.n_elem==n && totalW.n_rows==n && W.n_rows==n && Rh.n_elem==n &&
    proposal_scale.n_elem==n && dcorrection.n_elem==n,"coefficient dimensions differ.");
  require(p>0 && num_basis>=2 && sub_g.n_elem==static_cast<arma::uword>(p) &&
    blockPriorInv.n_rows==static_cast<arma::uword>(p) && blockPriorInv.n_cols==static_cast<arma::uword>(p) &&
    W.n_cols==static_cast<arma::uword>(p*(num_basis-1)) && totalW.n_cols==p+W.n_cols &&
    gamma_current.n_elem==totalW.n_cols && gamma_proposed.n_elem==totalW.n_cols,
    "coefficient design/prior dimensions differ.");
  require(proposal_scale.is_finite() && arma::all(proposal_scale>0) &&
    Rh.is_finite() && arma::all(Rh>0) && sub_g.is_finite() && arma::all(sub_g>0) &&
    std::isfinite(parameter) && (binomial ? parameter>=0 : parameter>0) && std::isfinite(logpriorgamma),"invalid coefficient scale.");
  require(gamma_current.is_finite() && gamma_proposed.is_finite() &&
    arma::all((gamma_current==0)+(gamma_current==1)) &&
    arma::all((gamma_proposed==0)+(gamma_proposed==1)),"knot indicators must be binary.");
  const arma::uvec ic=arma::find(gamma_current>0),ip=arma::find(gamma_proposed>0);
  require(beta_current.n_elem==ic.n_elem && beta_current.is_finite(),"current coefficient dimensions differ.");
  const bool same=ic.n_elem==ip.n_elem && arma::all(ic==ip);
  bnpmccr_timing::count("coefficient_calls");
  bnpmccr_timing::count(same ? "same_model_calls" : "changed_model_calls");
  bnpmccr_timing::count("proposed_dimension_sum",ip.n_elem);
  bnpmccr_timing::count("current_dimension_sum",ic.n_elem);
  bnpmccr_opt2::Workspace* cache=bnpmccr_opt2::workspace(opt2_cache);
  bnpmccr_opt2::prepare_gram(cache,W,num_basis-1,opt9_design);
  std::vector<arma::mat> prec(invRCurr.size());std::vector<bool> ready(invRCurr.size(),false);
  const auto speed5_mode=bnpmccr_speed5::mode_from_R("selected");
  auto* speed5_cache=bnpmccr_speed5::selected_handle(speed5_design);
  std::shared_ptr<const arma::mat> proposed_design,current_design_owner;
  arma::mat Pp,Pc,Vp,Vc;
  arma::vec zeta(n,arma::fill::zeros),working(n),weight(n),rhs;
  Precision prior_p,post_p;std::unique_ptr<Precision> prior_c,post_c;
  {
    Scope stage("design_prior_rhs");
    for(arma::uword i=0;i<n;++i) {
      const int h=membership[i]-1;
      require(h>=0 && h<static_cast<int>(prec.size()),"invalid membership label.");
      if(!ready[h]) {
        prec[h]=Rcpp::as<arma::mat>(invRCurr[h]);ready[h]=true;
        require(prec[h].n_rows==m && prec[h].n_cols==m && prec[h].is_finite(),"invalid component precision.");
      }
      for(arma::uword j=0;j<m;++j) if(j!=static_cast<arma::uword>(k))
        zeta[i]+=ZCurr(i,j)*prec[h](k,j)/proposal_scale[i];
    }
    working=proposal_scale%ZCurr.col(k)+WB.col(k);
    weight=Rh/arma::square(proposal_scale);
    proposed_design=bnpmccr_speed5::selected(speed5_cache,totalW,ip,0,speed5_mode);
    current_design_owner=same ? proposed_design : bnpmccr_speed5::selected(speed5_cache,totalW,ic,0,speed5_mode);
    const arma::mat& Wp=*proposed_design;
    Pp=prior_precision(ip,W,blockPriorInv,p,num_basis,sub_g,cache);
    if(!same) Pc=prior_precision(ic,W,blockPriorInv,p,num_basis,sub_g,cache);
    Vp=Wp.t()*(Wp.each_col()%weight)+Pp;
    rhs=Wp.t()*(weight%working+zeta);
  }
  const arma::mat& Wp=*proposed_design;
  const arma::mat& Wc=*current_design_owner;
  arma::vec mp,bp,eta_prop;
  {
    Scope stage("forward_factor_draw");
    prior_p.factor(Pp);post_p.factor(Vp);mp=post_p.mean(rhs);
    const arma::vec noise=arma::randn<arma::vec>(ip.n_elem);
    bp=mp+post_p.noise(noise);eta_prop=Wp*bp;
  }
  arma::vec z_prop,lo_p,hi_p,lo_c,hi_c,working_prop;
  {
    Scope stage("proposal_latent_tail");
    if(gamma) {
      z_prop=bnpmccr_opt2::gamma(cache,Y.colptr(k),eta_prop.memptr(),n,parameter);
      working_prop=proposal_scale%dcorrection%z_prop+eta_prop;
    } else {
      const arma::mat bounds=bnpmccr_opt2::count(cache,Y.colptr(k),eta_prop.memptr(),n,parameter,binomial);
      lo_p=bounds.col(0);hi_p=bounds.col(1);
      const arma::mat auxiliary=bnpmccr_opt5::count_proposal_column(
        RCurr,membership,ZCurr,k,lo_p,hi_p,opt3d_cache,opt4_margin);
      working_prop=proposal_scale%auxiliary.col(0)+eta_prop;
    }
  }
  arma::vec mc,rhs_c;
  {
    Scope stage("reverse_factor_mean");
    const arma::mat& current_design=same ? Wp : Wc;
    if(!same) {
      Vc=current_design.t()*(current_design.each_col()%weight)+Pc;
      prior_c.reset(new Precision(Pc));post_c.reset(new Precision(Vc));
    }
    rhs_c=current_design.t()*(weight%working_prop+zeta);
    mc=(same ? post_p : *post_c).mean(rhs_c); // Never reuse the forward mean.
  }
  double llp,llc;
  {
    Scope stage("likelihood");
    if(gamma) {
      llp=gamma_likelihood(Y,eta_prop,ZCurr,z_prop,membership,prec,k,parameter,cache);
      llc=gamma_likelihood(Y,WB.col(k),ZCurr,ZCurr.col(k),membership,prec,k,parameter,cache);
    } else {
      const arma::vec eta_current=WB.col(k);
      const arma::mat bounds=bnpmccr_opt2::count(cache,Y.colptr(k),eta_current.memptr(),n,parameter,binomial);
      lo_c=bounds.col(0);hi_c=bounds.col(1);
      bnpmccr_opt2::pin_count(cache,k,Y.colptr(k),eta_current.memptr(),n,parameter,binomial,bounds);
      const auto* moments=bnpmccr_opt4::checked_moments(opt4_margin,RCurr,membership,ZCurr,k,opt3d_cache);
      arma::vec local_means,local_sds;
      if(!moments) {
        const auto conditional=bnpmccr_c4::make_conditionals(RCurr,m,k,opt3d_cache);
        local_means.set_size(n);local_sds.set_size(n);
        for(arma::uword i=0;i<n;++i) {
          const int h=bnpmccr_c4::component_index(membership[i],conditional.size());
          local_means[i]=bnpmccr_c4::conditional_mean(ZCurr,i,conditional[h]);
          local_sds[i]=conditional[h].sd;
        }
      }
      const arma::vec& means=moments ? moments->means : local_means;
      const arma::vec& sds=moments ? moments->sds : local_sds;
      llc=finite_sum(interval_values(lo_c,hi_c,means,sds,cache));
      llp=finite_sum(interval_values(lo_p,hi_p,means,sds,cache));
    }
    require(std::isfinite(llp) && std::isfinite(llc),"nonfinite coefficient likelihood.");
  }
  GaussianTerms terms;double ratio;
  {
    Scope stage("gaussian_mh_terms");
    terms=gaussian_terms(prior_p,same ? prior_p : *prior_c,post_p,same ? post_p : *post_c,
                         bp,beta_current,mp,mc);
    ratio=(terms.correction()+logpriorgamma)+llp-llc;
    require(std::isfinite(ratio),"nonfinite MH ratio.");
  }
  if(verify) {
    Scope stage("verification");
    // Original expressions and explicit covariance inverses at this same state.
    const arma::mat Vref=(Wp.t()*arma::diagmat(1.0/arma::square(proposal_scale))*(Wp.each_col()%Rh))+Pp;
    const arma::vec bref=Wp.t()*(arma::diagmat(1.0/arma::square(proposal_scale))*(Rh%working)+zeta);
    verify_factor(post_p,Vref,bref,bp,mp);
    verify_factor(prior_p,Pp,arma::zeros<arma::vec>(ip.n_elem),bp,arma::zeros<arma::vec>(ip.n_elem));
    const arma::mat& current_design=same ? Wp : Wc;
    const arma::mat& current_prior=same ? Pp : Pc;
    const arma::mat Vrefc=(current_design.t()*arma::diagmat(1.0/arma::square(proposal_scale))*(current_design.each_col()%Rh))+current_prior;
    const arma::vec brefc=current_design.t()*(arma::diagmat(1.0/arma::square(proposal_scale))*(Rh%working_prop)+zeta);
    verify_factor(same ? post_p : *post_c,Vrefc,brefc,beta_current,mc);
    verify_factor(same ? prior_p : *prior_c,current_prior,arma::zeros<arma::vec>(ic.n_elem),beta_current,arma::zeros<arma::vec>(ic.n_elem));
    bnpmccr_timing::count("verified_coefficient_calls");
  }
  // The old driver draws exactly one acceptance uniform here, after coefficient
  // normals and (for counts) the auxiliary truncated normals. No R state mutation.
  const bool accepted=std::log(R::runif(0.0,1.0))<ratio;
  bnpmccr_timing::count("accepted_coefficient_calls",accepted ? 1 : 0);
  if(accepted && !gamma && cache && bnpmccr_opt9::mode_from_R("bounds")!=bnpmccr_opt9::OFF) {
    arma::mat selected_bounds(n,2);selected_bounds.col(0)=lo_p;selected_bounds.col(1)=hi_p;
    bnpmccr_opt2::pin_count(cache,k,Y.colptr(k),eta_prop.memptr(),n,parameter,binomial,selected_bounds);
  }
  if(!joint_esjd_probe_mode) bnpmccr_opt8::record_mh(k,accepted,ratio,terms.prior_proposed-terms.prior_current,
                         terms.reverse-terms.forward,logpriorgamma,llp-llc);
  return Rcpp::List::create(
    Rcpp::Named("Bprop")=bp,Rcpp::Named("ZTilde")=working,
    Rcpp::Named("eta_prop")=eta_prop,Rcpp::Named("z_prop")=z_prop,
    Rcpp::Named("TL")=lo_c,Rcpp::Named("TU")=hi_c,
    Rcpp::Named("TLProp")=lo_p,Rcpp::Named("TUProp")=hi_p,
    Rcpp::Named("logLikeProp")=llp,Rcpp::Named("logLike")=llc,
    Rcpp::Named("logAccRatio")=ratio,Rcpp::Named("accepted")=accepted,
    Rcpp::Named("gaussian_terms")=Rcpp::NumericVector::create(
      Rcpp::Named("prior_proposed")=terms.prior_proposed,
      Rcpp::Named("prior_current")=terms.prior_current,
      Rcpp::Named("forward")=terms.forward,Rcpp::Named("reverse")=terms.reverse));
}

// SPEED5 entry point for the fit-owned immutable design. This calls the same
// OPT7 proposal body with const references to that snapshot. Public OPT7 raw-
// matrix calls keep exact-content validation whenever a handle is supplied.
Rcpp::List speed5UpdateCoefficientMH(
    SEXP speed5_design, int k, std::string responseType,
    const arma::mat& ZCurr, const arma::mat& WB,
    const Rcpp::List& invRCurr, const arma::ivec& membership,
    const Rcpp::List& RCurr, const arma::vec& gamma_current,
    const arma::vec& gamma_proposed, const arma::vec& beta_current,
    int p, int num_basis, const arma::vec& sub_g,
    const arma::mat& blockPriorInv, const arma::vec& Rh,
    const arma::mat& Y, const arma::vec& proposal_scale,
    const arma::vec& dcorrection, double parameter, double logpriorgamma,
    SEXP opt2_cache=R_NilValue, SEXP opt3d_cache=R_NilValue,
    SEXP opt4_margin=R_NilValue, bool verify=false, SEXP opt9_design=R_NilValue) {
  auto* owner=bnpmccr_speed5::selected_handle(speed5_design);
  if(!owner)Rcpp::stop("SPEED5 coefficient update requires a live immutable design handle.");
  return updateCoefficientMHOpt7(k,responseType,ZCurr,WB,invRCurr,membership,RCurr,
    gamma_current,gamma_proposed,beta_current,owner->source(0),owner->source(1),
    p,num_basis,sub_g,blockPriorInv,Rh,Y,proposal_scale,dcorrection,parameter,logpriorgamma,
    opt2_cache,opt3d_cache,opt4_margin,verify,opt9_design,speed5_design);
}
