#ifndef BNPMCCR_OPT4_MOMENTS_H
#define BNPMCCR_OPT4_MOMENTS_H
#include "bnpmccr_conditionals.h"
#include "bnpmccr_opt4_mode.h"
namespace bnpmccr_opt4 {
// Explicit, immutable margin-local workspace. Every use checks all dependencies
// bitwise; only the target latent column is permitted to change. Not serializable.
struct MarginMoments {
  arma::mat latent;
  std::vector<arma::mat> correlations;
  std::vector<int> membership;
  arma::vec means,sds;
  int k;
  Mode mode;
  MarginMoments(const Rcpp::List& Rlist,const Rcpp::IntegerVector& labels,
                const arma::mat& Z,int margin,SEXP opt3d_cache)
      :latent(Z),membership(labels.begin(),labels.end()),k(margin),mode(mode_from_R()) {
    using namespace bnpmccr_c4;
    require(labels.size()==static_cast<R_xlen_t>(Z.n_rows),"OPT4 membership length differs.");
    auto cond=make_conditionals(Rlist,Z.n_cols,k,opt3d_cache);
    correlations.reserve(Rlist.size());
    for(R_xlen_t h=0;h<Rlist.size();++h)
      correlations.push_back(Rcpp::as<arma::mat>(Rlist[h]));
    means.set_size(Z.n_rows);sds.set_size(Z.n_rows);
    for(arma::uword i=0;i<Z.n_rows;++i) {
      int h=component_index(labels[i],cond.size());
      means[i]=conditional_mean(Z,i,cond[h]);sds[i]=cond[h].sd;
      if((i & 1023U)==0) Rcpp::checkUserInterrupt();
    }
  }
  template<class Labels> void check(const Rcpp::List& Rlist,const Labels& labels,
                                   const arma::mat& Z,int margin,SEXP opt3d_cache) const {
    using namespace bnpmccr_c4;
    require(margin==k && Z.n_rows==latent.n_rows && Z.n_cols==latent.n_cols &&
            Rlist.size()==static_cast<R_xlen_t>(correlations.size()),
            "OPT4 stale margin workspace dimensions/index.");
    for(arma::uword i=0;i<Z.n_rows;++i)
      require(labels[i]==membership[i],"OPT4 stale margin workspace membership.");
    for(arma::uword j=0;j<Z.n_cols;++j) if(j!=static_cast<arma::uword>(k))
      require(bnpmccr_opt2::same_bytes(Z.colptr(j),latent.colptr(j),Z.n_rows),
              "OPT4 stale margin workspace conditioning latent.");
    for(R_xlen_t h=0;h<Rlist.size();++h) {
      const Rcpp::NumericMatrix R=Rcpp::as<Rcpp::NumericMatrix>(Rlist[h]);
      const arma::mat& ref=correlations[h];
      require(R.nrow()==static_cast<int>(ref.n_rows) && R.ncol()==static_cast<int>(ref.n_cols) &&
              bnpmccr_opt2::same_bytes(R.begin(),ref.memptr(),ref.n_elem),
              "OPT4 stale margin workspace correlation.");
    }
    if(mode==VERIFY) {
      auto cond=make_conditionals(Rlist,Z.n_cols,k,opt3d_cache);
      for(arma::uword i=0;i<Z.n_rows;++i) {
        int h=component_index(labels[i],cond.size());
        double mean=conditional_mean(Z,i,cond[h]);
        require(bnpmccr_opt2::same_bytes(&mean,&means[i],1) &&
                bnpmccr_opt2::same_bytes(&cond[h].sd,&sds[i],1),
                "OPT4 VERIFY conditional moments mismatch.");
        if((i & 1023U)==0) Rcpp::checkUserInterrupt();
      }
    }
  }
};
template<class Labels> inline const MarginMoments* checked_moments(
    SEXP token,const Rcpp::List& Rlist,const Labels& labels,
    const arma::mat& Z,int k,SEXP opt3d_cache) {
  if(Rf_isNull(token)) return nullptr;
  if(TYPEOF(token)!=EXTPTRSXP ||
     R_ExternalPtrTag(token)!=Rf_install("bnpmccr_opt4_margin_v1") ||
     R_ExternalPtrAddr(token)==nullptr)
    Rcpp::stop("Invalid/expired OPT4 margin workspace; recreate it in this R session.");
  Rcpp::XPtr<MarginMoments> ptr(token);
  ptr->check(Rlist,labels,Z,k,opt3d_cache);
  return ptr.get();
}
} // namespace bnpmccr_opt4
#endif
