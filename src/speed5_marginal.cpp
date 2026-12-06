// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp11)]]
#include <RcppArmadillo.h>
using namespace Rcpp;
// Existing production functions, linked from c4_tail_exports.cpp and
// speed1_marginal.cpp. No duplicate tail/normal/interval implementation.
List countNormalBounds(const arma::vec&,const arma::vec&,const std::string&,double,SEXP);
List speed1CountPair(const List&,const IntegerVector&,const arma::mat&,int,const arma::vec&,const arma::vec&,
                    const arma::vec&,const arma::vec&,SEXP,SEXP,SEXP,SEXP);
List speed1GammaColumn(const NumericVector&,const NumericVector&,const NumericMatrix&,int,double,const IntegerVector&,const List&,SEXP,SEXP);
namespace {
double checked_sum(const NumericVector& x,Function& sum,const char* context) {
  for(R_xlen_t i=0;i<x.size();++i)if(!R_FINITE(x[i]))stop("C4: nonfinite %s; no likelihood floor applied.",context);
  const double v=as<double>(sum(x));
  if(!R_FINITE(v))stop("C4: sum overflow in %s.",context);
  return v;
}
List gamma_state(const NumericVector& y,const NumericVector& eta,const NumericMatrix& Z,int k,double parameter,
    const IntegerVector& labels,const List& invR,SEXP cache,SEXP cond,Function& sum) {
  const List a=speed1GammaColumn(y,eta,Z,k,parameter,labels,invR,cache,cond);
  const NumericVector density=a["density"],diagonal=a["diagonal"],cross=a["cross"];
  const double d=checked_sum(density,sum,"local Gamma density");
  const double s=checked_sum(diagonal,sum,"local Gamma diagonal copula term");
  const double c=checked_sum(cross,sum,"local Gamma cross copula term");
  // Match separate R operations: d + 0.5 * s - c (no contraction/reassociation).
  volatile double half=0.5*s;volatile double added=d+half;const double ll=added-c;
  return List::create(Named("loglike")=ll,Named("z")=a["z"]);
}
}
// Fuses the R orchestration of bounds -> row log probabilities -> base::sum.
// Row arrays are retained for the existing exact current-cache/latent interface.
// Runs only on the R main thread; deliberately NOT an OpenMP worker.


// Same two-entry policy as SPEED1, in the same lookup/insert order. Values
// remain R-owned and immutable. No persistent pointers or unchecked snapshots.
namespace {
SEXP speed8_lookup(SEXP context,const NumericVector& eta) {
  if(Rf_isNull(context))return R_NilValue;
  Environment e(context);List entries=e["entries"];
  for(R_xlen_t i=0;i<entries.size();++i) {
    List entry=entries[i];
    // identical(num.eq=FALSE, single.NA=FALSE), with all other R defaults.
    if(R_compute_identical(entry["eta"],eta,
        IDENT_NUM_AS_BITS | IDENT_NA_AS_BITS | IDENT_USE_CLOENV)) {
      e["hits"]=as<int>(e["hits"])+1;
      return entry["value"];
    }
  }
  e["misses"]=as<int>(e["misses"])+1;
  return R_NilValue;
}
}

// [[Rcpp::export(rng = false)]]
std::string speed8Version() { return "column_owned_marginal_pipeline_speed8_v1"; }

// The caller checks the immutable conditioning scope once at each transition
// boundary. The existing production kernels still validate their own inputs.


// Gamma shape proposals formerly constructed a whole proposed latent matrix
// and crossed the R/C++ boundary separately for PIT, both copula terms, density
// and aggregation. Reuse the unchanged column kernel and base::sum order.

