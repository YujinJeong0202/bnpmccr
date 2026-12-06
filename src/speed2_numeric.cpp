// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include "bnpmccr_speed2_core.h"
using namespace Rcpp;
namespace {
bool bare_matrix(SEXP x) {
  if(TYPEOF(x)!=REALSXP || !Rf_isMatrix(x) || Rf_isObject(x))return false;
  for(SEXP a=ATTRIB(x);a!=R_NilValue;a=CDR(a))if(TAG(a)!=R_DimSymbol)return false;
  return true;
}
void require_bare(SEXP x) {if(!bare_matrix(x))stop("SPEED2 expected an unclassed double matrix with no dimnames.");}
List prepared(SEXP xx,std::string name,bool inverse) {
  require_bare(xx);NumericMatrix x(xx);const int n=x.nrow();
  if(n<1 || x.ncol()!=n || !bnpmccr_speed2::finite_array(x.begin(),x.size()))
    stop("%s must be a finite numeric square matrix.",name.c_str());
  double mx=1,asym=0;
  for(int j=0;j<n;++j)for(int i=0;i<n;++i){mx=std::max(mx,std::abs(x(i,j)));asym=std::max(asym,std::abs(x(i,j)-x(j,i)));}
  if(asym>1e-10*mx)stop("%s must be symmetric.",name.c_str());
  NumericMatrix a(n,n);bnpmccr_speed2::symmetrize(x.begin(),a.begin(),n);
  Environment base=Environment::base_env();
  Function chol=base["chol"], chol2inv=base["chol2inv"], log=base["log"], sum=base["sum"];
  // Same R functions and defaults as the reference, including their LAPACK path.
  NumericMatrix u=as<NumericMatrix>(chol(a));
  NumericVector diagonal(n);for(int i=0;i<n;++i)diagonal[i]=u(i,i);
  const double ld=2.0*as<double>(sum(log(diagonal)));
  List ans=List::create(Named("A")=a,Named("inverse")=R_NilValue,Named("logdet")=ld);
  if(inverse)ans["inverse"]=chol2inv(u);
  return ans;
}
}
// [[Rcpp::export(rng = false)]]
std::string speed2Version(){return "psbprop2_numeric_storage_speed2_v1";}






