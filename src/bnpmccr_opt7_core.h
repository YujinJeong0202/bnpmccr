#ifndef BNPMCCR_OPT7_CORE_H
#define BNPMCCR_OPT7_CORE_H
#include <armadillo>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>
namespace bnpmccr_opt7 {
inline const char* version() {return "coefficient_mh_precision_opt7_v1";}
inline void require(bool ok,const std::string& message) {
  if(!ok) throw std::runtime_error("OPT7: "+message);
}
inline double finite_sum(const arma::vec& x) {
  long double result=0;
  for(arma::uword i=0;i<x.n_elem;++i) {
    require(std::isfinite(x[i]),"nonfinite likelihood entry; no probability floor used.");
    result+=static_cast<long double>(x[i]);
  }
  const double out=static_cast<double>(result);
  require(std::isfinite(out),"likelihood sum overflow.");return out;
}
inline double relative_error(const arma::mat& a,const arma::mat& b) {
  if(a.n_rows!=b.n_rows || a.n_cols!=b.n_cols) return arma::datum::inf;
  if(!a.n_elem) return 0;
  return arma::norm(a-b,"inf")/(1+std::max(arma::norm(a,"inf"),arma::norm(b,"inf")));
}
// P = D U' U D. Diagonal equilibration changes coordinates, not the precision.
// All solves are triangular; no pseudoinverse, ridge, clipping, or SPD repair.
class Precision {
  arma::mat U_;
  arma::vec scale_;
  double logdet_=0;
public:
  Precision()=default;
  explicit Precision(const arma::mat& P) {factor(P);}
  void factor(const arma::mat& P) {
    require(P.n_rows==P.n_cols && P.n_rows>0 && P.is_finite(),"invalid precision.");
    const arma::vec diag=P.diag();require(arma::all(diag>0),"nonpositive precision diagonal.");
    scale_=1/arma::sqrt(diag);
    arma::mat A=0.5*(P+P.t());A.each_col()%=scale_;A.each_row()%=scale_.t();
    A=0.5*(A+A.t());
    require(arma::chol(U_,A,"upper"),"precision Cholesky failed; no ridge fallback.");
    logdet_=2*arma::sum(arma::log(U_.diag()))-2*arma::sum(arma::log(scale_));
    require(std::isfinite(logdet_),"precision determinant overflow.");
  }
  arma::uword dimension() const {return U_.n_cols;}
  arma::vec mean(const arma::vec& rhs) const {
    require(rhs.n_elem==dimension() && rhs.is_finite(),"invalid Gaussian right hand side.");
    arma::vec tmp,result;
    require(arma::solve(tmp,arma::trimatl(U_.t()),scale_%rhs,
            arma::solve_opts::fast+arma::solve_opts::no_approx),"forward triangular solve failed.");
    require(arma::solve(result,arma::trimatu(U_),tmp,
            arma::solve_opts::fast+arma::solve_opts::no_approx),"backward triangular solve failed.");
    result%=scale_;require(result.is_finite(),"Gaussian mean overflow.");return result;
  }
  arma::vec noise(const arma::vec& standard_normal) const {
    require(standard_normal.n_elem==dimension() && standard_normal.is_finite(),"invalid Gaussian noise.");
    arma::vec out;
    require(arma::solve(out,arma::trimatu(U_),standard_normal,
            arma::solve_opts::fast+arma::solve_opts::no_approx),"Gaussian sampling solve failed.");
    out%=scale_;require(out.is_finite(),"Gaussian sampling overflow.");return out;
  }
  double log_density(const arma::vec& residual) const {
    require(residual.n_elem==dimension() && residual.is_finite(),"invalid Gaussian residual.");
    const arma::vec white=U_*(residual/scale_);
    const double result=0.5*(logdet_-dimension()*std::log(2*arma::datum::pi)-arma::dot(white,white));
    require(std::isfinite(result),"Gaussian log density overflow.");return result;
  }
  double logdet() const {return logdet_;}
  // Validation only; fast production code never calls this method.
  arma::mat covariance() const {
    arma::mat N;require(arma::solve(N,arma::trimatu(U_),arma::eye(dimension(),dimension()),
            arma::solve_opts::fast+arma::solve_opts::no_approx),"validation solve failed.");
    N.each_col()%=scale_;return N*N.t();
  }
};
inline double covariance_log_density(const arma::vec& residual,const arma::mat& covariance) {
  arma::mat U;require(arma::chol(U,0.5*(covariance+covariance.t())),"reference covariance Cholesky failed.");
  arma::vec w;require(arma::solve(w,arma::trimatl(U.t()),residual,
      arma::solve_opts::fast+arma::solve_opts::no_approx),"reference density solve failed.");
  return -0.5*(residual.n_elem*std::log(2*arma::datum::pi)+arma::dot(w,w))-arma::sum(arma::log(U.diag()));
}
struct GaussianTerms {
  double prior_proposed,prior_current,forward,reverse;
  double correction() const {return prior_proposed-prior_current-forward+reverse;}
};
inline GaussianTerms gaussian_terms(const Precision& prior_prop,const Precision& prior_cur,
                                   const Precision& forward,const Precision& reverse,
                                   const arma::vec& bp,const arma::vec& bc,
                                   const arma::vec& mp,const arma::vec& mc) {
  return {prior_prop.log_density(bp),prior_cur.log_density(bc),
          forward.log_density(bp-mp),reverse.log_density(bc-mc)};
}
// Verify the SAME proposed point. No second Gaussian or uniform draw occurs.
inline void verify_factor(const Precision& factor,const arma::mat& P,const arma::vec& rhs,
                          const arma::vec& at,const arma::vec& mean,double tolerance=2e-6) {
  arma::mat inverse;require(arma::inv(inverse,P),"legacy inverse failed in verification.");
  inverse=0.5*(inverse+inverse.t());
  const arma::vec expected=inverse*rhs;
  const arma::mat new_cov=factor.covariance();
  require(relative_error(mean,expected)<=tolerance,"Gaussian mean verification mismatch.");
  require(relative_error(new_cov,inverse)<=tolerance,"Gaussian covariance verification mismatch.");
  const double lp=factor.log_density(at-mean);
  const double ref=covariance_log_density(at-expected,inverse);
  require(std::abs(lp-ref)<=tolerance*(1+std::abs(ref)),"Gaussian log density verification mismatch.");
}

}
#endif
