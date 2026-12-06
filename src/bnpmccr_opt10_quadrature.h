#ifndef BNPMCCR_OPT10_QUADRATURE_H
#define BNPMCCR_OPT10_QUADRATURE_H
#include "bnpmccr_tail_math.h"
#include "bnpmccr_opt10_mode.h"
#include <cstdint>
#include <cstring>
namespace bnpmccr_opt10 {
// Degree-18 Taylor polynomial about -1/2. For x in [-1,0], the exact
// truncation error is at most (1/2)^19/19! < 1.57e-23 (before rounding).
// This is a numerical replacement for exp, NOT a change of quadrature rule.
// All Horner operations, nodes, weights and sums remain long double.
inline long double bounded_exp(long double x,bool& used) {
  if(!(x>=-1.L && x<=0.L)) { used=false; return std::exp(x); }
  static const long double c[19]={
    1.L,1.L,1.L/2.L,1.L/6.L,1.L/24.L,1.L/120.L,1.L/720.L,
    1.L/5040.L,1.L/40320.L,1.L/362880.L,1.L/3628800.L,
    1.L/39916800.L,1.L/479001600.L,1.L/6227020800.L,
    1.L/87178291200.L,1.L/1307674368000.L,1.L/20922789888000.L,
    1.L/355687428096000.L,1.L/6402373705728000.L};
  static const long double center=std::exp(-0.5L);
  const long double t=x+0.5L;
  const long double p=c[0]+t*(c[1]+t*(c[2]+t*(c[3]+t*(c[4]+t*(c[5]+t*(c[6]+t*(c[7]+t*(c[8]+t*(c[9]+t*(c[10]+t*(c[11]+t*(c[12]+t*(c[13]+t*(c[14]+t*(c[15]+t*(c[16]+t*(c[17]+t*(c[18]))))))))))))))))));
  used=true; return center*p;
}
struct QuadratureStats {
  std::uint64_t rows=0,polynomial_nodes=0,libm_nodes=0,verified=0,byte_different=0;
  double max_abs=0,max_scaled=0;
};
inline double short_integral(long double a,long double width,Mode mode,
                             QuadratureStats* stats=nullptr) {
  if(mode==OFF) return bnpmccr_c4::short_normal_log_integral(a,width);
  static const long double node[8]={
    0.095012509837637440185319335424958L,0.281603550779258913230460501460496L,
    0.458016777657227386342419442983578L,0.617876244402643748446671764048791L,
    0.755404408355003033895101194847442L,0.865631202387831743880467897712393L,
    0.944575023073232576077988415534608L,0.989400934991649932596154173450333L};
  static const long double weight[8]={
    0.189450610455068496285396723208283L,0.182603415044923588866763667969220L,
    0.169156519395002538189312079030359L,0.149595988816576732081501730547479L,
    0.124628971255533872052476282192016L,0.095158511682492784809925107602246L,
    0.062253523938647892862843836994378L,0.027152459411754094851780572456018L};
  const long double offset=a>=0?0:((a+width)<=0?width:-a);
  const long double peak=a+offset;
  long double integral=0;
  for(int j=0;j<8;++j) for(int sign=-1;sign<=1;sign+=2) {
    const long double dx=width*(1+sign*node[j])/2-offset;
    bool polynomial=false;
    const long double value=bounded_exp(-dx*(2*peak+dx)/2,polynomial);
    integral+=weight[j]*value/2;
    if(stats) { if(polynomial) ++stats->polynomial_nodes; else ++stats->libm_nodes; }
  }
  const long double ans=-peak*peak/2-
    0.91893853320467274178032973640561764L+std::log(width)+std::log(integral);
  const double result=bnpmccr_c4::finite_double(ans,"normal interval log probability");
  if(stats) ++stats->rows;
  if(mode==VERIFY) {
    const double ref=bnpmccr_c4::short_normal_log_integral(a,width);
    const double err=std::abs(result-ref),scaled=err/(1+std::abs(ref));
    if(!std::isfinite(result) || !std::isfinite(ref) || scaled>5e-14)
      Rcpp::stop("OPT10 16-point integral differs from the libm reference beyond tolerance.");
    if(stats) {
      ++stats->verified;stats->max_abs=std::max(stats->max_abs,err);
      stats->max_scaled=std::max(stats->max_scaled,scaled);
      if(std::memcmp(&result,&ref,sizeof(double))) ++stats->byte_different;
    }
  }
  return result;
}
}
#endif
