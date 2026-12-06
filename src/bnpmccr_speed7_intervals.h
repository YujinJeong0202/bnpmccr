#ifndef BNPMCCR_SPEED7_INTERVALS_H
#define BNPMCCR_SPEED7_INTERVALS_H
#include "bnpmccr_opt10_quadrature.h"
namespace bnpmccr_speed7 {
enum Mode { OFF=0, VERIFY=1, FAST=2 };
inline const char* version(){return "paired_exact_interval_arithmetic_speed7_v1";}
inline Mode mode_from_R() {
  return FAST;
}
// Same degree-18 coefficients, center, 16 nodes, weights, long-double arithmetic
// and forward accumulation as OPT10. Two independent Horner chains share a
// coefficient loop; each chain retains the original multiplication/addition order.
// No new polynomial, tolerance, reduction, FMA, or RNG. Invalid exponents retain
// the original std::exp fallback. This numeric worker never calls R/Rcpp.
inline bool paired_integral(long double a,long double width,double& result,
                            bnpmccr_opt10::QuadratureStats& stats) noexcept {
  static const long double c[19]={
    1.L,1.L,1.L/2.L,1.L/6.L,1.L/24.L,1.L/120.L,1.L/720.L,
    1.L/5040.L,1.L/40320.L,1.L/362880.L,1.L/3628800.L,
    1.L/39916800.L,1.L/479001600.L,1.L/6227020800.L,
    1.L/87178291200.L,1.L/1307674368000.L,1.L/20922789888000.L,
    1.L/355687428096000.L,1.L/6402373705728000.L};
  static const long double center=std::exp(-0.5L);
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
  std::uint64_t polynomial_nodes=0,libm_nodes=0;
  for(int base=0;base<16;base+=2) {
    long double t[2],p[2],x[2];bool polynomial[2];
    for(int lane=0;lane<2;++lane){
      const int j=(base+lane)/2,sign=(base+lane)%2==0?-1:1;
      const long double dx=width*(1+sign*node[j])/2-offset;
      x[lane]=-dx*(2*peak+dx)/2;
      polynomial[lane]=(x[lane]>=-1.L && x[lane]<=0.L);
      t[lane]=polynomial[lane]?x[lane]+0.5L:0;
      p[lane]=c[18];
    }
    for(int q=17;q>=0;--q)
      for(int lane=0;lane<2;++lane)p[lane]=c[q]+t[lane]*p[lane];
    for(int lane=0;lane<2;++lane){
      const long double v=polynomial[lane]?center*p[lane]:std::exp(x[lane]);
      integral+=weight[(base+lane)/2]*v/2;
      if(polynomial[lane]) ++polynomial_nodes; else ++libm_nodes;
    }
  }
  const long double ans=-peak*peak/2-
    0.91893853320467274178032973640561764L+std::log(width)+std::log(integral);
  result=static_cast<double>(ans);
  if(!std::isfinite(ans) || !std::isfinite(result)) return false;
  ++stats.rows; stats.polynomial_nodes+=polynomial_nodes; stats.libm_nodes+=libm_nodes;
  return true;
}

}
#endif
