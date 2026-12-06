#ifndef UPDATEZCURRGAMMA2_H
#define UPDATEZCURRGAMMA2_H

#include <RcppArmadillo.h>

arma::mat updateZCurrGamma2(
  const arma::mat& Y,
  const arma::mat& WB,
  const arma::mat& ZCurr,
  const arma::vec& gammaAlpha,
  int              countgamma,
  int              k,
  SEXP             opt2_cache
);

#endif // UPDATEZCURRGAMMA2_H
