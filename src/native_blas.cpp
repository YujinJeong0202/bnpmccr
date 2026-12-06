#include "bnpmccr_native_blas.h"
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>

namespace bnpmccr_native {
void blas_gemv(bool transpose, int n, int d, const double *a, const double *x, double *result) {
  int inc = 1;
  double one = 1, zero = 0;
  F77_CALL(dgemv)(transpose ? "T" : "N", &n, &d, &one, a, &n, x, &inc, &zero, result, &inc FCONE);
}
void blas_matprod(int n, int k, int d, const double *a, const double *b, double *result) {
  int inc = 1;
  double one = 1, zero = 0;
  if (d == 1)
    F77_CALL(dgemv)("N", &n, &k, &one, a, &n, b, &inc, &zero, result, &inc FCONE);
  else if (n == 1)
    F77_CALL(dgemv)("T", &k, &d, &one, b, &k, a, &inc, &zero, result, &inc FCONE);
  else
    F77_CALL(dgemm)("N", "N", &n, &d, &k, &one, a, &n, b, &k, &zero, result, &n FCONE FCONE);
}
void blas_gram(int n, int d, const double *a, double *result) {
  double one = 1, zero = 0;
  F77_CALL(dsyrk)("U", "T", &d, &n, &one, a, &n, &zero, result, &d FCONE FCONE);
}
void blas_backsolve(int n, const double *u, double *rhs) {
  int nrhs = 1;
  double one = 1;
  F77_CALL(dtrsm)("L", "U", "N", "N", &n, &nrhs, &one, u, &n, rhs, &n FCONE FCONE FCONE FCONE);
}
int lapack_chol(int n, double *a) {
  int info;
  F77_CALL(dpotrf)("U", &n, a, &n, &info FCONE);
  return info;
}
int lapack_chol_inverse(int n, double *a) {
  int info;
  F77_CALL(dpotri)("U", &n, a, &n, &info FCONE);
  return info;
}
void blas_right_upper(int n, const double *u, double *a) {
  double one = 1;
  F77_CALL(dtrmm)("R", "U", "N", "N", &n, &n, &one, u, &n, a, &n FCONE FCONE FCONE FCONE);
}
int lapack_qr(int n, int d, double *a, int *pivot, double *tau, double *work, int lwork) {
  int info;
  F77_CALL(dgeqp3)(&n, &d, a, &n, pivot, tau, work, &lwork, &info);
  return info;
}
int lapack_q(int n, int d, double *a, double *tau, double *q, double *work, int lwork) {
  int info;
  F77_CALL(dormqr)("L", "N", &n, &d, &d, a, &n, tau, q, &n, work, &lwork, &info FCONE FCONE);
  return info;
}
} // namespace bnpmccr_native
