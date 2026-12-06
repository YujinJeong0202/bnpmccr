#ifndef BNPMCCR_NATIVE_BLAS_H
#define BNPMCCR_NATIVE_BLAS_H

// Keep the R BLAS declarations in a separate translation unit. Including
// R_ext/Lapack.h next to Armadillo also declares unrelated complex symbols
// with conflicting C linkage on some platforms.
namespace bnpmccr_native {
void blas_gemv(bool transpose, int n, int d, const double *a, const double *x, double *result);
void blas_matprod(int n, int k, int d, const double *a, const double *b, double *result);
void blas_gram(int n, int d, const double *a, double *result);
void blas_backsolve(int n, const double *u, double *rhs);
int lapack_chol(int n, double *a);
int lapack_chol_inverse(int n, double *a);
void blas_right_upper(int n, const double *u, double *a);
int lapack_qr(int n, int d, double *a, int *pivot, double *tau, double *work, int lwork);
int lapack_q(int n, int d, double *a, double *tau, double *q, double *work, int lwork);
} // namespace bnpmccr_native
#endif
