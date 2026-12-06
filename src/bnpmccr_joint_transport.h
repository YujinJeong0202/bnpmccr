#ifndef BNPMCCR_JOINT_TRANSPORT_H
#define BNPMCCR_JOINT_TRANSPORT_H
#include <Rcpp.h>
SEXP nativeJointTransportCreate(Rcpp::Environment frame);
void nativeJointTransportStep(SEXP handle, Rcpp::Environment frame, int iteration);
Rcpp::List nativeJointTransportInfo(SEXP handle);
void nativeJointTransportProgress(SEXP handle);
#endif
