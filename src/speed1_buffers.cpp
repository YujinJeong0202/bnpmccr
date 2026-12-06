// [[Rcpp::plugins(cpp11)]]
#include <Rcpp.h>
#include <algorithm>
#include "bnpmccr_speed1_buffers.h"
#include "bnpmccr_speed2_core.h"
#include "bnpmccr_block_timing.h"
using namespace Rcpp;
namespace {
using namespace bnpmccr_speed1;
Kind kind_of(SEXP x) {
  switch(TYPEOF(x)){case NILSXP:return logical_kind;case LGLSXP:return logical_kind;case INTSXP:return integer_kind;case REALSXP:return real_kind;case STRSXP:return text_kind;default:stop("SPEED1 requires atomic numeric/logical/character columns.");}
  return real_kind;
}
template<class T> T& owned(SEXP x,const char* tag) {
  if(TYPEOF(x)!=EXTPTRSXP || R_ExternalPtrTag(x)!=Rf_install(tag) || !R_ExternalPtrAddr(x))stop("Invalid or expired SPEED1 buffer.");
  return *static_cast<T*>(R_ExternalPtrAddr(x));
}
bool use_row_major() {
  return true;
}
bool row_major(SEXP handle) {
  return TYPEOF(handle)==EXTPTRSXP && R_ExternalPtrTag(handle)==Rf_install("bnpmccr_speed2_samples_v1");
}
std::vector<std::string> fields_of(SEXP x) {
  SEXP nm=Rf_getAttrib(x,R_NamesSymbol);
  if(TYPEOF(nm)!=STRSXP || XLENGTH(nm)!=XLENGTH(x))stop("SPEED1 rows/specifications must be named.");
  std::vector<std::string> names;names.reserve(XLENGTH(nm));
  for(R_xlen_t j=0;j<XLENGTH(nm);++j){if(STRING_ELT(nm,j)==NA_STRING || !LENGTH(STRING_ELT(nm,j)))stop("SPEED1 empty field name.");names.emplace_back(CHAR(STRING_ELT(nm,j)));}
  return names;
}
std::vector<double> numeric_copy(SEXP x) {
  // R's C-level XLENGTH/LENGTH need not accept R_NilValue, even though
  // length(NULL) in R is zero.  A NULL is permitted only as the empty
  // replacement for an explicitly zero-column posterior matrix.
  if (x == R_NilValue) return std::vector<double>();
  const Kind k=kind_of(x);if(k==text_kind)stop("SPEED1 posterior input is not numeric.");
  std::vector<double> ans(XLENGTH(x));
  for(R_xlen_t i=0;i<XLENGTH(x);++i){if(k==real_kind)ans[i]=REAL(x)[i];else{int a=k==logical_kind?LOGICAL(x)[i]:INTEGER(x)[i];ans[i]=a==NA_INTEGER?NA_REAL:static_cast<double>(a);}}
  return ans;
}
}
// [[Rcpp::export(rng = false)]]
std::string speed1BufferVersion(){return "psbprop2_storage_reuse_speed1_v1";}
SEXP speed1TableCreate(){XPtr<bnpmccr_speed1::Table> ptr(new bnpmccr_speed1::Table(),true);R_SetExternalPtrTag(ptr,Rf_install("bnpmccr_speed1_table_v1"));return ptr;}
void speed1TableAppend(SEXP handle,List row) {
  using namespace bnpmccr_speed1;
  auto names=fields_of(row);std::vector<Cell> values;values.reserve(row.size());
  for(R_xlen_t j=0;j<row.size();++j){SEXP x=row[j];if(x == R_NilValue || XLENGTH(x)!=1 || Rf_isObject(x))stop("SPEED1 trace fields must be unclassed scalar values.");
    Cell c;c.kind=kind_of(x);
    if(c.kind==real_kind)c.real=REAL(x)[0];
    else if(c.kind==integer_kind)c.integer=INTEGER(x)[0];
    else if(c.kind==logical_kind)c.integer=LOGICAL(x)[0];
    else{SEXP ch=STRING_ELT(x,0);c.text.missing=ch==NA_STRING;if(!c.text.missing){c.text.value=CHAR(ch);c.text.encoding=static_cast<int>(Rf_getCharCE(ch));}}
    values.push_back(c);
  }
  owned<Table>(handle,"bnpmccr_speed1_table_v1").append(names,values,NA_REAL);
}
// [[Rcpp::export(rng = false)]]
Rcpp::List speed1TableFinish(SEXP handle) {
  using namespace bnpmccr_speed1;
  const Table& t=owned<Table>(handle,"bnpmccr_speed1_table_v1");List out(static_cast<R_xlen_t>(t.columns.size()));
  for(std::size_t j=0;j<t.columns.size();++j){const Column& c=t.columns[j];
    if(c.kind==real_kind){NumericVector v(static_cast<R_xlen_t>(t.rows));std::copy(c.reals.begin(),c.reals.end(),v.begin());out[j]=v;}
    else if(c.kind==integer_kind){IntegerVector v(static_cast<R_xlen_t>(t.rows));std::copy(c.integers.begin(),c.integers.end(),v.begin());out[j]=v;}
    else if(c.kind==logical_kind){LogicalVector v(static_cast<R_xlen_t>(t.rows));std::copy(c.integers.begin(),c.integers.end(),v.begin());out[j]=v;}
    else{CharacterVector v(static_cast<R_xlen_t>(t.rows));for(std::size_t i=0;i<t.rows;++i)SET_STRING_ELT(v,i,c.texts[i].missing?NA_STRING:Rf_mkCharCE(c.texts[i].value.c_str(),static_cast<cetype_t>(c.texts[i].encoding)));out[j]=v;}
  }
  out.attr("names")=wrap(t.names);out.attr("class")="data.frame";
  out.attr("row.names")=t.rows?IntegerVector::create(NA_INTEGER,-static_cast<int>(t.rows)):IntegerVector(0);
  return out;
}
// [[Rcpp::export(rng = false)]]
SEXP speed1SamplesCreate(int niter,IntegerVector widths,IntegerVector kinds,NumericVector fills) {
  using namespace bnpmccr_speed1;
  if(niter<1 || widths.size()!=kinds.size()||widths.size()!=fills.size())stop("Invalid SPEED1 posterior dimensions.");
  std::vector<std::size_t> w;std::vector<Kind> k;std::vector<double> f;
  for(R_xlen_t j=0;j<widths.size();++j){if(widths[j]<0||kinds[j]<1||kinds[j]>3)stop("Invalid SPEED1 posterior specification.");w.push_back(widths[j]);k.push_back(static_cast<Kind>(kinds[j]));f.push_back(fills[j]);}
  if(use_row_major()) {
    XPtr<bnpmccr_speed2::RowSamples> ptr(new bnpmccr_speed2::RowSamples(niter,fields_of(widths),w,k,f),true);
    R_SetExternalPtrTag(ptr,Rf_install("bnpmccr_speed2_samples_v1"));return ptr;
  }
  XPtr<Samples> ptr(new Samples(niter,fields_of(widths),w,k,f),true);R_SetExternalPtrTag(ptr,Rf_install("bnpmccr_speed1_samples_v1"));return ptr;
}
void speed1SamplesAppend(SEXP handle,List row) {
  using namespace bnpmccr_speed1;
  if(row_major(handle)) {
    auto& p=owned<bnpmccr_speed2::RowSamples>(handle,"bnpmccr_speed2_samples_v1");
    if(fields_of(row)!=p.names)stop("SPEED2 posterior field names changed.");
    std::vector<bnpmccr_speed2::View> views;views.reserve(row.size());
    for(R_xlen_t j=0;j<row.size();++j) {
      SEXP x=row[j];bnpmccr_speed2::View v;
      if(x==R_NilValue) {
        if(p.matrices[j].cols!=0)stop("SPEED2 NULL row is valid only for a zero-column field.");
        v.kind=p.matrices[j].kind;views.push_back(v);continue;
      }
      v.kind=kind_of(x);
      if(v.kind==text_kind)stop("SPEED2 posterior input is not numeric.");
      v.size=static_cast<std::size_t>(XLENGTH(x));
      if(v.kind==real_kind)v.real=REAL(x);
      else v.integer=v.kind==logical_kind?LOGICAL(x):INTEGER(x);
      views.push_back(v);
    }
    p.append(views,NA_REAL);return;
  }
  Samples& p=owned<Samples>(handle,"bnpmccr_speed1_samples_v1");
  if(fields_of(row)!=p.names)stop("SPEED1 posterior field names changed.");
  std::vector<std::vector<double> > vals;std::vector<Kind> kinds;
  for(R_xlen_t j=0;j<row.size();++j){
    SEXP x=row[j];
    if (x == R_NilValue) {
      // A zero-width R assignment such as matrix(...)[i, ] <- NULL is a
      // valid no-op.  Do not ask the R C API for LENGTH(NULL); preserve
      // the allocated matrix's original storage type.
      if (p.matrices[j].cols != 0)
        stop("SPEED1 NULL posterior row is valid only for a zero-column field.");
      kinds.push_back(p.matrices[j].kind);
      vals.emplace_back();
      continue;
    }
    kinds.push_back(kind_of(x));
    vals.push_back(numeric_copy(x));
  }
  p.append(vals,kinds);
}
// [[Rcpp::export(rng = false)]]
Rcpp::List speed1SamplesFinish(SEXP handle) {
  using namespace bnpmccr_speed1;
  if(row_major(handle)) {
    const auto& p=owned<bnpmccr_speed2::RowSamples>(handle,"bnpmccr_speed2_samples_v1");
    if(p.at!=p.rows)stop("SPEED2 refuses an incomplete posterior buffer.");
    List out(static_cast<R_xlen_t>(p.matrices.size()));
    for(std::size_t j=0;j<p.matrices.size();++j) {
      const auto& a=p.matrices[j];
      if(a.kind==real_kind) {
        NumericMatrix v(static_cast<int>(a.rows),static_cast<int>(a.cols));
        a.copy_column_major(v.begin());out[j]=v;
      } else {
        // Both integer and logical matrices retain exactly the reference storage type.
        const int type=a.kind==integer_kind?INTSXP:LGLSXP;
        Shield<SEXP> v(Rf_allocMatrix(type,static_cast<int>(a.rows),static_cast<int>(a.cols)));
        int* dest=type==INTSXP?INTEGER(v):LOGICAL(v);
        for(std::size_t c=0;c<a.cols;++c)for(std::size_t r=0;r<a.rows;++r) {
          const double value=a.value(r,c);
          dest[r+a.rows*c]=R_IsNA(value)?NA_INTEGER:static_cast<int>(value);
        }
        out[j]=static_cast<SEXP>(v);
      }
    }
    out.attr("names")=wrap(p.names);return out;
  }
  Samples& p=owned<Samples>(handle,"bnpmccr_speed1_samples_v1");
  if(p.at!=p.rows) stop("SPEED1 refuses an incomplete posterior buffer.");
  List out(static_cast<R_xlen_t>(p.matrices.size()));
  for(std::size_t j=0;j<p.matrices.size();++j){const Dense& a=p.matrices[j];
    if(a.kind==real_kind){NumericMatrix v(static_cast<int>(a.rows),static_cast<int>(a.cols));std::copy(a.values.begin(),a.values.end(),v.begin());out[j]=v;}
    else if(a.kind==integer_kind){IntegerMatrix v(static_cast<int>(a.rows),static_cast<int>(a.cols));for(std::size_t i=0;i<a.values.size();++i)v[i]=R_IsNA(a.values[i])?NA_INTEGER:static_cast<int>(a.values[i]);out[j]=v;}
    else{LogicalMatrix v(static_cast<int>(a.rows),static_cast<int>(a.cols));for(std::size_t i=0;i<a.values.size();++i)v[i]=R_IsNA(a.values[i])?NA_LOGICAL:static_cast<int>(a.values[i]);out[j]=v;}
  }
  out.attr("names")=wrap(p.names);return out;
}
// [[Rcpp::export(rng = false)]]
void speed1TimerMode(bool fast=true){
  if(bnpmccr_timing::state().running) stop("Finish the active timing session before changing SPEED1 timer mode.");
  bnpmccr_timing::state().fast_lookup=fast;
}
