#ifndef BNPMCCR_SPEED2_CORE_H
#define BNPMCCR_SPEED2_CORE_H
#include "bnpmccr_speed1_buffers.h"
#include <algorithm>
#include <cmath>
#include <cstring>
namespace bnpmccr_speed2 {
using bnpmccr_speed1::Kind;
using bnpmccr_speed1::logical_kind;
using bnpmccr_speed1::integer_kind;
using bnpmccr_speed1::real_kind;
using bnpmccr_speed1::text_kind;
// Views are used only during the enclosing .Call. The input R list stays rooted.
struct View {
  const double* real = nullptr;
  const int* integer = nullptr;
  std::size_t size = 0;
  Kind kind = logical_kind;
};
class RowSamples {
public:
  struct Matrix {
    std::size_t rows, cols; Kind kind; std::vector<double> values;
    Matrix(std::size_t nr, std::size_t nc, Kind k, double fill):rows(nr),cols(nc),kind(k) {
      if (nc && nr > std::numeric_limits<std::size_t>::max()/nc)
        throw std::runtime_error("SPEED2 matrix size overflow.");
      values.assign(nr*nc, fill);
    }
    double value(std::size_t row, std::size_t col) const { return values[row*cols+col]; }
    void copy_column_major(double* dest) const {
      const std::size_t tile=32;
      for (std::size_t j0=0;j0<cols;j0+=tile)
        for (std::size_t i0=0;i0<rows;i0+=tile)
          for (std::size_t j=j0;j<std::min(cols,j0+tile);++j)
            for (std::size_t i=i0;i<std::min(rows,i0+tile);++i)
              dest[i+rows*j]=values[i*cols+j];
    }
  };
  std::size_t rows, at=0;
  std::vector<std::string> names;
  std::vector<Matrix> matrices;
  RowSamples(std::size_t nr,const std::vector<std::string>& nm,
      const std::vector<std::size_t>& widths,const std::vector<Kind>& kinds,
      const std::vector<double>& fills):rows(nr),names(nm) {
    if(nr==0 || nm.size()!=widths.size() || nm.size()!=kinds.size() || nm.size()!=fills.size())
      throw std::runtime_error("SPEED2 posterior specification mismatch.");
    for(std::size_t j=0;j<nm.size();++j) {
      if(kinds[j]<logical_kind || kinds[j]>real_kind)
        throw std::runtime_error("SPEED2 nonnumeric posterior specification.");
      matrices.emplace_back(nr,widths[j],kinds[j],fills[j]);
    }
  }
  void append(const std::vector<View>& v,double missing_real) {
    if(at>=rows || v.size()!=matrices.size())
      throw std::runtime_error("SPEED2 posterior storage overflow/mismatch.");
    // No allocations or writes until the ENTIRE incoming row has been checked.
    for(std::size_t j=0;j<v.size();++j) {
      if(v[j].size!=matrices[j].cols || v[j].kind<logical_kind || v[j].kind>real_kind)
        throw std::runtime_error("SPEED2 posterior row width/type changed.");
      if(v[j].size && ((v[j].kind==real_kind && !v[j].real) ||
                     (v[j].kind!=real_kind && !v[j].integer)))
        throw std::runtime_error("SPEED2 nonempty posterior view has no data.");
    }
    for(std::size_t j=0;j<v.size();++j) {
      Matrix& a=matrices[j];const View& x=v[j];
      if(!a.cols)continue; // A zero-width assignment must NOT promote storage type.
      if(x.kind>a.kind)a.kind=x.kind;
      double* dest=a.values.data()+at*a.cols;
      if(x.kind==real_kind)std::memcpy(dest,x.real,a.cols*sizeof(double));
      else for(std::size_t k=0;k<a.cols;++k)
        dest[k]=x.integer[k]==std::numeric_limits<int>::min()?missing_real:static_cast<double>(x.integer[k]);
    }
    ++at;
  }
};
inline bool other_columns_equal(const double* a,const double* b,std::size_t n,
                                 std::size_t m,std::size_t own) {
  if(own>=m)throw std::runtime_error("SPEED2 latent column is out of range.");
  if(a==b || !n)return true;
  for(std::size_t j=0;j<m;++j)if(j!=own &&
      std::memcmp(a+n*j,b+n*j,n*sizeof(double))!=0)return false;
  return true;
}
// Exactly the two element-wise passes in (A+t(A))/2. All reductions and
// decompositions in production remain R/base operations; no new BLAS or sum.
inline void symmetrize(const double* a,double* out,std::size_t n) {
  for(std::size_t j=0;j<n;++j)for(std::size_t i=0;i<n;++i) {
    const double add=a[i+n*j]+a[j+n*i];out[i+n*j]=add/2.0;
  }
}
inline void weighted_columns(const double* x,const double* w,double* out,
                               std::size_t n,std::size_t d) {
  for(std::size_t j=0;j<d;++j)for(std::size_t i=0;i<n;++i)out[i+n*j]=x[i+n*j]*w[i];
}
inline bool finite_array(const double* x,std::size_t n) {
  for(std::size_t i=0;i<n;++i)if(!std::isfinite(x[i]))return false;
  return true;
}
}
#endif
