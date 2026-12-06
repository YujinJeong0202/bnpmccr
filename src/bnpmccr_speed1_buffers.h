#ifndef BNPMCCR_SPEED1_BUFFERS_H
#define BNPMCCR_SPEED1_BUFFERS_H
// Owned storage: never writes through a pointer into an R argument.
// Pure STL core shared by production exports and standalone validation.
#include <vector>
#include <string>
#include <stdexcept>
#include <limits>
#include <cstddef>
#include <cstdint>
#include <cstring>
namespace bnpmccr_speed1 {
enum Kind { logical_kind=1, integer_kind=2, real_kind=3, text_kind=4 };
struct Text { std::string value; int encoding=0; bool missing=false; };
struct Cell { Kind kind=real_kind; double real=0; int integer=0; Text text; };
struct Column {
  Kind kind; std::vector<int> integers; std::vector<double> reals; std::vector<Text> texts;
  explicit Column(Kind k):kind(k){}
  void promote(Kind k, double missing_real) {
    if(k==kind)return;
    if(k==text_kind || kind==text_kind)throw std::runtime_error("SPEED1 trace cannot change a numeric column to character or vice versa.");
    if(k>kind) {
      if(k==real_kind){reals.reserve(integers.capacity());for(int v:integers)reals.push_back(v==std::numeric_limits<int>::min()?missing_real:static_cast<double>(v));integers.clear();integers.shrink_to_fit();}
      kind=k;
    }
  }
  void append(const Cell& v, double missing_real) {
    promote(v.kind,missing_real);
    if(kind==text_kind)texts.push_back(v.text);
    else if(kind==real_kind)reals.push_back(v.kind==real_kind?v.real:(v.integer==std::numeric_limits<int>::min()?missing_real:static_cast<double>(v.integer)));
    else integers.push_back(v.integer);
  }
};
class Table {
public:
  std::vector<std::string> names; std::vector<Column> columns; std::size_t rows=0;
  void append(const std::vector<std::string>& fields,const std::vector<Cell>& cells,double missing_real) {
    if(fields.empty()||fields.size()!=cells.size())throw std::runtime_error("SPEED1 empty or inconsistent trace row.");
    if(rows==0) {names=fields;for(const Cell& c:cells)columns.emplace_back(c.kind);}
    else if(names!=fields)throw std::runtime_error("SPEED1 trace schema/order changed.");
    if(rows>=static_cast<std::size_t>(std::numeric_limits<int>::max()-1))throw std::runtime_error("SPEED1 trace row limit exceeded.");
    // Validate every type BEFORE appending any part of a row.
    for(std::size_t j=0;j<cells.size();++j)if((columns[j].kind==text_kind)!=(cells[j].kind==text_kind))throw std::runtime_error("SPEED1 incompatible trace column type.");
    for(std::size_t j=0;j<cells.size();++j)columns[j].append(cells[j],missing_real);
    ++rows;
  }
};
struct Dense {
  std::size_t rows,cols; Kind kind; std::vector<double> values;
  Dense(std::size_t nr,std::size_t nc,Kind initial,double fill):rows(nr),cols(nc),kind(initial) {
    if(nc && nr>std::numeric_limits<std::size_t>::max()/nc)throw std::runtime_error("SPEED1 matrix size overflow.");
    values.assign(nr*nc,fill);
  }
  void set(std::size_t row,const std::vector<double>& v,Kind incoming) {
    if(row>=rows || v.size()!=cols || incoming==text_kind)throw std::runtime_error("SPEED1 posterior row size/type mismatch.");
    if(cols && incoming>kind)kind=incoming;
    for(std::size_t j=0;j<cols;++j)values[row+rows*j]=v[j];
  }
};
class Samples {
public:
  std::size_t rows,at=0; std::vector<std::string> names; std::vector<Dense> matrices;
  Samples(std::size_t nr,const std::vector<std::string>& nm,const std::vector<std::size_t>& widths,
          const std::vector<Kind>& kinds,const std::vector<double>& fills):rows(nr),names(nm) {
    if(nm.size()!=widths.size()||nm.size()!=kinds.size()||nm.size()!=fills.size())throw std::runtime_error("SPEED1 posterior specification mismatch.");
    for(std::size_t j=0;j<nm.size();++j)matrices.emplace_back(nr,widths[j],kinds[j],fills[j]);
  }
  void append(const std::vector<std::vector<double> >& values,const std::vector<Kind>& kinds) {
    if(at>=rows || values.size()!=matrices.size()||kinds.size()!=matrices.size())throw std::runtime_error("SPEED1 posterior storage overflow/mismatch.");
    for(std::size_t j=0;j<matrices.size();++j)if(values[j].size()!=matrices[j].cols||kinds[j]==text_kind)throw std::runtime_error("SPEED1 posterior row width/type changed.");
    for(std::size_t j=0;j<matrices.size();++j)matrices[j].set(at,values[j],kinds[j]);
    ++at;
  }
};
}
#endif
