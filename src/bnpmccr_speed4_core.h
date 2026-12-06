#ifndef BNPMCCR_SPEED4_CORE_H
#define BNPMCCR_SPEED4_CORE_H
#include <cstddef>
#include <cstring>
#include <limits>
#include <stdexcept>
namespace bnpmccr_speed4 {
inline bool same_column(const double* vector, std::size_t length,
                        const double* matrix, std::size_t rows,
                        std::size_t columns, std::size_t column) {
  if(column >= columns) throw std::out_of_range("SPEED4 column outside matrix.");
  if(rows && (columns > std::numeric_limits<std::size_t>::max()/rows ||
      rows > std::numeric_limits<std::size_t>::max()/sizeof(double)))
    throw std::overflow_error("SPEED4 matrix extent overflow.");
  if(length != rows) return false;
  if(!rows) return true;
  if(!vector || !matrix) throw std::invalid_argument("SPEED4 null nonempty array.");
  return std::memcmp(vector,matrix+rows*column,rows*sizeof(double)) == 0;
}
}
#endif
