#ifndef SIRUP_METHODS_H
#define SIRUP_METHODS_H

#include <gudhi/Persistence_matrix/RU_matrix.h>
#include <gudhi/Persistence_matrix/columns/entry_types.h>
#include <gudhi/Persistence_matrix/ru_pairing.h>
#include <gudhi/persistence_matrix_options.h>

namespace Gudhi {
namespace persistence_matrix {

template <class Master_matrix>
class SiRUP_methods {
  using Column = typename Master_matrix::Column;
  using Index = typename Master_matrix::Index;
  using Field_element = typename Master_matrix::Element;

 private:
  using Master_RU_matrix = typename Master_matrix::Master_RU_matrix;

 public:
  static void remove_maximal_cell(Master_RU_matrix &RU, std::vector<Index> removeColumns, bool is_index_updated) {}
};

}  // namespace persistence_matrix
}  // namespace Gudhi

#endif  // SIRUP_METHODS_H