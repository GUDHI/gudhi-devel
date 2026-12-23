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
  class binary_indexed_tree {
   private:
    Index n;
    std::vector<Index> tree;

   public:
    binary_indexed_tree(Index n) : n(n), tree(n + 1, 0) {
      for (Index i = 1; i <= n; ++i) {
        add(i, 1);
      }
    }
    void add(Index i, Index diff) {
      while (i <= n) {
        tree[i] += diff;
        i += i & -i;
      }
    }
    void remove(Index k) { add(k + 1, -1); }
    Index find(Index k) {
      Index pos = 0;
      for (Index bit = 1 << 30; bit > 0; bit >>= 1) {
        Index next = pos + bit;
        if (next <= n && tree[next] <= k) {
          pos = next;
          k -= tree[next];
        }
      }
      return pos;
    }
  };

 public:
  static void remove_maximal_cell(Master_RU_matrix &RU, std::vector<Index> removeColumns, bool is_index_updated) {
    static_assert(Master_matrix::Option_list::has_removable_columns,
                  "'remove_maximal_cell' is not implemented for the chosen options.");

    // Shorthand and containers
    auto op = RU.operators_;
    auto R = RU.reducedMatrixR_;
    auto U = RU.mirrorMatrixU_;
    using M = Master_matrix;
    std::set<Index> removedColumns;

    // Constant values
    constexpr const Index nullDeath = M::template get_null_value<Index>();
    const auto size_input = R.get_number_of_columns();
    const auto size_output = R.get_number_of_columns() - removeColumns.size();
  }
};

}  // namespace persistence_matrix
}  // namespace Gudhi

#endif  // SIRUP_METHODS_H