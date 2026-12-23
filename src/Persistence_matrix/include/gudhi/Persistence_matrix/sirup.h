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
  static void remove_maximal_cell(Master_RU_matrix& RU, const std::vector<Index> removeColumns, bool is_index_updated) {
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

    // Step 0: Reindex and reorder
    // Ensure indexing is absolute
    std::vector<Index> removeColumns_ordered;
    if (is_index_updated) {
      Index maxindex = removeColumns[0];
      for (int i = 1; i < removeColumns.size(); i++) {
        if (removeColumns[i] > maxindex) {
          maxindex = removeColumns[i];
        }
      }
      binary_indexed_tree bit = binary_indexed_tree(maxindex + removeColumns.size() + 1);
      for (Index k : removeColumns) {
        Index k_original = bit.find(k);
        removeColumns_ordered.push_back(k_original);
        bit.remove(k_original);
      }
    } else {
      removeColumns_ordered = removeColumns;
    };

    // Ensure highest dimensions first, earliest indices first
    std::sort(removeColumns_ordered.begin(), removeColumns_ordered.end(), [&RU](const Index& a, const Index& b) {
      if (RU.get_column_dimension(a) == RU.get_column_dimension(b)) {
        return a < b;
      } else {
        return RU.get_column_dimension(a) > RU.get_column_dimension(b);
      }
    });

    // Step 1: Execute SiRUP
    // Iterate over columns requested to remove
    for (int i = 0; i < removeColumns_ordered.size(); i++) {
      Index columnIndex = removeColumns_ordered[i];
      auto columnDim = RU.get_column_dimension(columnIndex);

      // Get row of V from its inverse U. Differs from "A" in paper, this A contains diagonal element.
      Column A = Column(U.get_column(columnIndex), nullptr);
      std::vector<Index> A_index = {columnIndex};
      std::vector<Field_element> A_entry = {1};
      for (Index col = columnIndex + 1; col < size_input; ++col) {
        auto itA = A.begin();
        while (itA != A.end() && M::get_row_index(*itA) < col) {
          ++itA;
        }
        if (itA != A.end() && M::get_row_index(*itA) == col) {
          // Record current values
          Field_element entry = op->get_characteristic() - M::get_element(*itA);
          A_index.push_back(col);
          A_entry.push_back(entry);
          // Add current row
          Column cur_row = Column(U.get_column(col), nullptr);
          cur_row *= entry;
          A += cur_row;
        }
      }

      // Construct vector of earliest-highest pivot columns. Corresponds to "B" in paper.
      std::vector<Index> B = {columnIndex};
      auto itA = A_index.begin();
      auto itAe = A_entry.begin();
      itA++;
      while (itA != A_index.end() && !R.is_zero_column(*itA)) {
        Index b = R.get_pivot(*itA);
        if (b < R.get_pivot(B.back())) {
          B.push_back(*itA);
        }
        itA++;
      }
      if (itA != A_index.end()) {
        B.push_back(*itA);
      }

      // Column addition case 1: column has not been added to other columns
      if (A_index.size() == 1) {
        if (!R.is_zero_column(columnIndex)) {
          auto& itBar = RU.indexToBar_.at(columnIndex);
          itBar->death = nullDeath;
          RU.indexToBar_.try_emplace(itBar->birth,
                                     itBar);  // Ask Hannah: is this necessary?
        } else {
          RU.barcode_.erase(RU.indexToBar_[columnIndex]);
        }
      }
      // Column addition case 2: column has been added to other columns
      else {
        itA = A_index.end();
        itAe = A_entry.end();
        itA--;
        itAe--;
        bool targetInB = false;
        bool targetIsZeroCol = false;
        while (itA != A_index.begin()) {
          auto itB = B.begin();

          // Case 2.1: target is zero column
          if (R.is_zero_column(*itA)) {
            itB = std::prev(B.end());
            if (*itB == *itA) {
              itB--;
              targetInB = true;
            }
            targetIsZeroCol = true;
          }

          // Case 2.2: target is nonzero column
          else {
            Index k = R.get_pivot(*itA);
            while ((R.get_pivot(*itA) > k) && (R.get_pivot(*itB) != -1)) {
              itB++;
            }
            if (*itB == M::get_row_index(*itA)) {
              itB--;
              targetInB = true;
            }
          }

          // Perform addition (backwards on U)
          R.multiply_target_and_add_to(*itB, *itAe, *itA);
          U.multiply_target_and_add_to(*itA, *itAe, *itB);
          itA--;
          itAe--;
        }
      }

      // Ensure columns are zero
      R.zero_column(columnIndex);
      U.zero_column(columnIndex);
      removedColumns.insert(columnIndex);
    }

    // Step 2: Clear the rows and columns
    int shift = 0;

    // Swap all rows in one sweep
    if (removedColumns.size() > 0) {
      auto it_rc = removedColumns.begin();
      bool at_rc_end = false;
      for (int i = *it_rc; i < size_input; i++) {
        if (!at_rc_end && *it_rc == i) {
          shift += 1;
          it_rc++;
          if (it_rc == removedColumns.end()) {
            at_rc_end = true;
          }
        } else {
          U.swap_rows(i - shift, i);
          R.swap_rows(i - shift, i);
        }
      }
    }

    // Erase all columns in one sweep
    shift = 0;
    for (Index columnIndex : removedColumns) {
      R.erase_empty_column(columnIndex - shift);
      U.erase_empty_column(columnIndex - shift);
      shift++;
    }

    // Step 3: Recompute barcode
    RU.barcode_.clear();
    RU.indexToBar_.clear();

    for (Index i = 0; i < size_output; i++) {
      if (!(R.is_zero_column(i))) {
        auto temp = R.get_pivot(i);
        auto& barIt = RU.indexToBar_.at(R.get_pivot(i));
        barIt->death = i;
        RU.indexToBar_.try_emplace(i, barIt);
      } else {
        RU._add_bar(RU.get_column_dimension(i), i);
        RU.barcode_.back().death = nullDeath;
      }
    }
  }
};

}  // namespace persistence_matrix
}  // namespace Gudhi

#endif  // SIRUP_METHODS_H