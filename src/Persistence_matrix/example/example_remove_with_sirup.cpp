/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Jānis Lazovskis
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <iostream>
#include <set>

#include <gudhi/Matrix.h>
#include <gudhi/persistence_matrix_options.h>

using Gudhi::persistence_matrix::Column_types;
using Gudhi::persistence_matrix::Default_options;

struct RU_rep_cycles_options : Default_options<Column_types::INTRUSIVE_LIST, true> {
  static const bool has_vine_update = true;
  static const bool can_retrieve_representative_cycles = true;
  static const bool has_column_and_row_swaps = true;
  static const bool has_removable_columns = true;
  static const bool has_column_pairings = true;
};

using RU_matrix = Gudhi::persistence_matrix::Matrix<RU_rep_cycles_options>;

void print_current_representative_cycles(const RU_matrix& M) {
  const auto& rc = M.get_all_representative_cycles();
  for (const auto& cycle : rc) {
    std::cout << M.get_column_dimension(cycle[0]);
    std::cout << "-cycle: ";
    for (auto index : cycle) {
      std::cout << index << ", ";
    }
    std::cout << "\n";
  }
}

void remove_with_sirup() {
  // Construct Example 3.1 from source "Pruning vineyards" paper 10.3934/fods.2026007
  RU_matrix mp({{}, {}, {}, {}, {}, {}, {}, {}, {}, {}, {0,8}, {5,8}, {0,9}, {8,9}, {6,8}, {2,8}, {4,8}, {7,8}, {0,7}, {1,8}, {3,8}});

  std::cout << "Barcode at input:\n";
  // std::cout << "Representative cycles at input:\n";
  const typename RU_matrix::Barcode& bc1 = mp.get_current_barcode();
  for (auto bar : bc1){ std::cout << bar << " " << std::endl;}
  // mp.update_all_representative_cycles();
  // print_current_representative_cycles(mp);

  std::cout << "Barcode after removing 1-cell at index 12:\n";
  // std::cout << "Representative cycles after removing 1-cell at index 12:\n";
  mp.remove_maximal_cell_sirup(12);
  const typename RU_matrix::Barcode& bc2 = mp.get_current_barcode();
  for (auto bar : bc2){ std::cout << bar << " " << std::endl;}
  // mp.update_all_representative_cycles();
  // print_current_representative_cycles(mp);

  std::cout << "Barcode after removing 1-cell at index 10:\n";
  // std::cout << "Representative cycles after removing 1-cell at index 10:\n";
  mp.remove_maximal_cell_sirup(10);
  const typename RU_matrix::Barcode& bc3 = mp.get_current_barcode();
  for (auto bar : bc3){ std::cout << bar << " " << std::endl;}
  // mp.update_all_representative_cycles();
  // print_current_representative_cycles(mp);
}

int main() { remove_with_sirup(); }
