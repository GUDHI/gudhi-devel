/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

//! [wasserstein_example]
#include <gudhi/Wasserstein.h>

#include <iomanip>
#include <iostream>
#include <limits>
#include <utility>
#include <vector>

int main() {
  using namespace Gudhi::persistence_diagram;
  using Diagram = std::vector<std::pair<double, double>>;
  Diagram x{{0, 3}, {0, 10}}, y{{0, 3}, {0, 1}};

  // Order two, Euclidean ground metric, 1% relative error, with a matching.
  auto result = wasserstein_distance_with_bounds(x, y, 2, 2, 0.01, true);
  std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
  std::cout << result.lower_bound << " <= W_2 <= " << result.upper_bound << '\n';
  for (auto [i, j] : result.matching) {
    // An index of -1 represents the diagonal.
    std::cout << i << " -> " << j << '\n';
  }
}
//! [wasserstein_example]
