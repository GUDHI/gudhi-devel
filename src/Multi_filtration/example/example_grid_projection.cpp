/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

#include <gudhi/Multi_parameter_filtration_value.h>
#include <gudhi/Multi_filtration/Flat_array_filtration.h>

// 1. snapping the values onto a coarse grid, to reduce the number of different corners
//    or to smooth the values out
// 2. going back and forth between values and integer coordinates in the grid

using Filtration_value =
    Gudhi::multi_filtration::Multi_parameter_filtration_value<Gudhi::multi_filtration::Flat_array_filtration<double> >;

int main() {
  // pre-C++20 requirement for both methods to be found
  using Gudhi::multi_filtration::compute_coordinates_in_grid;
  using Gudhi::multi_filtration::evaluate_coordinates_in_grid;

  // A 3-critical value with "ugly" (e.g. possibly noised) real values.
  Filtration_value f({0.13, 2.71});
  f.add_generator({0.52, 1.94});
  f.add_generator({1.31, 0.38});
  std::cout << "f = " << f << "\n\n";

  // One increasing list of admissible values grid[p] per parameter p.
  const std::vector<std::vector<double> > grid = {{0., 0.5, 1., 1.5}, {0., 1., 2., 3.}};

  // Snap onto the grid. Each entry moves to the nearest value of the grid (infinity if it is above all of them).
  // Different corners can collapse, in which case the value is simplified.
  Filtration_value snapped = f;
  snapped.project_onto_grid(grid, false);
  std::cout << "snapped on the grid:   " << snapped << '\n';

  // Integer coordinates in the grid (compact, and independent of the scale of the parameters), and back.
  // Useful for differentiation for example
  auto coordinates = compute_coordinates_in_grid<std::int32_t>(f, grid);
  std::cout << "coordinates in grid:   " << coordinates << '\n';
  auto back = evaluate_coordinates_in_grid<double>(coordinates, grid);
  std::cout << "evaluated from them:   " << back << '\n';
  assert(back == snapped);  // we should arrive at the same result
  std::cout << '\n';

  return 0;
}
