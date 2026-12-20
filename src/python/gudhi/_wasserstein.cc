/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#include <nanobind/nanobind.h>
#include <nanobind/stl/string.h>
#include <gudhi/Wasserstein.h>
#include <python_interfaces/diagram_utils.h>
#include <python_interfaces/numpy_utils.h>

namespace nb = nanobind;
namespace pd = Gudhi::persistence_diagram;

static nb::object compute(const Tensor_dgm& x, const Tensor_dgm& y, double order, double internal_p, double delta,
                          bool matching, const std::string& method, bool return_bounds) {
  using pd::wasserstein_detail::Solver;
  Solver solver;
  if (method == "auto" || method == "refine")
    solver = Solver::automatic;
  else if (method == "auction")
    solver = Solver::auction;
  else if (method == "paths")
    solver = Solver::paths;
  else
    throw std::invalid_argument("Expected method 'auto', 'auction', 'paths' or 'refine'");

  auto point = [](double b, double d, std::size_t) { return std::pair(b, d); };
  auto vx = x.view();
  auto vy = y.view();
  auto a = array_to_range_of_pairs(vx, point);
  auto b = array_to_range_of_pairs(vy, point);
  pd::Wasserstein_result result;
  {
    nb::gil_scoped_release release;
    result = pd::wasserstein_detail::compute(a, b, order, internal_p, delta, matching, method == "refine", solver);
  }
  if (!matching) {
    if (return_bounds) return nb::make_tuple(result.lower_bound, result.upper_bound);
    return nb::cast(result.upper_bound);
  }
  nb::object pairs = nb::none();
  if (std::isfinite(result.upper_bound)) pairs = nb::cast(_wrap_as_numpy_array(std::move(result.matching)));
  if (return_bounds) return nb::make_tuple(result.lower_bound, result.upper_bound, pairs);
  return nb::make_tuple(result.upper_bound, pairs);
}

NB_MODULE(_wasserstein_ext, m) {
  m.attr("__license__") = "MIT";
  m.def("_wasserstein_distance", &compute);
}
