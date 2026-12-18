/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Marc Glisse
 *
 *    Copyright (C) 2020 Inria
 *
 *    Modification(s):
 *      - 2025/01 Vincent Rouvreau: Use nanobind instead of PyBind11 for python bindings. Merge of bottleneck.cc and
 *          wasserstein.cc, because nanobind doesn't accept 2 modules named hera
 *      - 2025/04 Hannah Schreiber: Re-add possibility of native Python sequences as input
 *      - 2026/12 cretorscouncil: Upgrade Hera and fix Wasserstein matching reconstruction
 *      - YYYY/MM Author: Description of the modification
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <vector>

#include <nanobind/nanobind.h>

#ifdef _MSC_VER
// https://github.com/grey-narn/hera/issues/3
// ssize_t is a non-standard type (well, posix)
using nanobind::ssize_t;
#endif

#include <hera/bottleneck.h>
#include <hera/wasserstein.h>

#include <python_interfaces/diagram_utils.h>
#include <python_interfaces/numpy_utils.h>

namespace nb = nanobind;

// Indices are added internally in bottleneck_distance, they are not needed in the input.
static auto _make_point(double x, double y, std::size_t) { return std::pair(x, y); };

double _bottleneck_distance(const Tensor_dgm& d1, const Tensor_dgm& d2, double delta)
{
  auto d1_view = d1.view(); // views have to live until the end of the method, as not copied in
  auto d2_view = d2.view(); // the iterator of array_to_range_of_pairs
  // I *think* the call to request() in array_to_range_of_pairs has to be before releasing the GIL.
  auto diag1 = array_to_range_of_pairs(d1_view, _make_point);
  auto diag2 = array_to_range_of_pairs(d2_view, _make_point);

  nb::gil_scoped_release release;

  if (delta == 0)
    return hera::bottleneckDistExact(diag1, diag2);
  else
    return hera::bottleneckDistApprox(diag1, diag2, delta);
}

// Unlike bottleneck, for wasserstein, we need to add the index ourselves (if we want the matching)
static auto _make_hera_point(double x, double y, std::size_t i) { return hera::DiagramPoint<double>(x, y, i); };

nb::object _wasserstein_distance(const Tensor_dgm& d1,
                                 const Tensor_dgm& d2,
                                 double wasserstein_power,
                                 double internal_p,
                                 double delta,
                                 bool return_matching)
{
  auto d1_view = d1.view(); // views have to live until the end of the method, as not copied in
  auto d2_view = d2.view(); // the iterator of array_to_range_of_pairs
  auto diag1 = array_to_range_of_pairs(d1_view, _make_hera_point);
  auto diag2 = array_to_range_of_pairs(d2_view, _make_hera_point);
  int n1 = boost::size(diag1);
  int n2 = boost::size(diag2);

  if (!(wasserstein_power >= 1 && std::isfinite(wasserstein_power)))
    throw nb::value_error("order must be finite and at least 1");
  if (!((internal_p >= 1 && std::isfinite(internal_p)) || (std::isinf(internal_p) && internal_p > 0)))
    throw nb::value_error("internal_p must be at least 1 or +inf");
  if (!(delta > 0 && std::isfinite(delta)))
    throw nb::value_error("delta must be positive and finite");

  auto check_no_nan = [](const auto& diag) {
    for (const auto& p : diag) {
      if (std::isnan(p[0]) || std::isnan(p[1])) throw nb::value_error("diagrams cannot contain NaN values");
    }
  };
  check_no_nan(diag1);
  check_no_nan(diag2);

  hera::AuctionResult<double> res;
  double dist;

  {  // No Python allowed in this section
    nb::gil_scoped_release release;

    hera::AuctionParams<double> params;
    params.wasserstein_power = wasserstein_power;
    // hera encodes infinity as -1...
    if (std::isinf(internal_p)) internal_p = hera::get_infinity<double>();
    params.internal_p = internal_p;
    params.delta = delta;
    if (return_matching) {
      params.return_matching = true;
      params.match_inf_points = true;
    }
    // The extra parameters are purposely not exposed for now.
    res = hera::wasserstein_cost_detailed(diag1, diag2, params);
    dist = std::pow(res.cost, 1. / params.wasserstein_power);
  }

  if (!return_matching) return nb::cast(dist);

  if (dist == std::numeric_limits<double>::infinity()) return nb::make_tuple(dist, nb::none());

  std::vector<std::array<int, 2>> pairs;
  pairs.reserve(n1 + n2);
  for (auto [i, j] : res.matching_a_to_b_)
    if (i >= 0 || j >= 0) pairs.push_back({std::max(i, -1), std::max(j, -1)});

  // Hera checks the multiplicities of (-inf, +inf) and (+inf, -inf)
  // but omits their matches. Keep the two orientations separate.
  std::array<std::vector<int>, 2> corners;
  for (const auto& p : diag1) {
    int i = p.get_id();
    if (res.matching_a_to_b_.count(i)) continue;
    if (p[0] != p[1] && std::isinf(p[0]) && std::isinf(p[1]))
      corners[p[0] > 0 ? 1 : 0].push_back(i);
    else
      // An input on the diagonal, or a finite point facing an empty finite part.
      pairs.push_back({i, -1});
  }
  for (const auto& p : diag2) {
    int j = p.get_id();
    if (res.matching_b_to_a_.count(j)) continue;
    if (p[0] != p[1] && std::isinf(p[0]) && std::isinf(p[1])) {
      auto& ids = corners[p[0] > 0 ? 1 : 0];
      if (ids.empty()) throw std::runtime_error("Inconsistent Hera matching at infinity");
      pairs.push_back({ids.back(), j});
      ids.pop_back();
    } else {
      pairs.push_back({-1, j});
    }
  }
  if (!corners[0].empty() || !corners[1].empty())
    throw std::runtime_error("Inconsistent Hera matching at infinity");

  return nb::make_tuple(dist, _wrap_as_numpy_array(std::move(pairs)));
}

NB_MODULE(_hera_ext, m)
{
  m.attr("__license__") = "BSD 3-Clause";
  m.def("_bottleneck_distance", &_bottleneck_distance);
  m.def("_wasserstein_distance", &_wasserstein_distance);
}
