/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       Francois Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - 2019/06 Vincent Rouvreau : Fix doxygen warning.
 *      - 2019/08 Vincent Rouvreau: Fix issue #10 for CGAL
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef BOTTLENECK_H_
#define BOTTLENECK_H_

#include <gudhi/Graph_matching.h>
#include <gudhi/Bottleneck/Tolerance.h>
#include <gudhi/Bottleneck/Incremental_matching.h>

#include <CGAL/version.h>  // for CGAL_VERSION_NR

#include <cstdint>
#include <optional>
#include <utility>
#include <algorithm>  // for max
#include <limits>  // for numeric_limits

#include <cmath>

// Make compilation fail - required for external projects - https://github.com/GUDHI/gudhi-devel/issues/10
#if CGAL_VERSION_NR < 1041101000
# error bottleneck_distance is only available for CGAL >= 4.11
#endif

namespace Gudhi {

namespace persistence_diagram {

namespace bottleneck_detail {

// The upper endpoint is feasible. The lower endpoint is a bound and
// may itself be feasible. Keep a partial matching for larger radii.
template <typename Record = Ignore_pair>
inline double threshold_search(Persistence_graph& g, Tolerance tolerance, double lower, double upper, Graph_matching& m,
                               Record record = {}) {
  const double alpha = std::pow(g.size(), 1. / 5.);
  Graph_matching saved(m);
  unsigned probe_delay = 1;
  unsigned steps_until_probe = 0;
  while (upper > tolerance.limit(lower)) {
    // When close, try to certify optimality by testing the predecessor of upper.
    const bool probe = tolerance.exact_search() && steps_until_probe == 0 && lower >= 0.99 * upper;
    // TODO: Use std::lerp(lower, upper, 1. / alpha) when we move to C++20.
    double step = probe ? std::nextafter(upper, 0.) : force_to_double(lower + (upper - lower) / alpha);
    if (step <= lower || step >= upper) {
      step = force_to_double(lower + (upper - lower) / 2.);
      if (step <= lower || step >= upper)
        step = std::nextafter(upper, 0.);  // adjacent doubles, test zero too
    }
    m.set_r(step);
    m.match_exposed();
    while (m.multi_augment()) {}
    if (m.perfect()) {
      // In particular, a relative search must reach zero when D = 0.
      // The matching can certify this long before step reaches zero.
      // Keep the longest edge of this feasible matching before restoring the old one.
      upper = tolerance.exact_search() || tolerance.relative()
                  ? (std::max)(g.bottleneck_alive(), m.cost(record))
                  : step;
      m = saved;
    } else {
      if (probe || step == lower)
        return upper;  // the largest representable value below upper failed
      lower = step;
      saved = m;
    }
    if (probe) {
      // A feasible probe may reduce the upper bound by just one ulp. Wait
      // 1, 2, 4, ... ordinary subdivisions between probes.
      steps_until_probe = probe_delay;
      probe_delay *= 2;
    } else if (steps_until_probe > 0) {
      --steps_until_probe;
    }
  }
  return tolerance.estimate(lower, upper);
}

// Count visited tree nodes and cache lookups to limit repeated searches
// of large alternating components. The budget affects only performance.
inline constexpr std::uint64_t default_budget_per_point = 512;

template <typename Record = Ignore_pair>
inline double compute(Persistence_graph& g, Tolerance tolerance,
                      std::uint64_t budget_per_point = default_budget_per_point, Record record = {}) {
  const double lower = g.bottleneck_alive();
  const double upper = g.max_dist_to_diagonal();
  // The graph puts the smaller finite diagram on the V side.
  if (g.on_the_v_diagonal(0) || upper <= lower) return (std::max)(lower, upper);
  if (upper <= tolerance.limit(lower)) return tolerance.estimate(lower, upper);
  auto result = incremental_distance(g, tolerance, budget_per_point * g.size(), record);
  if (result.upper <= tolerance.limit(result.lower)) return tolerance.estimate(result.lower, result.upper);

  // The incremental search reached its budget. Test the working radius
  // first so we can reuse every pair, even in an approximate search.
  Graph_matching m(g, result.radius, result.pairs);
  m.match_exposed();
  while (m.multi_augment()) {}
  if (m.perfect()) return tolerance.estimate(result.lower, (std::max)(lower, m.cost(record)));
  // Only a failed test proves the working radius is a lower bound.
  return threshold_search(g, tolerance, result.radius, result.upper, m, record);
}

template <typename Persistence_diagram1, typename Persistence_diagram2>
std::pair<double, std::optional<std::pair<int, int>>> compute_with_pair(
    const Persistence_diagram1& diag1, const Persistence_diagram2& diag2,
    std::uint64_t budget_per_point = default_budget_per_point) {
  Input_indices indices;
  Persistence_graph g(diag1, diag2, 0., &indices);
  std::pair<int, int> edge;
  double d = compute(g, {0., 0.}, budget_per_point, [&](int u, int v) { edge = {u, v}; });
  if (d == 0. || !std::isfinite(d)) return {d, std::nullopt};
  if (d == g.bottleneck_alive()) return {d, indices.essential};

  // When one side is empty the scalar search returns the maximum
  // deletion cost immediately. The graph puts the nonempty side in U.
  if (g.on_the_v_diagonal(0)) {
    for (int u = 0; u < g.size(); ++u)
      if (g.get_u_point(u).distance_to_diagonal() == d) {
        edge = {u, -1};
        break;
      }
  }
  // The graph swaps the finite diagrams independently of the essential points.
  if (indices.swapped) std::swap(edge.first, edge.second);
  if (edge.first != -1) edge.first = indices.first[edge.first];
  if (edge.second != -1) edge.second = indices.second[edge.second];
  return {d, edge};
}

}  // namespace bottleneck_detail

inline double bottleneck_distance_approx(Persistence_graph& g, double e) {
  return bottleneck_detail::compute(g, {e, 0.});
}

inline double bottleneck_distance_exact(Persistence_graph& g) {
  return bottleneck_distance_approx(g, 0.);
}

/** \brief Compute the bottleneck distance with absolute and relative tolerances.
 *
 * \tparam Persistence_diagram1,Persistence_diagram2 Models of \c PersistenceDiagram.
 * \param[in] diag1 The first diagram.
 * \param[in] diag2 The second diagram.
 * \param[in] e Absolute tolerance, in the same units as the coordinates.
 * \param[in] delta Relative tolerance, e.g. 0.01 for a factor of 1.01.
 * \throws std::invalid_argument if either tolerance is negative or nonfinite.
 *
 * For finite distance \f$D\f$, the result \f$x\f$ satisfies
 * \f$|x-D| \le e + \delta \min(x,D)\f$ up to rounding error.
 * Set \c e to zero for a purely multiplicative guarantee, or both
 * tolerances to zero for the exact distance with double-precision edge weights.
 * An infinite distance is returned as infinity.
 *
 * \ingroup bottleneck_distance
 */
template <typename Persistence_diagram1, typename Persistence_diagram2>
double bottleneck_distance(const Persistence_diagram1& diag1, const Persistence_diagram2& diag2, double e, double delta) {
  bottleneck_detail::Tolerance tolerance(e, delta);
  Persistence_graph g(diag1, diag2, e);
  return bottleneck_detail::compute(g, tolerance);
}

/** \brief Compute the bottleneck distance with absolute tolerance \c e.
 *
 * Equivalent to \c bottleneck_distance(diag1,diag2,e,0.). The default is the
 * smallest positive normal double. Larger tolerances can speed up the search
 * and allow skipping short intervals. Use zero for an exact computation.
 *
 * \ingroup bottleneck_distance
 */
template <typename Persistence_diagram1, typename Persistence_diagram2>
double bottleneck_distance(const Persistence_diagram1& diag1, const Persistence_diagram2& diag2,
                           double e = (std::numeric_limits<double>::min)()) {
  return bottleneck_distance(diag1, diag2, e, 0.);
}

/** \brief Compute the exact bottleneck distance and one longest edge of an optimal matching.
 *
 * \tparam Persistence_diagram1,Persistence_diagram2 Models of \c PersistenceDiagram.
 * \param[in] diag1 The first diagram.
 * \param[in] diag2 The second diagram.
 * \return The distance and an optional pair of zero-based indices into the original diagrams,
 * in iteration order. An index of -1 denotes the diagonal. For zero or infinite distance the
 * optional is empty. If several pairs qualify, any one may be returned.
 * \throws std::length_error if an input index does not fit in an \c int.
 *
 * \ingroup bottleneck_distance
 */
template <typename Persistence_diagram1, typename Persistence_diagram2>
std::pair<double, std::optional<std::pair<int, int>>> bottleneck_distance_with_pair(
    const Persistence_diagram1& diag1, const Persistence_diagram2& diag2) {
  return bottleneck_detail::compute_with_pair(diag1, diag2);
}

}  // namespace persistence_diagram
}  // namespace Gudhi

#endif  // BOTTLENECK_H_
