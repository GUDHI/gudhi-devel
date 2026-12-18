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
inline double threshold_search(Persistence_graph& g, Tolerance tolerance, double lower, double upper, Graph_matching& m) {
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
      upper = tolerance.exact_search() || tolerance.relative() ? (std::max)(g.bottleneck_alive(), m.cost()) : step;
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
inline double compute(Persistence_graph& g, Tolerance tolerance, std::uint64_t budget_per_point = 512) {
  const double lower = g.bottleneck_alive();
  const double upper = g.max_dist_to_diagonal();
  // The graph puts the smaller finite diagram on the V side.
  if (g.on_the_v_diagonal(0) || upper <= lower) return (std::max)(lower, upper);
  if (upper <= tolerance.limit(lower)) return tolerance.estimate(lower, upper);
  auto result = incremental_distance(g, tolerance, budget_per_point * g.size());
  if (result.upper <= tolerance.limit(result.lower)) return tolerance.estimate(result.lower, result.upper);

  // The incremental search reached its budget. Test the working radius
  // first so we can reuse every pair, even in an approximate search.
  Graph_matching m(g, result.radius, result.pairs);
  m.match_exposed();
  while (m.multi_augment()) {}
  if (m.perfect()) return tolerance.estimate(result.lower, (std::max)(lower, m.cost()));
  // Only a failed test proves the working radius is a lower bound.
  return threshold_search(g, tolerance, result.radius, result.upper, m);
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

}  // namespace persistence_diagram
}  // namespace Gudhi

#endif  // BOTTLENECK_H_
