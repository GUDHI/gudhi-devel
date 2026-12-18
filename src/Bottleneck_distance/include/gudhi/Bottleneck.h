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

#include <CGAL/version.h>  // for CGAL_VERSION_NR

#include <vector>
#include <algorithm>  // for max
#include <limits>  // for numeric_limits

#include <cmath>

// Make compilation fail - required for external projects - https://github.com/GUDHI/gudhi-devel/issues/10
#if CGAL_VERSION_NR < 1041101000
# error bottleneck_distance is only available for CGAL >= 4.11
#endif

namespace Gudhi {

namespace persistence_diagram {

inline double bottleneck_distance_approx(Persistence_graph& g, double e) {
  double lower = 0.;
  double upper = g.max_dist_to_diagonal();
  // The graph places the smaller finite diagram on the V side.
  if (g.on_the_v_diagonal(0) || upper <= g.bottleneck_alive())
    return upper;

  const bool exact_search = e <= (std::numeric_limits<double>::min)();
  const double alpha = std::pow(g.size(), 1. / 5.);
  // A failed decision leaves a partial matching for all larger radii.
  // After success restore that matching before decreasing the radius.
  Graph_matching m(g);
  Graph_matching saved(g);
  unsigned probe_delay = 1;
  unsigned steps_until_probe = 0;
  // Filtering intervals of persistence <= e can already cost e/2.
  // Reserve the other e/2 for the midpoint of the final bracket.
  while (upper > lower && (exact_search || upper - lower > e)) {
    // When close, try to certify optimality by testing the predecessor of upper.
    const bool probe = exact_search && steps_until_probe == 0 && lower >= 0.99 * upper;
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
      // The matching certifies a feasible threshold, possibly far below
      // step. Keep the approximate search independent of tie breaking.
      upper = exact_search ? m.cost() : step;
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
  return lower + (upper - lower) / 2.;
}

inline double bottleneck_distance_exact(Persistence_graph& g) {
  return bottleneck_distance_approx(g, 0.);
}

/** \brief Function to compute the Bottleneck distance between two persistence diagrams.
 *
 * \tparam Persistence_diagram1,Persistence_diagram2
 * models of the concept `PersistenceDiagram`.
 *
 * \param[in] diag1 The first persistence diagram.
 * \param[in] diag2 The second persistence diagram.
 *
 * \param[in] e
 * \parblock
 * If `e` is 0, compute the exact distance for double-precision edge weights.
 *
 * A positive `e` requests an additive `e`-approximation, up to rounding error.
 * Larger tolerances can speed up the search and allow skipping short intervals.
 *
 * By default, `e` is the smallest positive normal double.
 * \endparblock
 *
 * \ingroup bottleneck_distance
 */
template<typename Persistence_diagram1, typename Persistence_diagram2>
double bottleneck_distance(const Persistence_diagram1 &diag1, const Persistence_diagram2 &diag2,
                           double e = (std::numeric_limits<double>::min)()) {
  Persistence_graph g(diag1, diag2, e);
  if (g.bottleneck_alive() == std::numeric_limits<double>::infinity())
    return std::numeric_limits<double>::infinity();
  return (std::max)(g.bottleneck_alive(), e == 0. ? bottleneck_distance_exact(g) : bottleneck_distance_approx(g, e));
}

}  // namespace persistence_diagram

}  // namespace Gudhi

#endif  // BOTTLENECK_H_
