/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_BOTTLENECK_TOLERANCE_H_
#define GUDHI_BOTTLENECK_TOLERANCE_H_

#include <gudhi/Internal_point.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace Gudhi {
namespace persistence_diagram {
namespace bottleneck_detail {

// Bounds passed to this class refer to the diagrams after filtering.
// For T(x) = (1 + delta) x + e, the estimate x must satisfy both
// x <= T(D) and D <= T(x), where D is the original distance.
class Tolerance {
  double e, delta;

  double expand(double x) const {
    // Round the relative part conservatively. One extra ulp could
    // violate a pure relative tolerance on subnormal distances.
    double y = std::fma(delta, x, x);
    if (y > x) y = std::nextafter(y, x);
    return force_to_double(y + e);
  }

  double original_lower(double lower) const {
    // A surviving point whose partner was filtered out can be
    // deleted at a cost of at most the old edge length plus e/2.
    return (std::max)(0., force_to_double(lower - e / 2.));
  }

 public:
  Tolerance(double e, double delta) : e(e), delta(delta) {
    if (!(e >= 0. && delta >= 0. && std::isfinite(e) && std::isfinite(delta)))
      throw std::invalid_argument("Bottleneck tolerances must be finite and nonnegative");
  }

  bool exact_search() const { return delta == 0. && e <= (std::numeric_limits<double>::min)(); }
  bool relative() const { return delta != 0.; }

  // Largest working radius for which an affirmative decision suffices.
  double limit(double lower) const {
    if (exact_search()) return lower;
    // In additive mode, keep half of e for filtering and use the
    // midpoint of a bracket of width e for the rest.
    if (!relative()) return force_to_double(lower + e);
    return expand(expand(original_lower(lower)));
  }

  // Precondition: lower <= upper <= limit(lower).
  double estimate(double lower, double upper) const {
    if (lower == upper) return upper;
    if (!relative()) return force_to_double(lower + (upper - lower) / 2.);
    // Reinsert the omitted intervals as deletions. This gives
    // a <= D <= b <= T(T(a)), so min(b,T(a)) satisfies both inequalities.
    double a = original_lower(lower);
    double b = (std::max)(upper, e / 2.);
    return (std::min)(b, expand(a));
  }
};

}  // namespace bottleneck_detail
}  // namespace persistence_diagram
}  // namespace Gudhi

#endif  // GUDHI_BOTTLENECK_TOLERANCE_H_
