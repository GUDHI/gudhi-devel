/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       Francois Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef INTERNAL_POINT_H_
#define INTERNAL_POINT_H_

#include <algorithm>
#include <cfloat>
#include <cmath>

namespace Gudhi {

namespace persistence_diagram {

// A search radius and the edge weights compared with it must have the
// same precision, including on platforms with excess precision (x87).
inline double force_to_double(double value) {
#if !defined FLT_EVAL_METHOD || FLT_EVAL_METHOD < 0 || FLT_EVAL_METHOD > 1
  volatile double stored = value;
  return stored;
#else
  return value;
#endif
}

/** \internal \brief Returns the used index for encoding none of the points */
int null_point_index();

/** \internal \typedef \brief Internal_point is the internal points representation, indexes used outside. */
struct Internal_point {
  double vec[2];
  int point_index;

  Internal_point() { }

  Internal_point(double x, double y, int p_i) {
    vec[0] = x;
    vec[1] = y;
    point_index = p_i;
  }

  double x() const {
    return vec[ 0 ];
  }

  double y() const {
    return vec[ 1 ];
  }

  double& x() {
    return vec[ 0 ];
  }

  double& y() {
    return vec[ 1 ];
  }

  double distance(const Internal_point& other) const {
    return force_to_double((std::max)(std::abs(x() - other.x()), std::abs(y() - other.y())));
  }

  double midpoint() const {
    double sum = force_to_double(x() + y());
    return force_to_double(std::isfinite(sum) ? sum / 2 : x() / 2 + y() / 2);
  }

  double distance_to_diagonal() const {
    double span = force_to_double(y() - x());
    // Halve first only on overflow, to preserve small differences.
    return force_to_double(std::isfinite(span) ? span / 2 : y() / 2 - x() / 2);
  }

  bool operator==(const Internal_point& p) const {
    return point_index == p.point_index;
  }

  bool operator!=(const Internal_point& p) const {
    return !(*this == p);
  }
};

inline int null_point_index() {
  return -1;
}

struct Construct_coord_iterator {
  typedef const double* result_type;

  const double* operator()(const Internal_point& p) const {
    return p.vec;
  }

  const double* operator()(const Internal_point& p, int) const {
    return p.vec + 2;
  }
};

}  // namespace persistence_diagram

}  // namespace Gudhi

#endif  // INTERNAL_POINT_H_
