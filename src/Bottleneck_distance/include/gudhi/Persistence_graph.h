/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       Francois Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef PERSISTENCE_GRAPH_H_
#define PERSISTENCE_GRAPH_H_

#include <gudhi/Internal_point.h>

#ifdef GUDHI_USE_TBB
#include <tbb/parallel_sort.h>
#endif

#include <stdexcept>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>
#include <algorithm>
#include <limits>  // for numeric_limits
#include <cmath>

namespace Gudhi {

namespace persistence_diagram {

namespace bottleneck_detail {

// Only the exact distance with a pair needs to retain original row numbers.
struct Input_indices {
  std::vector<int> first, second;
  bool swapped = false;
  std::pair<int, int> essential;
};

// Use a compile-time choice throughout the scalar path, including the
// inner loops that compute the maximum cost of a matching.
struct Ignore_pair {};

template <typename T>
inline constexpr bool records_pair = !std::is_same_v<T, Ignore_pair>;

}  // namespace bottleneck_detail

/** \internal \brief Structure representing a Euclidean bipartite graph containing
 *  the points from the two persistence diagrams (including the projections).
 *
 * \ingroup bottleneck_distance
 */
class Persistence_graph {
public:
  /** \internal \brief Constructor taking 2 PersistenceDiagrams (concept) as parameters. */
  template <typename Persistence_diagram1, typename Persistence_diagram2,
            typename Indices = bottleneck_detail::Ignore_pair>
  Persistence_graph(const Persistence_diagram1& diag1, const Persistence_diagram2& diag2, double e,
                    Indices indices = {});
  /** \internal \brief Is the given point from U the projection of a point in V ? */
  bool on_the_u_diagonal(int u_point_index) const;
  /** \internal \brief Is the given point from V the projection of a point in U ? */
  bool on_the_v_diagonal(int v_point_index) const;
  /** \internal \brief Given a point from V, returns the corresponding (projection or projector) point in U. */
  int corresponding_point_in_u(int v_point_index) const;
  /** \internal \brief Given a point from U, returns the corresponding (projection or projector) point in V. */
  int corresponding_point_in_v(int u_point_index) const;
  /** \internal \brief Given a point from U and a point from V, returns the distance between those points. */
  double distance(int u_point_index, int v_point_index) const;
  /** \internal \brief Returns the number of vertices on each side including diagonal copies. */
  int size() const;
  /** \internal \brief Is there as many infinite points (alive components) in both diagrams ? */
  double bottleneck_alive() const;
  /** \internal \brief Returns the O(n^2) sorted distances between the points. */
  std::vector<double> sorted_distances() const;
  /** \internal \brief Returns an upper bound for the bottleneck distance of the finite points. */
  double max_dist_to_diagonal() const;
  /** \internal \brief Returns the corresponding internal point */
  Internal_point get_u_point(int u_point_index) const;
  /** \internal \brief Returns the corresponding internal point */
  Internal_point get_v_point(int v_point_index) const;

private:
  std::vector<Internal_point> u;
  std::vector<Internal_point> v;
  double b_alive;
};

template <typename Persistence_diagram1, typename Persistence_diagram2, typename Indices>
Persistence_graph::Persistence_graph(const Persistence_diagram1& diag1, const Persistence_diagram2& diag2,
                                     double e, Indices indices)
    : b_alive(0.) {
  // Without static, MSVC rejects if constexpr (indexed) in the lambdas below (C2131).
  static constexpr bool indexed = bottleneck_detail::records_pair<Indices>;
  using Coordinate = std::conditional_t<indexed, std::pair<double, int>, double>;
  std::vector<Coordinate> u_alive, v_alive, u_nalive, v_nalive;
  int u_inf = 0;
  int v_inf = 0;
  double inf = std::numeric_limits<double>::infinity();
  double neginf = -inf;

  auto insert_points = [&](const auto& diagram, auto& points, auto& alive, auto& nalive, int& infinite) {
    int index = -1;
    auto coordinate = [&](double x) {
      if constexpr (indexed)
        return std::pair{x, index};
      else
        return x;
    };
    for (const auto& point : diagram) {
      if constexpr (indexed) {
        if (index == (std::numeric_limits<int>::max)()) throw std::length_error("Diagram index does not fit in int");
        ++index;
      }
      // The input coordinates need only be convertible to double. In
      // particular, subtracting them in their own type can overflow.
      double birth = std::get<0>(point);
      double death = std::get<1>(point);
      if (birth == inf || death == neginf)
        continue;
      if (birth == neginf && death == inf)
        ++infinite;
      else if (birth == neginf)
        nalive.push_back(coordinate(death));
      else if (death == inf)
        alive.push_back(coordinate(birth));
      else if (force_to_double(death - birth) > e) {
        if constexpr (indexed) {
          auto& rows = &points == &u ? indices->first : indices->second;
          rows.push_back(index);
        }
        points.emplace_back(birth, death, static_cast<int>(points.size()));
      }
    }
  };
  insert_points(diag1, u, u_alive, u_nalive, u_inf);
  insert_points(diag2, v, v_alive, v_nalive, v_inf);
  if (u.size() < v.size()) {
    swap(u, v);
    if constexpr (indexed) indices->swapped = true;
  }

  if (u_alive.size() != v_alive.size() || u_nalive.size() != v_nalive.size() || u_inf != v_inf) {
    b_alive = std::numeric_limits<double>::infinity();
  } else {
    std::sort(u_alive.begin(), u_alive.end());
    std::sort(v_alive.begin(), v_alive.end());
    std::sort(u_nalive.begin(), u_nalive.end());
    std::sort(v_nalive.begin(), v_nalive.end());
    auto match = [&](const Coordinate& a, const Coordinate& b) {
      if constexpr (indexed) {
        double d = force_to_double(std::fabs(a.first - b.first));
        if (d > b_alive) {
          b_alive = d;
          indices->essential = {a.second, b.second};
        }
      } else {
        b_alive = (std::max)(b_alive, force_to_double(std::fabs(a - b)));
      }
    };
    for (auto a = u_alive.cbegin(), b = v_alive.cbegin(); a != u_alive.cend(); ++a, ++b) match(*a, *b);
    for (auto a = u_nalive.cbegin(), b = v_nalive.cbegin(); a != u_nalive.cend(); ++a, ++b) match(*a, *b);
  }
}

inline bool Persistence_graph::on_the_u_diagonal(int u_point_index) const {
  return u_point_index >= static_cast<int> (u.size());
}

inline bool Persistence_graph::on_the_v_diagonal(int v_point_index) const {
  return v_point_index >= static_cast<int> (v.size());
}

inline int Persistence_graph::corresponding_point_in_u(int v_point_index) const {
  return on_the_v_diagonal(v_point_index) ?
        v_point_index - static_cast<int> (v.size()) : v_point_index + static_cast<int> (u.size());
}

inline int Persistence_graph::corresponding_point_in_v(int u_point_index) const {
  return on_the_u_diagonal(u_point_index) ?
        u_point_index - static_cast<int> (u.size()) : u_point_index + static_cast<int> (v.size());
}

inline double Persistence_graph::distance(int u_point_index, int v_point_index) const {
  if (on_the_u_diagonal(u_point_index))
    return on_the_v_diagonal(v_point_index) ? 0. : v.at(v_point_index).distance_to_diagonal();
  if (on_the_v_diagonal(v_point_index))
    return u.at(u_point_index).distance_to_diagonal();
  return u.at(u_point_index).distance(v.at(v_point_index));
}

inline int Persistence_graph::size() const {
  return static_cast<int> (u.size() + v.size());
}

inline double Persistence_graph::bottleneck_alive() const {
  return b_alive;
}

inline std::vector<double> Persistence_graph::sorted_distances() const {
  std::vector<double> distances;
  distances.push_back(0.);  // for empty diagrams
  for (int u_point_index = 0; u_point_index < size(); ++u_point_index) {
    distances.push_back(distance(u_point_index, corresponding_point_in_v(u_point_index)));
    for (int v_point_index = 0; v_point_index < size(); ++v_point_index)
      distances.push_back(distance(u_point_index, v_point_index));
  }
#ifdef GUDHI_USE_TBB
  tbb::parallel_sort(distances.begin(), distances.end());
#else
  std::sort(distances.begin(), distances.end());
#endif
  return distances;
}

inline Internal_point Persistence_graph::get_u_point(int u_point_index) const {
  if (!on_the_u_diagonal(u_point_index))
    return u.at(u_point_index);
  Internal_point projector = v.at(corresponding_point_in_v(u_point_index));
  double m = projector.midpoint();
  return Internal_point(m, m, u_point_index);
}

inline Internal_point Persistence_graph::get_v_point(int v_point_index) const {
  if (!on_the_v_diagonal(v_point_index))
    return v.at(v_point_index);
  Internal_point projector = u.at(corresponding_point_in_u(v_point_index));
  double m = projector.midpoint();
  return Internal_point(m, m, v_point_index);
}

inline double Persistence_graph::max_dist_to_diagonal() const {
  double max = 0.;
  for (auto& p : u)
    max = (std::max)(max, p.distance_to_diagonal());
  for (auto& p : v)
    max = (std::max)(max, p.distance_to_diagonal());
  return max;
}

}  // namespace persistence_diagram

}  // namespace Gudhi

#endif  // PERSISTENCE_GRAPH_H_
