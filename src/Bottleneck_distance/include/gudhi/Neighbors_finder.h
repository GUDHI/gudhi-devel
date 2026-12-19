/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       Francois Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef NEIGHBORS_FINDER_H_
#define NEIGHBORS_FINDER_H_

#include <gudhi/Bottleneck/Index.h>
#include <gudhi/Persistence_graph.h>
#include <gudhi/Internal_point.h>

#include <algorithm>
#include <memory>
#include <vector>

namespace Gudhi {

namespace persistence_diagram {

namespace bottleneck_detail {

// Threshold searches build many short-lived trees. Partition at the
// midpoint of the longer side, falling back to a median for balance.
struct Bounding_box {
  double xmin, xmax, ymin, ymax;

  int partition(Internal_point* p, int n, int) {
    xmin = xmax = p[0].x();
    ymin = ymax = p[0].y();
    for (int j = 1; j < n; ++j) {
      xmin = (std::min)(xmin, p[j].x());
      xmax = (std::max)(xmax, p[j].x());
      ymin = (std::min)(ymin, p[j].y());
      ymax = (std::max)(ymax, p[j].y());
    }
    if (n <= 32) return 0;
    // Rounding the cut affects only performance. Pruning uses the actual
    // extrema of each child. Keep at least 1/8 of the points on each side.
    int axis = ymax - ymin > xmax - xmin;
    double cut = axis ? ymin / 2 + ymax / 2 : xmin / 2 + xmax / 2;
    auto middle = std::partition(p, p + n, [axis, cut](const auto& q) { return q.vec[axis] < cut; });
    int mid = static_cast<int>(middle - p);
    return mid <= n / 8 || n - mid <= n / 8 ? median_split(p, n, axis) : mid;
  }

  // Compare rounded differences, just as in the actual edge predicate.
  bool intersects(const Internal_point& p, double r) const {
    return force_to_double(p.x() - xmax) <= r && force_to_double(xmin - p.x()) <= r &&
           force_to_double(p.y() - ymax) <= r && force_to_double(ymin - p.y()) <= r;
  }
};

}  // namespace bottleneck_detail

/** \internal \brief data structure used to find any point (including projections) in V near to a query point from U
 * (which can be a projection).
 *
 * V points have to be added manually using their index and before the first pull. A neighbor pulled is automatically
 * removed.
 *
 * \ingroup bottleneck_distance
 */
class Neighbors_finder : private bottleneck_detail::Kd_tree<bottleneck_detail::Bounding_box> {
 public:
  /** \internal \brief Constructor taking the near distance definition as parameter. */
  Neighbors_finder(const Persistence_graph& g, double r);
  /** \internal \brief A point added will be possibly pulled. */
  void add(int v_point_index);
  /** \internal \brief Returns and remove a V point near to the U point given as parameter, null_point_index() if
   * there isn't such a point. */
  int pull_near(int u_point_index);
  /** \internal \brief Returns and remove all the V points near to the U point given as parameter. */
  std::vector<int> pull_all_near(int u_point_index);

 private:
  const Persistence_graph& g;
  const double r;
  std::vector<int> projections;
  int diagonal_leaf = 0;

  // Compact the leaf without moving points across a split. The original
  // bounding boxes remain conservative after any sequence of deletions.
  int take(int i, int j) {
    int v = points[j].point_index;
    points[j] = points[--nodes[i].last];
    change_count(i, -1);
    return v;
  }

  int pull(int i, const Internal_point& p) {
    const auto& node = nodes[i];
    if (node.free_count == 0 || !node.intersects(p, r)) return null_point_index();
    if (node.leaf()) {
      for (int j = node.first; j < node.last; ++j)
        if (p.distance(points[j]) <= r) return take(i, j);
      return null_point_index();
    }
    int v = pull(i + 1, p);
    return v == null_point_index() ? pull(node.right, p) : v;
  }

  int pull_diagonal() {
    // All diagonal queries are identical. Once a leaf has no eligible
    // target, it never needs to be examined by a diagonal query again.
    for (; diagonal_leaf < static_cast<int>(nodes.size()); ++diagonal_leaf) {
      const auto& node = nodes[diagonal_leaf];
      if (node.leaf())
        for (int j = node.first; j < node.last; ++j)
          if (points[j].distance_to_diagonal() <= r) return take(diagonal_leaf, j);
    }
    return null_point_index();
  }
};

/** \internal \brief data structure used to find any point (including projections) in V near to a query point from U
 * (which can be a projection) in a layered graph layer given as parameter.
 *
 * V points have to be added manually using their index and before the first pull. A neighbor pulled is automatically
 * removed.
 *
 * \ingroup bottleneck_distance
 */
class Layered_neighbors_finder {
 public:
  /** \internal \brief Constructor taking the near distance definition as parameter. */
  Layered_neighbors_finder(const Persistence_graph& g, double r);
  /** \internal \brief A point added will be possibly pulled. */
  void add(int v_point_index, int vlayer);
  /** \internal \brief Returns and remove a V point near to the U point given as parameter, null_point_index() if
   * there isn't such a point. */
  int pull_near(int u_point_index, int vlayer);
  /** \internal \brief Returns the number of layers. */
  int vlayers_number() const;

 private:
  const Persistence_graph& g;
  const double r;
  std::vector<std::unique_ptr<Neighbors_finder>> neighbors_finder;
};

inline Neighbors_finder::Neighbors_finder(const Persistence_graph& g, double r) :
    g(g), r(r) {}

inline void Neighbors_finder::add(int v_point_index) {
  if (g.on_the_v_diagonal(v_point_index))
    projections.push_back(v_point_index);
  else
    points.push_back(g.get_v_point(v_point_index));
}

inline int Neighbors_finder::pull_near(int u_point_index) {
  // Diagonal copies are interchangeable. A real point can use any copy
  // at half its persistence, even if its midpoint is not representable.
  bool diagonal = g.on_the_u_diagonal(u_point_index);
  if (!projections.empty() && (diagonal || g.get_u_point(u_point_index).distance_to_diagonal() <= r)) {
    int index = projections.back();
    projections.pop_back();
    return index;
  }
  if (points.empty()) return null_point_index();
  if (nodes.empty()) {
    nodes.reserve(points.size() / 10 + 1);
    build(0, static_cast<int>(points.size()), 0, -1);
  }
  return diagonal ? pull_diagonal() : pull(0, g.get_u_point(u_point_index));
}

inline std::vector<int> Neighbors_finder::pull_all_near(int u_point_index) {
  std::vector<int> all_pull;
  int last_pull = pull_near(u_point_index);
  while (last_pull != null_point_index()) {
    all_pull.emplace_back(last_pull);
    last_pull = pull_near(u_point_index);
  }
  return all_pull;
}

inline Layered_neighbors_finder::Layered_neighbors_finder(const Persistence_graph& g, double r) :
    g(g), r(r), neighbors_finder() { }

inline void Layered_neighbors_finder::add(int v_point_index, int vlayer) {
  for (int l = neighbors_finder.size(); l <= vlayer; l++)
    neighbors_finder.emplace_back(std::unique_ptr<Neighbors_finder>(new Neighbors_finder(g, r)));
  neighbors_finder.at(vlayer)->add(v_point_index);
}

inline int Layered_neighbors_finder::pull_near(int u_point_index, int vlayer) {
  if (static_cast<int> (neighbors_finder.size()) <= vlayer)
    return null_point_index();
  return neighbors_finder.at(vlayer)->pull_near(u_point_index);
}

inline int Layered_neighbors_finder::vlayers_number() const {
  return static_cast<int> (neighbors_finder.size());
}

}  // namespace persistence_diagram

}  // namespace Gudhi

#endif  // NEIGHBORS_FINDER_H_
