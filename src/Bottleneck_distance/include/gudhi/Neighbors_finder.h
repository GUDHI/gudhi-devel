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

// Inclusion order is important for CGAL patch
#include <CGAL/Kd_tree.h>
#include <CGAL/Search_traits.h>

#include <gudhi/Persistence_graph.h>
#include <gudhi/Internal_point.h>

#include <memory>
#include <unordered_set>
#include <vector>
#include <algorithm>  // for std::max
#include <cmath>  // for std::abs

namespace Gudhi {

namespace persistence_diagram {

/** \internal \brief Variant of CGAL::Fuzzy_iso_box to ensure that the box is closed.
 */
struct Square_query {
  typedef CGAL::Dimension_tag<2> D;
  typedef Internal_point Point_d;
  typedef double FT;
  bool contains(const Point_d& p) const { return p.distance(c) <= size; }
  bool inner_range_intersects(CGAL::Kd_tree_rectangle<FT, D> const& r) const {
    // Compare differences, as contains() does. Rounding c - size can
    // otherwise exclude a point whose rounded distance is exactly size.
    return force_to_double(c.x() - r.max_coord(0)) <= size &&
           force_to_double(r.min_coord(0) - c.x()) <= size &&
           force_to_double(c.y() - r.max_coord(1)) <= size &&
           force_to_double(r.min_coord(1) - c.y()) <= size;
  }
  bool outer_range_contains(CGAL::Kd_tree_rectangle<FT, D> const& r) const {
    return force_to_double(c.x() - r.min_coord(0)) <= size &&
           force_to_double(r.max_coord(0) - c.x()) <= size &&
           force_to_double(c.y() - r.min_coord(1)) <= size &&
           force_to_double(r.max_coord(1) - c.y()) <= size;
  }
  Point_d c;
  FT size;
};

/** \internal \brief data structure used to find any point (including projections) in V near to a query point from U
 * (which can be a projection).
 *
 * V points have to be added manually using their index and before the first pull. A neighbor pulled is automatically
 * removed.
 *
 * \ingroup bottleneck_distance
 */
class Neighbors_finder {
  typedef CGAL::Dimension_tag<2> D;
  typedef CGAL::Search_traits<double, Internal_point, const double*, Construct_coord_iterator, D> Traits;
  typedef CGAL::Kd_tree<Traits> Kd_tree;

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
  Kd_tree kd_t;
  std::vector<int> projections;
  std::unordered_set<int> near_diagonal;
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
  if (g.on_the_v_diagonal(v_point_index)) {
    projections.push_back(v_point_index);
  } else {
    auto point = g.get_v_point(v_point_index);
    kd_t.insert(point);
    if (point.distance_to_diagonal() <= r)
      near_diagonal.insert(v_point_index);
  }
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
  int index;
  if (diagonal) {
    if (near_diagonal.empty())
      return null_point_index();
    index = *near_diagonal.begin();
  } else {
    auto neighbor = kd_t.search_any_point(Square_query{g.get_u_point(u_point_index), r});
    if (!neighbor)
      return null_point_index();
    index = neighbor->point_index;
  }
  near_diagonal.erase(index);
  kd_t.remove(g.get_v_point(index), [index](Internal_point const& p) { return p.point_index == index; });
  return index;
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
