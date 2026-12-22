/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

#include <gudhi/Simplex_tree.h>
#include <gudhi/Multi_parameter_filtration_value.h>
#include <gudhi/Multi_filtration/Degree_bifiltration.h>
#include <gudhi/Multi_filtration/Flat_array_filtration.h>

// Builds a (small) Degree-Rips bifiltration of a planar point cloud and stores it in a Simplex_tree.
// Parameters:  r = Rips radius,   s = -q, where q is a minimal degree.
//
// A vertex v is present at (r, -q) if it has at least q other points within distance r: it has one corner (d_q(v), -q)
// per degree q, where d_q(v) is the distance to its q-th nearest neighbour. An edge or a triangle is inserted when all
// its vertices exist and when the radius is at least the length of its longest edge.

using Degree_policy = Gudhi::multi_filtration::Degree_bifiltration<double>;
using Flat_policy = Gudhi::multi_filtration::Flat_array_filtration<double>;
using Implicit_value = Gudhi::multi_filtration::Multi_parameter_filtration_value<Degree_policy>;
using Filtration_value = Gudhi::multi_filtration::Multi_parameter_filtration_value<Flat_policy>;

struct Simplex_tree_options : Gudhi::Simplex_tree_options_default {
  using Filtration_value = ::Filtration_value;
};
using Simplex_tree = Gudhi::Simplex_tree<Simplex_tree_options>;

template <class F>
std::vector<Filtration_value> compute_vertex_values(const std::vector<std::array<double, 2> >& points, F&& get_distance,
                                                    int maxDegree) {
  const std::size_t n = points.size();
  std::vector<Filtration_value> vertexValues(n);

  // Just as an exercise for this example, we will build the filtration values with StoragePolicy `Degree_policy`
  // and convert them to `Flat_policy` to compare both.
  std::size_t implicitStorage = 0;
  std::size_t flatStorage = 0;

  for (std::size_t v = 0; v < n; ++v) {
    // First we compute the distance of the vertex v with all other vertices:
    std::vector<double> d;
    d.reserve(n);
    d.push_back(0.);  // distance to itself
    for (std::size_t u = 0; u < n; ++u)
      if (u != v) d.push_back(std::forward<F>(get_distance)(u, v));
    // sort all neighbors by distance: then the value at index i will be the radius value
    // for which v gains the i^th neighbor
    std::sort(d.begin(), d.end());

    // To have a growing sequence of nested complexes for a fixed radius r, the second parameter of the filtration
    // is (-degree) as the higher the required degree is, the less vertices will qualify.
    // Note that this is not an obligation, it is just usually more convenient.

    // `Degree_policy` will store the second degree parameter implicitly, so we have only to provide them
    // the values of the first parameter and the shifting rule for the second parameter
    std::vector<double> firstCoordinates(maxDegree + 1);
    // the `maxDegree` first distances in inverse order to correspond to `-maxDegree`, ..., `-1`, `0`.
    for (int i = 0; i <= maxDegree; ++i) firstCoordinates[i] = d[maxDegree - i];
    Implicit_value implicit(std::move(firstCoordinates), 2);
    // mapping the indices `0`, ..., `maxDegree - 1`, `maxDegree` to `-maxDegree`, ..., `-1`, `0`
    // by shifting the indices by `-maxDegree`. The second argument `1` corresponds to the step which remains 1 here.
    implicit.get_underlying_policy().set_mapping(-maxDegree, 1);

    // Conversion into `Flat_policy`. `Flat_policy` has no implicit parameter but will remove redundant corners
    // It is therefore more suited for the edges and triangles later which have a lot of them
    vertexValues[v] = implicit.as_type<Flat_policy>();
    // But in our example, for the vertices, `Degree_policy` will win by not storing the second parameter:
    implicitStorage += implicit.num_generators();         // only one number per corner
    flatStorage += 2 * vertexValues[v].num_generators();  // two numbers per corner

    if (v == 0 || v == 7) {
      std::cout << "Vertex " << v << " with Degree_bifiltration: " << implicit << "\n";
      std::cout << "Vertex " << v << " with Flat_array_filtration: " << vertexValues[v] << "\n";
    }
  }
  std::cout << "Vertex corners take " << implicitStorage << " numbers with the implicit axis, against " << flatStorage
            << " numbers in a minimal flat array (but fewer corners are kept when distances are tied/corners are "
               "comparable).\n\n";

  return vertexValues;
}

template <class F>
Simplex_tree compute_rips_degree_simplicial_complex(const std::vector<Filtration_value>& vertexValues,
                                                    F&& get_distance) {
  const std::size_t n = vertexValues.size();
  const double minusInf = Filtration_value::T_m_inf;
  Simplex_tree st;
  // insert first all vertices
  for (std::size_t v = 0; v < n; ++v) st.insert_simplex({static_cast<int>(v)}, vertexValues[v]);

  // In the standard Rips, the filtration value of an edge is its length. Here we have to also take into account
  // that its two endpoints can potentially not both exist for a same degree.
  auto edge_value = [&](std::size_t a, std::size_t b) {
    Filtration_value f = vertexValues[a];
    // first we restrict the value to corners guaranteeing the existence of both ends a and b
    intersect_lifetimes(f, vertexValues[b]);
    // then we push each first parameter value to at least the edge length
    // the second parameter remains untouched here because `minusInf` will always be a lower bound.
    f.push_to_least_common_upper_bound({std::forward<F>(get_distance)(a, b), minusInf});
    return f;
  };
  // Note that it would be more efficient to compute edge_value as a matrix instead to avoid recomputing the values
  // at each repeated call, but the function is good enough for this example
  for (std::size_t a = 0; a < n; ++a)
    for (std::size_t b = a + 1; b < n; ++b)
      st.insert_simplex({static_cast<int>(a), static_cast<int>(b)}, edge_value(a, b));
  for (std::size_t a = 0; a < n; ++a)
    for (std::size_t b = a + 1; b < n; ++b)
      for (std::size_t c = b + 1; c < n; ++c) {
        // a triangle is inserted as soon as it can exists, so its filtration value is the intersection of the
        // filtration values of all its three edges (the existence of the vertices is already guaranteed by the
        // existence of the edges)
        Filtration_value f = edge_value(a, b);
        intersect_lifetimes(f, edge_value(a, c));
        intersect_lifetimes(f, edge_value(b, c));
        st.insert_simplex({static_cast<int>(a), static_cast<int>(b), static_cast<int>(c)}, f);
      }

  // Testing the validity of the filtration: every simplex only exists when its faces do, i.e., face <= coface.
  for (auto sh : st.complex_simplex_range()) {
    for (auto face : st.boundary_simplex_range(sh)) assert(st.filtration(face) <= st.filtration(sh));
  }

  std::cout << "Simplex tree: " << st.num_simplices()
            << " simplices, e.g., edge {0,1}: " << st.filtration(st.find({0, 1})) << "\n";
  std::cout << "                                  edge {0,4}: " << st.filtration(st.find({0, 4})) << "\n\n";

  return st;
}

int main() {
  // Two small clusters and one outlier.
  const std::vector<std::array<double, 2> > points = {{0., 0.}, {1., 0.}, {0., 1.},   {1., 1.},
                                                      {5., 0.}, {6., 0.}, {5.5, 0.9}, {3., 5.}};
  const int maxDegree = 3;  // we look at degrees q = 0, 1, 2, 3

  // Euclidean distance, could alternatively also use Gudhi::Euclidean_distance (usefull when more coordinates)
  auto get_distance = [&](std::size_t a, std::size_t b) {
    return std::hypot(points[a][0] - points[b][0], points[a][1] - points[b][1]);
  };

  std::vector<Filtration_value> vertexValues = compute_vertex_values(points, get_distance, maxDegree);
  Simplex_tree st = compute_rips_degree_simplicial_complex(vertexValues, get_distance);

  // ---------------------------------------------------------------------------------------------------------------
  // Reading the bifiltration: simplices present at (r, -q) are those with `value <= (r, -q)`.
  // ---------------------------------------------------------------------------------------------------------------
  std::cout << "Number of (vertices, edges, triangles) in the complex at radius r and minimal degree q:\n";
  std::cout << "        ";
  for (int q = 0; q <= maxDegree; ++q) std::cout << std::setw(12) << ("q=" + std::to_string(q));
  std::cout << '\n';
  for (double r : {1.0, 1.5, 3.0, 6.0}) {
    std::cout << " r=" << std::setw(4) << r << " ";
    for (int q = 0; q <= maxDegree; ++q) {
      Filtration_value point({r, static_cast<double>(-q)});
      std::array<int, 3> count = {0, 0, 0};
      for (auto sh : st.complex_simplex_range())
        if (st.filtration(sh) <= point) ++count[st.dimension(sh)];
      std::cout << std::setw(12)
                << ('(' + std::to_string(count[0]) + ',' + std::to_string(count[1]) + ',' + std::to_string(count[2]) +
                    ')');
    }
    std::cout << '\n';
  }

  // The outlier (vertex 7) has no neighbour within distance 1: it is only there for q = 0.
  assert(!(st.filtration(st.find({7})) <= Filtration_value({1.0, -1.0})));
  assert(st.filtration(st.find({7})) <= Filtration_value({1.0, 0.0}));

  return 0;
}
