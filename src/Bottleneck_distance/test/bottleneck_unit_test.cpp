/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author:       Francois Godi
 *
 *    Copyright (C) 2015 Inria
 *
 *    Modification(s):
 *      - 2026/04 Vincent Rouvreau: Use Gudhi::random in place of c++ custom use
 *      - YYYY/MM Author: Description of the modification
 */


#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "bottleneck distance"
#include <boost/test/unit_test.hpp>

#include <cmath>
#include <limits>
#include <optional>
#include <stdexcept>

#include <gudhi/Bottleneck.h>
#include <gudhi/Unitary_tests_utils.h>
#include <gudhi/random.h>

using namespace Gudhi::persistence_diagram;

int n1 = 81;  // a natural number >0
int n2 = 180;  // a natural number >0
double upper_bound = 406.43;  // any real >0

static Persistence_graph random_graph() {
  auto diagram = [](int size) {
    std::vector<std::pair<double, double>> points;
    for (int i = 0; i < size; ++i) {
      double a = Gudhi::random::get_uniform<double>(0., upper_bound);
      double b = Gudhi::random::get_uniform<double>(0., upper_bound);
      points.emplace_back(std::min(a, b), std::max(a, b));
    }
    return points;
  };
  return Persistence_graph(diagram(n1), diagram(n2), 0.);
}

BOOST_AUTO_TEST_CASE(persistence_graph) {
  auto g = random_graph();
  std::vector<double> d(g.sorted_distances());
  //
  BOOST_CHECK(!g.on_the_u_diagonal(n1 - 1));
  BOOST_CHECK(!g.on_the_u_diagonal(n1));
  BOOST_CHECK(!g.on_the_u_diagonal(n2 - 1));
  BOOST_CHECK(g.on_the_u_diagonal(n2));
  BOOST_CHECK(!g.on_the_v_diagonal(n1 - 1));
  BOOST_CHECK(g.on_the_v_diagonal(n1));
  BOOST_CHECK(g.on_the_v_diagonal(n2 - 1));
  BOOST_CHECK(g.on_the_v_diagonal(n2));
  //
  BOOST_CHECK(g.corresponding_point_in_u(0) == n2);
  BOOST_CHECK(g.corresponding_point_in_u(n1) == 0);
  BOOST_CHECK(g.corresponding_point_in_v(0) == n1);
  BOOST_CHECK(g.corresponding_point_in_v(n2) == 0);
  //
  BOOST_CHECK(g.size() == (n1 + n2));
  //
  BOOST_CHECK((int) d.size() == (n1 + n2)*(n1 + n2) + n1 + n2 + 1);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, 0))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, n1 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, n1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, n2 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, n2))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(0, (n1 + n2) - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, 0))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, n1 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, n1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, n2 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, n2))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance(n1, (n1 + n2) - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, 0))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, n1 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, n1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, n2 - 1))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, n2))) > 0);
  BOOST_CHECK(std::count(d.begin(), d.end(), GUDHI_PROTECT_FLOAT(g.distance((n1 + n2) - 1, (n1 + n2) - 1))) > 0);
}

BOOST_AUTO_TEST_CASE(neighbors_finder) {
  // The first pull must leave two neighbors, regardless of traversal order.
  std::vector<std::pair<double, double>> u(4, {2., 6.});
  std::vector<std::pair<double, double>> v = {{1., 6.}, {2., 6.}, {3., 7.}, {3.5, 6.}};
  Persistence_graph g(u, v, 0.);
  Neighbors_finder nf(g, 1.);
  for (int i = 0; i < g.size(); ++i)
    nf.add(i);

  int first = nf.pull_near(0);
  BOOST_REQUIRE_NE(first, null_point_index());
  auto neighbors = nf.pull_all_near(0);
  BOOST_REQUIRE_EQUAL(neighbors.size(), 2u);
  neighbors.push_back(first);
  for (int i : neighbors)
    BOOST_CHECK_LE(g.distance(0, i), 1.);
  std::sort(neighbors.begin(), neighbors.end());
  std::vector<int> expected = {0, 1, 2};
  BOOST_CHECK_EQUAL_COLLECTIONS(neighbors.begin(), neighbors.end(), expected.begin(), expected.end());
  BOOST_CHECK_EQUAL(nf.pull_near(0), null_point_index());
}

BOOST_AUTO_TEST_CASE(neighbors_finder_deletions) {
  // Interleave diagonal and ordinary queries on a subset spanning several
  // leaves. Equal coordinates must still identify distinct vertices.
  std::vector<std::pair<double, double>> points;
  for (int i = 0; i < 128; ++i) {
    double x = i % 8;
    points.emplace_back(x, x + 1 + i % 5);
  }
  Persistence_graph g(points, points, 0.);
  Neighbors_finder nf(g, 1.);
  std::vector<int> remaining;
  for (int v = 0; !g.on_the_v_diagonal(v); ++v)
    if (v % 3 != 0) {
      nf.add(v);
      remaining.push_back(v);
    }

  auto pull = [&](int u) {
    auto eligible = [&](int v) { return g.distance(u, v) <= 1.; };
    int v = nf.pull_near(u);
    if (v == null_point_index()) {
      BOOST_CHECK(std::none_of(remaining.begin(), remaining.end(), eligible));
    } else {
      auto it = std::find(remaining.begin(), remaining.end(), v);
      BOOST_REQUIRE(it != remaining.end());
      BOOST_CHECK(eligible(v));
      remaining.erase(it);
    }
    return v != null_point_index();
  };
  for (int u = 0; !g.on_the_u_diagonal(u); ++u) {
    pull(g.corresponding_point_in_u(u));
    pull(u);
  }
  // Drain any points left by the arbitrary choices above.
  for (int u = 0; !g.on_the_u_diagonal(u); ++u)
    while (pull(u)) {}
  BOOST_CHECK(remaining.empty());
}

BOOST_AUTO_TEST_CASE(layered_neighbors_finder) {
  std::vector<std::pair<double, double>> points = {{1., 3.}, {5., 8.}};
  Persistence_graph g(points, points, 0.);
  Layered_neighbors_finder lnf(g, 1.);
  lnf.add(0, 0);
  lnf.add(1, 0);
  lnf.add(2, 6);
  lnf.add(3, 6);

  // The first point is exactly one unit from both diagonal copies.
  int a = lnf.pull_near(0, 6);
  int b = lnf.pull_near(0, 6);
  BOOST_CHECK((a == 2 && b == 3) || (a == 3 && b == 2));
  BOOST_CHECK_EQUAL(lnf.pull_near(0, 6), null_point_index());
  BOOST_CHECK_EQUAL(lnf.pull_near(0, 0), 0);
  BOOST_CHECK_EQUAL(lnf.pull_near(0, 0), null_point_index());
  BOOST_CHECK_EQUAL(lnf.pull_near(1, 0), 1);
}

BOOST_AUTO_TEST_CASE(graph_matching) {
  auto g = random_graph();
  Graph_matching m1(g);
  m1.set_r(0.);
  int e = 0;
  while (m1.multi_augment())
    ++e;
  BOOST_CHECK(e > 0);
  BOOST_CHECK(e <= 2 * sqrt(2 * (n1 + n2)));
  Graph_matching m2 = m1;
  BOOST_CHECK(!m2.multi_augment());
  m2.set_r(upper_bound);
  e = 0;
  while (m2.multi_augment())
    ++e;
  BOOST_CHECK(e <= 2 * sqrt(2 * (n1 + n2)));
  BOOST_CHECK(m2.perfect());
  BOOST_CHECK(!m1.perfect());
}

void check_bottleneck_counterexample(const std::vector<std::pair<double, double>>& a,
                                     const std::vector<std::pair<double, double>>& b,
                                     double expected) {
  double exact_ab = bottleneck_distance(a, b, 0.);
  double exact_ba = bottleneck_distance(b, a, 0.);
  // Python's e=None maps to this overload's default value, the smallest positive normal double.
  double default_ab = bottleneck_distance(a, b);
  double default_ba = bottleneck_distance(b, a);

  BOOST_CHECK_EQUAL(exact_ab, exact_ba);
  BOOST_CHECK_CLOSE_FRACTION(exact_ab, expected, 1e-14);
  BOOST_CHECK_EQUAL(default_ab, default_ba);
  BOOST_CHECK_CLOSE_FRACTION(default_ab, expected, 1e-14);
}

// With the old shortcut, MSVC reaches n=6, k=3, l=3: k>sqrt(n), l>=sqrt(n), and k(l+1)=2n.
BOOST_AUTO_TEST_CASE(bottleneck_windows_counterexample) {
  std::vector<std::pair<double, double>> a = {
      {0.8657832199712898, 1.1256902536912314},
      {0.16921569257803723, 0.6031897594038342},
      {-0.04675641745672246, 0.5202109447215970},
  };
  std::vector<std::pair<double, double>> b = {
      {0.15043295756523575, 0.18414854990571342},
      {0.15043295756523575, 0.18414854990571342},
      {0.6796253715781101, 1.3001211960521455},
  };

  check_bottleneck_counterexample(a, b, 0.28348368108915978);
}

// A non-affine perturbation of the previous diagram reaches the same (n,k,l) on MSVC.
BOOST_AUTO_TEST_CASE(bottleneck_windows_perturbed_counterexample) {
  std::vector<std::pair<double, double>> a = {
      {0.86588321997128981, 1.1257902536912314},
      {0.16901569257803722, 0.60298975940383426},
      {-0.046456417456722458, 0.52051094472159698},
  };
  std::vector<std::pair<double, double>> b = {
      {0.15033295756523576, 0.18404854990571343},
      {0.15033295756523576, 0.18404854990571343},
      {0.67982537157811007, 1.3003211960521455},
  };

  check_bottleneck_counterexample(a, b, 0.28348368108915972);
}

// With the old shortcut, GCC reaches n=8, k=3, l=3: k>sqrt(n), l>=sqrt(n), and k(l+1)<2n.
BOOST_AUTO_TEST_CASE(bottleneck_linux_counterexample) {
  std::vector<std::pair<double, double>> a = {
      {-0.7734086850435968, -0.7734065850126042},
      {0.4057382451550824, 0.40574118001625126},
      {-0.8218366177063472, -0.8136106266959778},
      {0.4057382451550824, 0.40574118001625126},
  };
  std::vector<std::pair<double, double>> b = {
      {-0.6759744467664093, 0.17199054436205374},
      {-0.4787571504589536, -0.47692522493813944},
      {-0.6759744467664093, 0.17199054436205374},
      {-0.6759744467664093, 0.17199054436205374},
  };

  check_bottleneck_counterexample(a, b, 0.4239824955642315);
}

// A non-affine perturbation of the previous diagram reaches the same (n,k,l) on GCC.
BOOST_AUTO_TEST_CASE(bottleneck_linux_perturbed_counterexample) {
  std::vector<std::pair<double, double>> a = {
      {-0.77340768504359680, -0.77340558501260415},
      {0.40573624515508239, 0.40573918001625126},
      {-0.82183361770634722, -0.81360762669597786},
      {0.40573624515508239, 0.40573918001625126},
  };
  std::vector<std::pair<double, double>> b = {
      {-0.67597544676640930, 0.17198954436205374},
      {-0.47875515045895362, -0.47692322493813943},
      {-0.67597544676640930, 0.17198954436205374},
      {-0.67597544676640930, 0.17198954436205374},
  };

  check_bottleneck_counterexample(a, b, 0.4239824955642315);
}

BOOST_AUTO_TEST_CASE(bottleneck_closed_box) {
  // 1 - (1 - 0.3) rounds above 0.3. A box test based on the left
  // endpoint used to prune all neighbors at the optimal radius.
  std::vector<std::pair<double, double>> a(65, {1., 4.}), b(65, {0.3, 4.});
  a.back().second = b.back().second = 10.;
  check_bottleneck_counterexample(a, b, 0.7);

  // The nested-interval shortcut bypasses the threshold search. Exercise its
  // closed-box predicate directly at the critical radius as well.
  Persistence_graph g(a, b, 0.);
  Neighbors_finder nf(g, 0.7);
  for (int i = 0; !g.on_the_v_diagonal(i); ++i) nf.add(i);
  BOOST_CHECK_EQUAL(nf.pull_all_near(0).size(), 64u);
}

BOOST_AUTO_TEST_CASE(bottleneck_diagonal_cost) {
  using Diagram = std::vector<std::pair<double, double>>;
  double x = std::ldexp(1., 52);
  // x + 0.5 is not representable. Exercise both sides of the matching.
  check_bottleneck_counterexample({{x, x + 1.}, {0., 10.}}, {{0., 10.}, {1., 1.25}}, 0.5);
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{x, x + 1.}}, Diagram{}, 0.), 0.5);
  double big = (std::numeric_limits<double>::max)();
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{big / 2, big}}, Diagram{}, 0.), big / 4);
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{-big, big}}, Diagram{}), big);
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{-big, big}}, Diagram{{0., big}}), big);
}

BOOST_AUTO_TEST_CASE(bottleneck_error_budget) {
  // Dropping (6,7) raises the distance from 6 to 6.5 before the
  // search starts. Its error must also fit within the requested 1.
  std::vector<std::pair<double, double>> a = {{0., 13.}, {100., 116.}};
  std::vector<std::pair<double, double>> b = {{6., 7.}, {100., 116.}};
  BOOST_CHECK_EQUAL(bottleneck_distance(a, b, 0.), 6.);
  BOOST_CHECK_LE(std::abs(bottleneck_distance(a, b, 1.) - 6.), 1.);
  BOOST_CHECK_LE(std::abs(bottleneck_distance(b, a, 1.) - 6.), 1.);
}

BOOST_AUTO_TEST_CASE(bottleneck_integer_coordinates) {
  int hi = (std::numeric_limits<int>::max)();
  std::vector<std::pair<int, int>> a = {{-hi, hi}}, empty;
  BOOST_CHECK_EQUAL(bottleneck_distance(a, empty, 0.), static_cast<double>(hi));
}

BOOST_AUTO_TEST_CASE(bottleneck_adjacent_weights) {
  // Many feasible edge lengths just above the optimum. The predecessor
  // probe can succeed repeatedly, but must still reach the optimal 1.
  std::vector<std::pair<double, double>> a(271, {-0.25, 5.}), b;
  a.front().first = 0.;
  for (int i = 90; i >= 1; --i)
    b.insert(b.end(), 3, {-1. - i * std::numeric_limits<double>::epsilon(), 6.});
  b.emplace_back(0., 6.);
  check_bottleneck_counterexample(a, b, 1.);
  // Keep exercising the threshold search even when the incremental
  // matching finds the optimum immediately.
  Persistence_graph g(a, b, 0.);
  Graph_matching m(g);
  BOOST_CHECK_EQUAL(bottleneck_detail::threshold_search(g, {0., 0.}, 0., g.max_dist_to_diagonal(), m), 1.);
}

BOOST_AUTO_TEST_CASE(bottleneck_tolerances) {
  using Diagram = std::vector<std::pair<double, double>>;
  Diagram a{{0., 16.}, {0., 16.}, {2., 18.}};
  Diagram b{{2., 18.}, {2., 18.}, {0., 16.}};
  // Every point has a neighbor at zero, but the multiplicities differ.
  BOOST_CHECK_EQUAL(bottleneck_distance(a, b, 0., 0.), 2.);
  BOOST_CHECK_EQUAL(bottleneck_distance(a, a, 0., 0.1), 0.);
  for (double e : {0., 0.25})
    for (double delta : {0., 0.01, 0.5}) {
      double x = bottleneck_distance(a, b, e, delta);
      double y = bottleneck_distance(b, a, e, delta);
      BOOST_CHECK_LE(std::abs(x - 2.), e + delta * (std::min)(x, 2.) + 1e-15);
      BOOST_CHECK_LE(std::abs(y - 2.), e + delta * (std::min)(y, 2.) + 1e-15);
    }
  double tiny = (std::numeric_limits<double>::min)();
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{0., tiny}}, Diagram{}, 0., 0.01), tiny / 2.);
  double inf = std::numeric_limits<double>::infinity();
  BOOST_CHECK_EQUAL(bottleneck_distance(Diagram{{0., inf}}, a, 1., 0.1), inf);
  for (double invalid : {-1., inf, std::numeric_limits<double>::quiet_NaN()}) {
    BOOST_CHECK_THROW(bottleneck_distance(a, b, invalid), std::invalid_argument);
    BOOST_CHECK_THROW(bottleneck_distance(a, b, 0., invalid), std::invalid_argument);
  }
}

BOOST_AUTO_TEST_CASE(bottleneck_incremental) {
  using Diagram = std::vector<std::pair<double, double>>;
  // The nearest-neighbor lower bound is 1, but two points compete for the same partner.
  check_bottleneck_counterexample({{0, 10}, {.5, 10.5}, {3, 13}}, {{0, 10}, {2, 12}, {3, 13}}, 1.5);
  // Matching (0, 8) to the nearer (2, 6) leaves (3, 10) uncovered at radius 3.
  check_bottleneck_counterexample({{0, 8}}, {{2, 6}, {3, 10}}, 3.);
  // Nested intervals, unequal cardinalities and simultaneous deletions.
  check_bottleneck_counterexample({{0, 1}, {0, 10}, {0, 3}}, {{0, 2}, {0, 11}}, 1.);
  check_bottleneck_counterexample({{0, 16}, {2, 14}}, {{1, 15}, {7, 8}}, 6.);
  // Multiplicity exceeds the small neighborhood cache.
  Diagram a(40, {0, 10}), b(39, {0, 10});
  a.emplace_back(3, 13);
  b.insert(b.end(), 2, {3, 13});
  check_bottleneck_counterexample(a, b, 3.);
}

BOOST_AUTO_TEST_CASE(bottleneck_partial_matching) {
  // At radius 3 the existing pair costs 2. The other U point cannot
  // be deleted, but it can take the partner and displace the first U.
  using Diagram = std::vector<std::pair<double, double>>;
  Diagram a = {{2., 6.}, {3., 10.}}, b = {{0., 8.}};
  Persistence_graph g(a, b, 0.);
  Graph_matching m(g, 3., {{0, 0}});
  BOOST_CHECK(!m.perfect());
  m.match_exposed();
  while (m.multi_augment()) {}
  BOOST_REQUIRE(m.perfect());
  BOOST_CHECK_EQUAL(m.cost(), 3.);
  for (double e : {.125, .5, 1.5}) {
    BOOST_CHECK_LE(std::abs(bottleneck_distance(a, b, e) - 3.), e / 2.);
    BOOST_CHECK_LE(std::abs(bottleneck_distance(b, a, e) - 3.), e / 2.);
  }
}

namespace {
using Diagram = std::vector<std::pair<double, double>>;

// Enumerate all partial bijections of small finite diagrams, independently
// of the graph representation, spatial searches and augmenting paths.
double brute_force(const Diagram& a, const Diagram& b, std::size_t i = 0, unsigned used = 0) {
  auto deletion = [](const auto& p) { return (p.second - p.first) / 2.; };
  if (i == a.size()) {
    double cost = 0.;
    for (std::size_t j = 0; j < b.size(); ++j)
      if (!(used & (1u << j))) cost = (std::max)(cost, deletion(b[j]));
    return cost;
  }
  double best = (std::max)(deletion(a[i]), brute_force(a, b, i + 1, used));
  for (std::size_t j = 0; j < b.size(); ++j) {
    if (used & (1u << j)) continue;
    double edge = (std::max)(std::abs(a[i].first - b[j].first), std::abs(a[i].second - b[j].second));
    best = (std::min)(best, (std::max)(edge, brute_force(a, b, i + 1, used | (1u << j))));
  }
  return best;
}

// An edge of the right length might not belong to any optimal matching.
// Fix the reported edge, remove its endpoints and match the rest independently.
void check_pair(Diagram a, Diagram b, double expected, const std::pair<double, std::optional<std::pair<int, int>>>& r) {
  BOOST_CHECK_EQUAL(r.first, expected);
  BOOST_REQUIRE_EQUAL(r.second.has_value(), expected > 0. && std::isfinite(expected));
  if (!r.second) return;
  auto [i, j] = *r.second;
  BOOST_REQUIRE(i >= -1 && i < static_cast<int>(a.size()));
  BOOST_REQUIRE(j >= -1 && j < static_cast<int>(b.size()));
  BOOST_REQUIRE(i != -1 || j != -1);
  double cost;
  if (i == -1)
    cost = (b[j].second - b[j].first) / 2.;
  else if (j == -1)
    cost = (a[i].second - a[i].first) / 2.;
  else
    cost = (std::max)(std::abs(a[i].first - b[j].first), std::abs(a[i].second - b[j].second));
  BOOST_CHECK_EQUAL(cost, expected);
  if (i != -1) a.erase(a.begin() + i);
  if (j != -1) b.erase(b.begin() + j);
  BOOST_CHECK_LE(brute_force(a, b), expected);
}
}  // namespace

BOOST_AUTO_TEST_CASE(bottleneck_pair) {
  auto check = [](const Diagram& a, const Diagram& b, double d, int i, int j) {
    auto [distance, pair] = bottleneck_distance_with_pair(a, b);
    BOOST_CHECK_EQUAL(distance, d);
    BOOST_REQUIRE(pair);
    BOOST_CHECK_EQUAL(pair->first, i);
    BOOST_CHECK_EQUAL(pair->second, j);
  };
  // Preserve row numbers through filtering, reordering and swapping the sides.
  check({{1, 1}, {0, 10}}, {{5, 6}, {2, 2}, {1, 10}}, 1., 1, 2);
  check({{0, 2}, {0, 3}}, {{0, 4}, {2, 5}}, 1.5, -1, 1);
  check({{1, 1}, {0, 4}}, {}, 2., 1, -1);
  const double inf = std::numeric_limits<double>::infinity();
  check({{1, 1}, {7, inf}, {0, inf}}, {{0, 1}, {1, inf}, {4, inf}}, 3., 1, 2);
  check({{-inf, 7}, {-inf, 0}}, {{-inf, 1}, {-inf, 4}}, 3., 0, 1);
  check_pair({{0, inf}}, {}, inf, bottleneck_distance_with_pair(Diagram{{0, inf}}, Diagram{}));
}

BOOST_AUTO_TEST_CASE(bottleneck_vs_brute_force) {
  // All multisets of up to three intervals from this small grid.
  Diagram grid{{0, 1}, {0, 4}, {1, 3}, {1, 5}, {2, 6}};
  std::vector<Diagram> diagrams(1);
  for (std::size_t i = 0; i < grid.size(); ++i) {
    diagrams.push_back({grid[i]});
    for (std::size_t j = i; j < grid.size(); ++j) {
      diagrams.push_back({grid[i], grid[j]});
      for (std::size_t k = j; k < grid.size(); ++k) diagrams.push_back({grid[i], grid[j], grid[k]});
    }
  }
  for (const auto& a : diagrams)
    for (const auto& b : diagrams) {
      double d = brute_force(a, b);
      BOOST_CHECK_EQUAL(bottleneck_distance(a, b, 0.), d);
      check_pair(a, b, d, bottleneck_distance_with_pair(a, b));
      for (unsigned budget : {0u, 1u, 2u})
        check_pair(a, b, d, bottleneck_detail::compute_with_pair(a, b, budget));
      for (double e : {0., 1.}) {
        Persistence_graph g(a, b, e);
        for (double delta : {0., 0.125}) {
          // A small budget forces transfers both before and during augmentation.
          for (unsigned budget : {1u, 2u, 512u}) {
            double x = bottleneck_detail::compute(g, {e, delta}, budget);
            BOOST_CHECK_LE(std::abs(x - d), e + delta * (std::min)(x, d));
          }
        }
      }
    }
}

BOOST_AUTO_TEST_CASE(global) {
  double delta_min = upper_bound / 1000.;
  double delta_max = upper_bound / 100.;

  std::vector< std::pair<double, double> > v1, v2;
  for (int i = 0; i < n1; i++) {
    double a = Gudhi::random::get_uniform<double>(0., upper_bound);
    double b = Gudhi::random::get_uniform<double>(0., upper_bound);
    double x = Gudhi::random::get_uniform<double>(delta_min, delta_max);
    double y = Gudhi::random::get_uniform<double>(delta_min, delta_max);
    v1.emplace_back(std::min(a, b), std::max(a, b));
    v2.emplace_back(std::min(a, b) + std::min(x, y), std::max(a, b) + std::max(x, y));
    if (i % 5 == 0)
      v1.emplace_back(std::min(a, b), std::min(a, b) + x);
    if (i % 3 == 0)
      v2.emplace_back(std::max(a, b), std::max(a, b) + y);
  }
  BOOST_CHECK(bottleneck_distance(v1, v2, 0.) <= upper_bound / 100.);
  BOOST_CHECK(bottleneck_distance(v1, v2, upper_bound / 10000.) <= upper_bound / 100. + upper_bound / 10000.);
  BOOST_CHECK(std::abs(bottleneck_distance(v1, v2, 0.) - bottleneck_distance(v1, v2, upper_bound / 10000.)) <= upper_bound / 10000.);

  std::vector< std::pair<double, double> > empty;
  std::vector< std::pair<double, double> > one = {{8, 10}};
  BOOST_CHECK(bottleneck_distance(empty, empty) == 0);
  BOOST_CHECK(bottleneck_distance(empty, one) == 1);
}

BOOST_AUTO_TEST_CASE(neg_global) {
  double delta_min = upper_bound / 1000.;
  double delta_max = upper_bound / 100.;

  std::vector< std::pair<double, double> > v1, v2;
  for (int i = 0; i < n1; i++) {
    double a = std::log(Gudhi::random::get_uniform<double>(0., upper_bound));
    double b = std::log(Gudhi::random::get_uniform<double>(0., upper_bound));
    double x = std::log(Gudhi::random::get_uniform<double>(delta_min, delta_max));
    double y = std::log(Gudhi::random::get_uniform<double>(delta_min, delta_max));
    v1.emplace_back(std::min(a, b), std::max(a, b));
    v2.emplace_back(std::min(a, b) + std::min(x, y), std::max(a, b) + std::max(x, y));
    if (i % 5 == 0)
      v1.emplace_back(std::min(a, b), std::min(a, b) + x);
    if (i % 3 == 0)
      v2.emplace_back(std::max(a, b), std::max(a, b) + y);
  }
  BOOST_CHECK(bottleneck_distance(v1, v2, 0.) <= upper_bound / 100.);
  BOOST_CHECK(bottleneck_distance(v1, v2, upper_bound / 10000.) <= upper_bound / 100. + upper_bound / 10000.);
  BOOST_CHECK(std::abs(bottleneck_distance(v1, v2, 0.) - bottleneck_distance(v1, v2, upper_bound / 10000.)) <= upper_bound / 10000.);

  std::vector< std::pair<double, double> > empty;
  std::vector< std::pair<double, double> > one = {{8, 10}};
  BOOST_CHECK(bottleneck_distance(empty, empty) == 0);
  BOOST_CHECK(bottleneck_distance(empty, one) == 1);
}

BOOST_AUTO_TEST_CASE(bottleneck_simple_test) {
  std::vector< std::pair<double, double> > v1, v2;
  double inf = std::numeric_limits<double>::infinity();
  double neginf = -inf;
  double b;

  v1.emplace_back(9.6, 14.);
  v2.emplace_back(9.5, 14.1);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.09 && b < 0.11);

  v1.emplace_back(-34.974, -34.2);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.386 && b < 0.388);

  v1.emplace_back(neginf, 3.7);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK_EQUAL(b, inf);

  v2.emplace_back(neginf, 4.45);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.74 && b < 0.76);

  v1.emplace_back(-60.6, 52.1);
  v2.emplace_back(-61.5, 53.);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.89 && b < 0.91);

  v1.emplace_back(3., inf);
  v2.emplace_back(3.2, inf);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.89 && b < 0.91);

  v1.emplace_back(neginf, inf);
  v2.emplace_back(neginf, inf);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK(b > 0.89 && b < 0.91);

  v2.emplace_back(6, inf);

  b = Gudhi::persistence_diagram::bottleneck_distance(v1, v2, 0.);
  BOOST_CHECK_EQUAL(b, inf);
}
