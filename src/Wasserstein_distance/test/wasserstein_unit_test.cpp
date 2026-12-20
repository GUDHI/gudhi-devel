/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */
#ifndef BOOST_TEST_DYN_LINK
#define BOOST_TEST_DYN_LINK
#endif
#define BOOST_TEST_MODULE "Wasserstein distance"
#include <boost/test/unit_test.hpp>

#include <gudhi/Wasserstein.h>
#include <list>
#include <random>

using namespace Gudhi::persistence_diagram;
using wasserstein_detail::Solver;
using Diagram = std::vector<std::pair<double, double>>;
constexpr double infinity = std::numeric_limits<double>::infinity();

BOOST_AUTO_TEST_CASE(common_coordinate) {
  Diagram a{{0, 10}, {0, 3}};
  std::list<std::array<float, 2>> b{{0, 3}, {0, 1}};
  auto r = wasserstein_distance_with_bounds(a, b, 2, 2, .01, true);
  BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, 50.5L);
  BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, 50.5L);
  BOOST_CHECK_EQUAL(r.matching.size(), 3u);
  // For p=1 the sorted matching has squared cost 53.
  BOOST_CHECK_CLOSE(wasserstein_distance(a, b, 2, 1), std::sqrt(53.), 1e-10);
  // Cancelling identical points would give 4 instead of 2.
  BOOST_CHECK_CLOSE(wasserstein_distance(Diagram{{0, 10}, {0, 11}}, Diagram{{0, 11}, {0, 12}}, 2, 2), std::sqrt(2.),
                    1e-10);
}

BOOST_AUTO_TEST_CASE(repeated_coordinates) {
  Diagram a, b;
  for (int i = 0; i < 80; ++i) {
    a.insert(a.end(), {{0, 10}, {0, 11}, {1, 2}});
    b.insert(b.end(), {{0, 11}, {0, 12}, {1, 2}});
  }
  auto w1 = wasserstein_distance_with_bounds(a, b, 1, infinity, .01, true);
  BOOST_CHECK_EQUAL(w1.upper_bound, 160);
  BOOST_CHECK_EQUAL(w1.lower_bound, 160);
  // Pairing the copies of (0,11) with themselves would double the squared cost.
  for (double p : {1., 2., infinity}) {
    auto r = wasserstein_distance_with_bounds(a, b, 2, p, .01, true);
    BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, 160.);
    BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, 160.);
    BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
    for (auto [i, j] : r.matching) {
      BOOST_REQUIRE_GE(i, 0);
      BOOST_REQUIRE_GE(j, 0);
      BOOST_CHECK_EQUAL(i % 3, j % 3);
    }
  }
}

BOOST_AUTO_TEST_CASE(rounding_environment) {
  int previous = std::fegetround();
  for (int mode : {FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO, FE_TONEAREST}) {
    std::fesetround(mode);
    auto r = wasserstein_distance_with_bounds(Diagram{{0, 1}}, Diagram{}, 1, 2);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    BOOST_CHECK_LT(r.lower_bound, r.upper_bound);
    BOOST_CHECK_THROW(wasserstein_distance(Diagram{{2, 1}}, Diagram{}), std::invalid_argument);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    BOOST_CHECK_THROW(wasserstein_distance(Diagram{{0, 1}}, Diagram{}, 1, 2, 1e-20), std::runtime_error);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
  }
  std::fesetround(previous);
}

#if defined(__SSE2__) || defined(_M_X64)
BOOST_AUTO_TEST_CASE(independent_sse_rounding) {
  // An enclosing interval computation may set only the SSE rounding mode.
  std::fenv_t previous;
  BOOST_REQUIRE_EQUAL(std::fegetenv(&previous), 0);
  std::fesetround(FE_TONEAREST);
  _MM_SET_ROUNDING_MODE(_MM_ROUND_UP);
  wasserstein_distance(Diagram{{0, 1}}, Diagram{}, 1, 2);
  auto after = _MM_GET_ROUNDING_MODE();
  std::fesetenv(&previous);
  BOOST_CHECK_EQUAL(after, _MM_ROUND_UP);
}
#endif

BOOST_AUTO_TEST_CASE(subnormal_distance) {
  // With p = q = 1, deletion costs exactly the length of the bar.
  constexpr double h = 0x1p-1023;
  auto r = wasserstein_distance_with_bounds(Diagram{{0, h}}, Diagram{}, 1, 1);
  BOOST_CHECK_EQUAL(r.lower_bound, h);
  BOOST_CHECK_EQUAL(r.upper_bound, h);

  // With the infinity norm, deletion costs 1.5 times the smallest
  // subnormal. Rescaling the bounds must round in opposite directions.
  constexpr double u = 0x1p-1074;
  auto tiny = wasserstein_distance_with_bounds(Diagram{{0, 3 * u}}, Diagram{}, 1, infinity, 1.);
  BOOST_CHECK_EQUAL(tiny.lower_bound, u);
  BOOST_CHECK_EQUAL(tiny.upper_bound, 2 * u);
}

BOOST_AUTO_TEST_CASE(unlimited_tolerance) {
  // The distance is positive, but its square rounds down to zero.
  Diagram x{{0., 1.}}, y{{0x1p-600, 1.}};
  for (auto method : {Wasserstein_method::automatic, Wasserstein_method::refine}) {
    BOOST_CHECK_THROW(wasserstein_distance(x, y, 2., 2., .01, method), std::runtime_error);
    auto r = wasserstein_distance_with_bounds(x, y, 2., 2., infinity, true, method);
    BOOST_CHECK_EQUAL(r.lower_bound, 0.);
    BOOST_CHECK_GE(r.upper_bound, 0x1p-600);
    BOOST_CHECK(std::isfinite(r.upper_bound));
    BOOST_REQUIRE_EQUAL(r.matching.size(), 1u);
    BOOST_CHECK_EQUAL(r.matching[0][0], 0);
    BOOST_CHECK_EQUAL(r.matching[0][1], 0);
    BOOST_CHECK_EQUAL(wasserstein_distance(x, x, 2., 2., infinity, method), 0.);
  }
  for (double delta : {0., -1., -infinity, std::numeric_limits<double>::quiet_NaN()})
    BOOST_CHECK_THROW(wasserstein_distance(x, y, 2., 2., delta), std::invalid_argument);
  // Relaxing the relative error cannot make an unrepresentable bound finite.
  double h = std::numeric_limits<double>::max();
  BOOST_CHECK_THROW(wasserstein_distance(Diagram{{-h, h}}, Diagram{}, 1., 1., infinity), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(essential_types) {
  Diagram a{{1, infinity}, {-infinity, 3}, {1, 1}, {4, infinity}};
  Diagram b{{-infinity, 6}, {5, infinity}, {1, infinity}};
  auto r = wasserstein_distance_with_bounds(a, b, 1, 1, .01, true);
  BOOST_CHECK_EQUAL(r.lower_bound, 4.);
  BOOST_CHECK_EQUAL(r.upper_bound, 4.);
  BOOST_CHECK_EQUAL(r.matching.size(), 4u);
  b.push_back({-infinity, infinity});
  BOOST_CHECK_EQUAL(wasserstein_distance(a, b), infinity);
}

// Independent exhaustive enumeration in half-grid units for W1, infinity ground norm.
static int minimum(const Diagram& a, const Diagram& b, unsigned i, unsigned available) {
  if (i == a.size()) {
    int cost = 0;
    for (unsigned j = 0; j < b.size(); ++j)
      if (available & (1u << j)) cost += int(b[j].second - b[j].first);
    return cost;
  }
  auto [x, y] = a[i];
  int best = int(y - x) + minimum(a, b, i + 1, available);
  for (unsigned j = 0; j < b.size(); ++j)
    if (available & (1u << j)) {
      auto [s, t] = b[j];
      int cost = int(2 * std::max(std::abs(s - x), std::abs(t - y)));
      best = std::min(best, cost + minimum(a, b, i + 1, available ^ (1u << j)));
    }
  return best;
}

BOOST_AUTO_TEST_CASE(small_partial_matchings) {
  std::mt19937 gen(16);
  for (int k = 0; k < 200; ++k) {
    Diagram a(gen() % 7), b(gen() % 7);
    for (auto d : {&a, &b})
      for (auto& pt : *d) {
        pt.first = k % 2 ? 0 : gen() % 9;
        pt.second = pt.first + 1 + gen() % 10;
      }
    double optimal = .5 * minimum(a, b, 0, (1u << b.size()) - 1);
    for (auto method : {Solver::automatic, Solver::paths, Solver::auction}) {
      auto r = wasserstein_detail::compute(a, b, 1, infinity, .01, true, false, method);
      BOOST_CHECK_LE(r.lower_bound, optimal);
      BOOST_CHECK_LE(optimal, r.upper_bound);
      BOOST_CHECK_LE(r.upper_bound, 1.01 * r.lower_bound);
    }
  }
}

BOOST_AUTO_TEST_CASE(geometric_pricing) {
  // Separated clusters with an unambiguous unit shift in each coordinate.
  // This exercises internal tree bounds and the Euclidean square root.
  Diagram a, b;
  for (int i = 0; i < 53; ++i) {
    a.emplace_back(10 * i, 10 * i + 20);
    b.emplace_back(10 * i + 1, 10 * i + 21);
  }
  std::reverse(b.begin(), b.end());
  for (auto method : {Solver::paths, Solver::auction}) {
    for (double q : {1., 2.}) {
      auto r = wasserstein_detail::compute(a, b, q, 2, .000001, true, false, method);
      double squared = q == 1 ? 2 * 53 * 53 : 2 * 53;
      BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound, squared);
      BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound, squared);
      BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
      for (auto [i, j] : r.matching) BOOST_CHECK_EQUAL(i + j, 52);
    }
  }
}

BOOST_AUTO_TEST_CASE(translated_diagrams) {
  // The shift is exactly representable even at the largest coordinates.
  // Every deletion costs more than the entire identity matching. For W1
  // the total birth displacement is a lower bound. For p=q>1, matching
  // in order minimizes each coordinate sum and gives a distance of
  // (2*2048)^(1/q) times the shift.
  Diagram a, b;
  constexpr double shift = 0x1.9febbadp-1;
  for (int i = 0; i < 2048; ++i) {
    a.emplace_back(i, i + 4096);
    b.emplace_back(i + shift, i + 4096 + shift);
  }
  for (auto [q, factor] : {std::pair{1., 2048}, std::pair{1.5, 256}, std::pair{2., 64}}) {
    auto r = wasserstein_distance_with_bounds(a, b, q, q == 1 ? infinity : q, 1.e-10, true, Wasserstein_method::refine);
    double optimum = factor * shift;
    BOOST_CHECK_LE(r.lower_bound, optimum);
    BOOST_CHECK_GE(r.upper_bound, optimum);
    BOOST_CHECK_EQUAL(r.matching.size(), a.size());
  }
}

BOOST_AUTO_TEST_CASE(auction_expensive_deletion) {
  // All nearest distances are small, but one bar of length 1024
  // must be deleted. The other two can take their nearest partners.
  Diagram a{{0, 1024}, {1, 1025}}, b{{.25, 1024.25}, {1.25, 1025.25}, {.5, 1024.5}};
  double optimum = 1024 * 512 + 4 * .25 * .25;
  for (int i = 0; i < 2; ++i) {
    auto r = wasserstein_detail::compute(a, b, 2, 2, 1.e-8, true, false, Solver::auction);
    BOOST_CHECK_LE(r.lower_bound * r.lower_bound, optimum);
    BOOST_CHECK_GE(r.upper_bound * r.upper_bound, optimum);
    BOOST_CHECK_EQUAL(r.matching.size(), 3u);
    a.swap(b);
  }
}

BOOST_AUTO_TEST_CASE(sparse_unequal_diagrams) {
  // The isolated first point in b must be deleted. Every other deletion
  // would cost more than the entire matching in order. For W1 this
  // matching attains the total birth displacement. For W2 it minimizes
  // the sum of squares in each coordinate separately.
  constexpr int n = 2048;
  for (int q : {1, 2}) {
    Diagram a, b{{131072, 131073}};
    double optimum = .5;
    for (int i = 0; i < n; ++i) {
      // W1 has many conflicts, so the auction can exchange the sides.
      // For W2 only five nearest choices conflict, but the equal-rank
      // partners are outside the six nearest neighbors in the interior.
      double d = q == 1 ? (i % 4 < 2 ? .25 : .875) : 5.25;
      a.emplace_back(i, i + 65536);
      b.emplace_back(i + d, i + 65536 + d);
      optimum += q == 1 ? d : 2 * d * d;
    }
    std::reverse(b.begin() + 1, b.end());
    for (auto method : {Wasserstein_method::automatic, Wasserstein_method::refine}) {
      double delta = method == Wasserstein_method::automatic ? .01 : 1.e-10;
      auto r = wasserstein_distance_with_bounds(a, b, q, q == 1 ? infinity : 2., delta, true, method);
      auto power = [q](double x) { return q == 1 ? x : x * x; };
      BOOST_CHECK_LE(power(r.lower_bound), optimum);
      BOOST_CHECK_GE(power(r.upper_bound), optimum);
      BOOST_REQUIRE_EQUAL(r.matching.size(), n + 1);
      std::vector<int> rows(n), cols(n + 1);
      double cost = 0;
      for (auto [i, j] : r.matching) {
        BOOST_REQUIRE(j >= 0 && j <= n);
        BOOST_CHECK_EQUAL(++cols[j], 1);
        if (j == 0) {
          BOOST_CHECK_EQUAL(i, -1);
          cost += .5;
        } else {
          BOOST_REQUIRE(i >= 0 && i < n);
          BOOST_CHECK_EQUAL(++rows[i], 1);
          double d = std::abs(a[i].first - b[j].first);
          cost += q == 1 ? d : 2 * d * d;
        }
      }
      BOOST_CHECK_LE(cost, power(r.upper_bound));
    }
  }
}

BOOST_AUTO_TEST_CASE(ordered_pricing) {
  // Compare to an unpruned integer recurrence on increasing deaths.
  std::mt19937 engine(40);
  for (int trial = 0; trial < 80; ++trial) {
    Diagram a(25 + engine() % 60), b(25 + engine() % 60);
    for (auto line : {&a, &b}) {
      for (auto& pt : *line) pt = {-3, double(engine() % 100)};
      std::sort(line->begin(), line->end());
    }
    for (int factor : {2, 4}) {
      auto squared = [](double t) { return int(t * t); };
      std::vector<int> row(b.size() + 1);
      for (std::size_t j = 0; j < b.size(); ++j) row[j + 1] = row[j] + squared(b[j].second + 3);
      for (auto v : a) {
        auto prev = row;
        row[0] += squared(v.second + 3);
        for (std::size_t j = 0; j < b.size(); ++j) {
          row[j + 1] = std::min({prev[j + 1] + squared(v.second + 3), row[j] + squared(b[j].second + 3),
                                 prev[j] + factor * squared(v.second - b[j].second)});
        }
      }
      for (auto method : {Wasserstein_method::automatic, Wasserstein_method::refine}) {
        auto r = wasserstein_distance_with_bounds(a, b, 2, factor == 2 ? 2. : infinity, trial % 2 ? .01 : 1.e-7, true,
                                                  method);
        BOOST_CHECK_LE((long double)r.lower_bound * r.lower_bound * factor, row.back());
        int total = 0;
        for (auto [i, j] : r.matching) {
          if (i < 0)
            total += squared(b.at(j).second + 3);
          else if (j < 0)
            total += squared(a.at(i).second + 3);
          else
            total += factor * squared(a.at(i).second - b.at(j).second);
        }
        BOOST_CHECK_GE(total, row.back());
        BOOST_CHECK_GE((long double)r.upper_bound * r.upper_bound * factor, total);
      }
    }
  }
}

BOOST_AUTO_TEST_CASE(repeated_locations) {
  Diagram a(301, {-1., 1.}), b(300, {0., 1.});
  a.insert(a.end(), 300, {0., 2.});
  auto r = wasserstein_distance_with_bounds(a, b, 1, 2, .01, true, Wasserstein_method::refine);
  BOOST_REQUIRE_EQUAL(r.matching.size(), a.size());
  BOOST_CHECK_LE(r.lower_bound, 300. + 301. * std::sqrt(2.));
  BOOST_CHECK_GE(r.upper_bound, 300. + 301. * std::sqrt(2.));
  std::vector<int> seen_a(a.size()), seen_b(b.size());
  for (auto [i, j] : r.matching) {
    ++seen_a.at(i);
    if (j >= 0) ++seen_b.at(j);
  }
  for (int count : seen_a) BOOST_CHECK_EQUAL(count, 1);
  for (int count : seen_b) BOOST_CHECK_EQUAL(count, 1);
}

BOOST_AUTO_TEST_CASE(real_exponents) {
  Diagram x{{0, 20}, {2, infinity}}, y{{1, 24}, {6, infinity}};
  for (auto method : {Wasserstein_method::automatic, Wasserstein_method::refine}) {
    auto r = wasserstein_distance_with_bounds(x, y, 1.5, 1.5, 1.e-8, true, method);
    BOOST_CHECK_LE(std::pow(r.lower_bound, 3.), 289.);
    BOOST_CHECK_GE(std::pow(r.upper_bound, 3.), 289.);
    BOOST_CHECK_EQUAL(r.matching.size(), 2u);
    // Fractional norm, a single deletion, and a final root smaller than one.
    double d = wasserstein_distance(Diagram{{0., .125}}, Diagram{}, 3.25, 1.5, .000001, method);
    BOOST_CHECK_CLOSE(d, .125 * std::pow(2., -1. / 3.), 1.e-9);
  }
  BOOST_CHECK_THROW(wasserstein_distance(x, y, infinity, 2), std::invalid_argument);
  BOOST_CHECK_THROW(wasserstein_distance(x, y, 1.25, .875), std::invalid_argument);
}

BOOST_AUTO_TEST_CASE(tolerance_at_one_ulp) {
  // Both distances are sqrt(2). Its two enclosing doubles differ by
  // about 1.57009e-16 relatively. Computing the width test in nearest
  // rounding can accept the narrower tolerance as well.
  Diagram x{{0., 2.}};
  for (double q : {1., 2.}) {
    BOOST_CHECK_THROW(wasserstein_distance_with_bounds(x, Diagram{}, q, 2., 1.5e-16), std::runtime_error);
    auto r = wasserstein_distance_with_bounds(x, Diagram{}, q, 2., 1.6e-16);
    BOOST_CHECK_EQUAL(r.lower_bound, 0x1.6a09e667f3bccp+0);
    BOOST_CHECK_EQUAL(r.upper_bound, 0x1.6a09e667f3bcdp+0);
  }
}

BOOST_AUTO_TEST_CASE(real_exponents_rounding_environment) {
  int previous = std::fegetround();
  for (int mode : {FE_DOWNWARD, FE_UPWARD, FE_TOWARDZERO, FE_TONEAREST}) {
    std::fesetround(mode);
    auto r = wasserstein_distance_with_bounds(Diagram{{0., 10.}}, Diagram{{1., 11.}}, 1.7, 1.3);
    BOOST_CHECK_EQUAL(std::fegetround(), mode);
    double expected = std::pow(2., 1. / 1.3);
    BOOST_CHECK_LE(r.lower_bound, expected);
    BOOST_CHECK_GE(r.upper_bound, expected);
  }
  std::fesetround(previous);
}

BOOST_AUTO_TEST_CASE(dual_rounding) {
  // The optimum is 1 + 3*2^-54, strictly between consecutive doubles.
  // Narrowing a wider accumulator to nearest would round the lower
  // bound up and could even accept an impossible tolerance.
  Diagram x{{0., 10.}, {0., 20.}}, y{{1., 10.}, {0x1.8p-53, 20.}};
  auto r = wasserstein_distance_with_bounds(x, y, 1., 1., 1.e-8);
  BOOST_CHECK_LE(r.lower_bound, 1.);
  BOOST_CHECK_GE(r.upper_bound, 0x1.0000000000001p+0);
  BOOST_CHECK_THROW(wasserstein_distance_with_bounds(x, y, 1., 1., 1.e-17), std::runtime_error);
}

BOOST_AUTO_TEST_CASE(directed_operations) {
  namespace w = Gudhi::persistence_diagram::wasserstein_detail;
  w::Restore_rounding restore;
  // The same square must be evaluated twice. Its exact value is
  // 1 + 2^-51 + 2^-104. Negating a rounded positive square would
  // also give the wrong lower bound for the ordered dual.
  constexpr double x = 0x1.0000000000001p0;
  w::Line line;
  w::Rounded_squares costs{line, line, 0., .5};
  std::size_t pos = 0;
  w::rounding(FE_DOWNWARD);
  double diff = w::diff(1., 0x1p-55);
  double lo = w::power<2>(x);
  double cap = costs.cap({x}, pos, x);
  w::rounding(FE_UPWARD);
  double hi = w::power<2>(x);
  w::rounding(FE_TONEAREST);
  BOOST_CHECK_EQUAL(diff, 0x1.fffffffffffffp-1);
  BOOST_CHECK_EQUAL(lo, 0x1.0000000000002p0);
  BOOST_CHECK_EQUAL(hi, 0x1.0000000000003p0);
  BOOST_CHECK_EQUAL(cap, -0x1.0000000000003p-1);
}
