/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_WASSERSTEIN_GEOMETRY_H_
#define GUDHI_WASSERSTEIN_GEOMETRY_H_

#include <algorithm>
#include <array>
#include <cerrno>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#if defined(__SSE2__) || defined(_M_X64)
#include <xmmintrin.h>
#endif

namespace Gudhi::persistence_diagram {

/** \ingroup wasserstein_distance
 * \brief How to search for a matching in wasserstein_distance() and wasserstein_distance_with_bounds().
 *
 * Both choices enforce the requested distance tolerance.
 */
enum class Wasserstein_method {
  automatic, /**< Allow the search to stop as soon as the distance bounds meet the tolerance. */
  refine     /**< Favor a low-cost matching from the start. The search can continue after reaching the
                  tolerance. See \ref wasserstein_refinement for the limits of this choice. */
};

/** \ingroup wasserstein_distance
 * \brief Bounds on the distance, optionally accompanied by a matching.
 */
struct Wasserstein_result {
  double lower_bound = 0; /**< Lower bound on the optimal distance. */
  double upper_bound = 0; /**< Upper bound, also valid for the returned matching. */
  std::vector<std::array<int, 2>>
      matching; /**< Original indices, with -1 for the diagonal. Empty if not requested or infinite. */
};

}  // namespace Gudhi::persistence_diagram
/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

using std::max;
using std::min;
using std::vector;
inline constexpr double inf = std::numeric_limits<double>::infinity();

inline void rounding(int mode) {
  if (std::fesetround(mode) != 0) throw std::runtime_error("Cannot set Wasserstein rounding mode");
}

// Directed arithmetic for bounds. As in CGAL's interval arithmetic, make
// the inputs opaque to prevent folding and the result opaque to prevent
// contraction. Keep both sides volatile so that repeated evaluations under
// different rounding modes stay separate, even after inlining. The empty
// assembly ties a floating-point register to itself without a memory spill.
inline double protect(double x) {
#if (defined(__GNUC__) || defined(__clang__)) && defined(__SSE2__) && (defined(__i386__) || defined(__x86_64__))
  __asm__ __volatile__("" : "+x"(x));
#elif (defined(__GNUC__) || defined(__clang__)) && defined(__aarch64__)
  __asm__ __volatile__("" : "+w"(x));
#elif defined(_MSC_VER) && defined(_M_FP_STRICT)
  // MSVC /fp:strict already honors dynamic rounding and disables contraction.
#else
  volatile double stored = x;
  x = stored;
#endif
  return x;
}

inline double add(double x, double y) { return protect(protect(x) + protect(y)); }
inline double sub(double x, double y) { return protect(protect(x) - protect(y)); }
inline double mul(double x, double y) { return protect(protect(x) * protect(y)); }
inline double divide(double x, double y) { return protect(protect(x) / protect(y)); }
inline double square(double x) {
  x = protect(x);
  return protect(x * x);
}
inline double square_root(double x) { return protect(std::sqrt(protect(x))); }
// The Microsoft CRT can round scalbn to nearest on underflow even with
// /fp:strict. Use scalbn only for exact normal factors and let mul do the
// rounding. The shifts used here need at most two multiplications.
inline double scale_by_power_of_two(double x, int e) {
  while (e != 0) {
    const int step = std::clamp(e, -1022, 1023);
    x = mul(x, std::scalbn(1., step));
    e -= step;
  }
  return x;
}
inline double multiply_add(double x, double y, double z) {
  return protect(std::fma(protect(x), protect(y), protect(z)));
}

// Save the whole environment. On x86, fegetround() can read the x87 mode
// while fesetround() writes both x87 and SSE. A caller such as CGAL can
// have set just SSE to round upwards.
struct Restore_rounding {
  std::fenv_t previous;
  Restore_rounding() {
#if defined(__FAST_MATH__) || defined(_M_FP_FAST) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
    throw std::runtime_error("Wasserstein bounds require strict floating-point arithmetic");
#endif
#if defined(__SSE2__) || defined(_M_X64)
    bool flush = (_mm_getcsr() & ((1u << 15) | (1u << 6))) != 0;
#else
    // Both operations are exact unless subnormal inputs or results are flushed.
    constexpr double smallest_normal = std::numeric_limits<double>::min();
    bool flush = mul(mul(smallest_normal, .5), 2.) != smallest_normal;
#endif
    if (flush) throw std::runtime_error("Wasserstein bounds require gradual underflow");
    if (!std::numeric_limits<double>::is_iec559 || std::fegetenv(&previous) != 0)
      throw std::runtime_error("IEEE rounding unavailable");
  }
  ~Restore_rounding() { std::fesetenv(&previous); }
};

// Some implementations (e.g. WebAssembly) report success from fesetround
// but always round to nearest. Probe once under Restore_rounding. The
// caller's environment (including flush-to-zero) is checked on every call.
inline void initialize_rounding() {
  static const bool directed = [] {
    // Both scalings are inexact at the bottom of the subnormal range.
    // A math library can set errno on underflow.
    int saved_errno = errno;
    rounding(FE_UPWARD);
    double above = add(1., 0x1p-54);
    double upper = scale_by_power_of_two(1.25, -1074);
    rounding(FE_DOWNWARD);
    double below = sub(-1., 0x1p-54);
    double lower = scale_by_power_of_two(1.75, -1074);
    double limit = multiply_add(0x1.8p-53, 1., 1.);
    errno = saved_errno;
    return above > 1. && below < -1. && upper == 0x1p-1073 && lower == 0x1p-1074 && limit == 1.;
  }();
  if (!directed) throw std::runtime_error("Wasserstein bounds require directed rounding");
  rounding(FE_TONEAREST);
}

struct Point {
  double x, y;
  int index = -1;
};
using Diagram = vector<Point>;
struct Costs {
  double lo = 0, hi = 0;
};

template <int Q>
inline double power(double r) {
  return Q == 1 ? r : square(r);
}
// Use nonnegative subtractions so directed rounding also bounds absolute differences.
inline double diff(double x, double y) { return sub(max(x, y), min(x, y)); }
template <int P, int Q>
struct Metric {
  Metric certified() const { return {}; }
  static double cost(double dx, double dy) {
    if constexpr (P == 2) {
      double s = add(square(dx), square(dy));
      return Q == 2 ? s : square_root(s);
    } else {
      double d = P == 1 ? add(dx, dy) : max(dx, dy);
      return Q == 2 ? square(d) : d;
    }
  }
  static double pair(Point a, Point b) { return cost(diff(a.x, b.x), diff(a.y, b.y)); }
  static double diag(Point a) {
    double h = diff(a.x, a.y);
    if constexpr (P == 2) {
      double s = mul(mul(h, 0.5), h);
      return Q == 2 ? s : square_root(s);
    } else {
      if (P == 0) h = mul(h, 0.5);
      return Q == 2 ? square(h) : h;
    }
  }
};

// Nonnegative base and finite positive binary64 exponent. Evaluate the
// integer bits by squaring and the fractional bits by successive square
// roots. Every operation is monotone in its nonnegative operands.
inline double real_power(double x, double exponent) {
  if (x == 0 || x == 1 || exponent == 1) return x;
  if (exponent == 2) return square(x);
  if (exponent == .5) return square_root(x);
  // Splitting the exponent, halving integers and doubling the fractional
  // remainder are exact. Only operations on the base need protection.
  double whole = std::floor(exponent);
  double fraction = exponent - whole;
  double result = 1;
  for (double base = x; whole > 0;) {
    double half = std::floor(.5 * whole);
    if (whole != 2 * half) result = mul(result, base);
    whole = half;
    if (whole > 0) base = square(base);
  }
  while (fraction > 0) {
    x = square_root(x);
    fraction *= 2;
    if (fraction >= 1) {
      result = mul(result, x);
      fraction -= 1;
    }
  }
  return result;
}

// Keep the division in the current rounding mode, including across
// repeated calls with the same denominator. Below 1 the power decreases
// with its exponent, so divide a negative numerator for the opposite bound.
inline double inverse(double exponent, bool reverse = false) { return std::abs(divide(reverse ? -1. : 1., exponent)); }

// P = -1 and Q = 0 mark the general case. A metric is local to a
// single call, even when Python runs several distances concurrently.
template <>
struct Metric<-1, 0> {
  double p, q;
  bool directed;
  double root, diagonal;

  Metric(double p, double q, bool directed = false)
      : p(p), q(q), directed(directed), root(inverse(p)), diagonal(mul(raise(2., root), .5)) {}

  // libm powers are only proposals. Construct a fresh metric under the
  // requested rounding direction for every pass that contributes a bound.
  double raise(double x, double e) const {
    if (e == 0) return 1.;
    if (directed || e == 1 || e == 2 || e == .5) return real_power(x, e);
    return std::pow(x, e);
  }
  Metric certified() const { return {p, q, true}; }
  double cost(double dx, double dy) const {
    if (p == 1) return raise(add(dx, dy), q);
    if (p == inf) return raise(max(dx, dy), q);
    if (p == q) return add(raise(dx, q), raise(dy, q));
    if (p == 2) return raise(square_root(add(square(dx), square(dy))), q);
    // Taking the ratio after bounding both differences is valid: the
    // norm is monotone in both input differences. The outer base is >=1.
    double large = max(dx, dy), small = min(dx, dy);
    if (small == 0) return raise(large, q);
    double ratio = divide(small, large);
    double factor = raise(add(1., raise(ratio, p)), root);
    return raise(mul(large, factor), q);
  }
  double pair(Point a, Point b) const { return cost(diff(a.x, b.x), diff(a.y, b.y)); }
  double diag(Point a) const {
    double h = diff(a.x, a.y);
    if (p == q) return mul(raise(mul(h, .5), q), 2.);
    return raise(mul(h, diagonal), q);
  }
};

// All solvers return powered costs in the same scaled coordinate system.
// Round the essential contribution, root, inverse scaling and test outwards too.
struct Problem {
  double delta;
  bool matching;
  int shift;
  Costs essential;
  Wasserstein_result result;
  double order = 1, ground = inf;  // Runtime exponents for Metric<-1, 0> only.
  bool refine = false;

  void pair(int i, int j) {
    if (matching) result.matching.push_back({i, j});
  }

  template <int Q>
  bool accept(Costs finite) {
    rounding(FE_UPWARD);
    double hi = add(finite.hi, essential.hi);
    if constexpr (Q == 2) hi = square_root(hi);
    if constexpr (Q == 0) hi = real_power(hi, inverse(order, hi < 1));
    hi = scale_by_power_of_two(hi, -shift);
    rounding(FE_DOWNWARD);
    double lo = add(max(0., finite.lo), essential.lo);
    if constexpr (Q == 2) lo = square_root(lo);
    if constexpr (Q == 0) lo = real_power(lo, inverse(order, lo < 1));
    lo = scale_by_power_of_two(lo, -shift);
    // Round (1 + delta) * lo down once. Rounding 1 + delta first
    // would discard tolerances smaller than one ulp at 1.
    // An unlimited tolerance also accepts a zero lower bound. Avoid inf * 0.
    double limit = delta == inf ? inf : multiply_add(delta, lo, lo);
    rounding(FE_TONEAREST);
    if (!std::isfinite(hi) || !std::isfinite(lo) || lo > hi || hi > limit) return false;
    result.lower_bound = lo;
    result.upper_bound = hi;
    return true;
  }
};

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond

#endif  // GUDHI_WASSERSTEIN_GEOMETRY_H_
