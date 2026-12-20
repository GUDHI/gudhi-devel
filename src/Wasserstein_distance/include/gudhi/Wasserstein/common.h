/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_WASSERSTEIN_COMMON_H_
#define GUDHI_WASSERSTEIN_COMMON_H_

#include <gudhi/Wasserstein/geometry.h>
#include <type_traits>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

struct Endpoint {
  double t;
  int index;
};
using Line = vector<Endpoint>;

inline void sort_line(Line& x) {
  auto decreasing = [](Endpoint a, Endpoint b) { return a.t > b.t; };
  if (std::is_sorted(x.begin(), x.end(), decreasing)) return;
  // Persistence intervals may already be in filtration order.
  if (std::is_sorted(x.rbegin(), x.rend(), decreasing))
    std::reverse(x.begin(), x.end());
  else
    std::sort(x.begin(), x.end(), decreasing);
}

// With ground norm 1, deletion costs exactly as much as pairing with
// a zero-length interval. An optimum pairs every point on the smaller side
// and uncrossing leaves the sorted matching, including any padding.
template <int Q>
double rank_cost(const Line& x, const Line& y, double birth, double order) {
  double total = 0;
  for (std::size_t i = 0; i < max(x.size(), y.size()); ++i) {
    double a = i < x.size() ? x[i].t : birth;
    double b = i < y.size() ? y[i].t : birth;
    total = add(total, Q == 0 ? real_power(diff(a, b), order) : power<Q>(diff(a, b)));
  }
  return total;
}

template <int Q>
bool by_rank(const Line& x, const Line& y, double birth, Problem& problem) {
  rounding(FE_DOWNWARD);
  double lo = rank_cost<Q>(x, y, birth, problem.order);
  rounding(FE_UPWARD);
  double hi = rank_cost<Q>(x, y, birth, problem.order);
  if (!problem.accept<Q>({lo, hi})) return false;
  if (problem.matching)
    for (std::size_t i = 0; i < max(x.size(), y.size()); ++i)
      problem.pair(i < x.size() ? x[i].index : -1, i < y.size() ? y[i].index : -1);
  return true;
}

// Order one. Merge deaths in increasing order and let S be the signed
// prefix count (+1 for X, -1 for Y). Group events by the integer level
// crossed by S. Signs alternate on each level. It suffices to delete an
// event or pair it with the preceding crossing of its own level.
//
// Indeed, any matching has a signed prefix count D of deletions. The
// transport across a gap of length h costs at least h*|S-D|. Split this
// lower bound and each change of D into unit levels. On one level, a
// mismatch between S and D starts and ends at crossings. Two crossings
// of S pay for pairing those consecutive events. A crossing of S and a
// crossing of D pay at least the deletion cost at S, since that cost is
// 1-Lipschitz. Simultaneous crossings pay for deletion directly. These
// choices give a feasible matching, so the sum of the level optima is tight.
struct Crossing {
  Endpoint point;
  int previous;
  bool right, paired;
  double lo, neg_hi;
};

template <int P>
bool path_flow(const Line& x, const Line& y, double birth, Problem& problem) {
  vector<Crossing> events;
  events.reserve(x.size() + y.size());
  vector<int> last(x.size() + y.size(), -1);
  int level = y.size();  // Offset so that even a prefix entirely in Y fits.
  auto i = x.size(), j = y.size();
  // Bracket 1/sqrt(2) for the Euclidean deletion distance. Negative
  // upper bounds let us round all operations in the same direction.
  double k0 = P == 0 ? .5 : 0x1.6a09e667f3bccp-1;
  double k1 = P == 0 ? .5 : 0x1.6a09e667f3bcdp-1;
  if constexpr (P == -1) {
    rounding(FE_UPWARD);
    k1 = Metric<-1, 0>(problem.ground, 1, true).diagonal;
    rounding(FE_DOWNWARD);
    k0 = Metric<-1, 0>(problem.ground, 1, true).diagonal;
  }
  rounding(FE_DOWNWARD);
  while (i || j) {
    bool right = !i || (j && y[j - 1].t < x[i - 1].t);
    auto point = right ? y[--j] : x[--i];
    int slot = right ? --level : level++;
    int prev = last[slot];
    double lo = mul(sub(point.t, birth), k0);
    double neg_hi = mul(sub(birth, point.t), k1);
    bool paired = false;
    if (prev >= 0) {
      const auto& p = events[prev];
      int before = p.previous;
      double l = add(before < 0 ? 0 : events[before].lo, sub(point.t, p.point.t));
      double u = add(before < 0 ? 0 : events[before].neg_hi, sub(p.point.t, point.t));
      lo = add(lo, p.lo);
      neg_hi = add(neg_hi, p.neg_hi);
      paired = u >= neg_hi;
      lo = min(lo, l);
      neg_hi = max(neg_hi, u);
    }
    last[slot] = events.size();
    events.push_back({point, prev, right, paired, lo, neg_hi});
  }
  double lo = 0, neg_hi = 0;
  for (int id : last)
    if (id >= 0) {
      lo = add(lo, events[id].lo);
      neg_hi = add(neg_hi, events[id].neg_hi);
    }
  if (!problem.accept<1>({lo, -neg_hi})) return false;
  if (problem.matching)
    for (int id : last)
      while (id >= 0) {
        auto& e = events[id];
        int v = e.point.index, w = e.paired ? events[e.previous].point.index : -1;
        problem.pair(e.right ? w : v, e.right ? v : w);
        id = e.paired ? events[e.previous].previous : e.previous;
      }
  return true;
}

// For i>j any prefix path to (i,j) has already deleted at least i-j
// points of X. The cheapest possible deletions cost sum(A[j:i]) where
// A is the decreasing list of squared deletion costs. Find the first j
// that might be affordable by advancing a single pointer across all i.
// Apply the same reasoning to Y and the two remaining suffixes.
struct Band {
  vector<double> cost, prefix;
  vector<int> first;
  int tail = 0;

  // Called with upward rounding to bound the rank plan and prefix costs.
  Band(const Line& line, double birth, double k) : cost(line.size()), prefix(line.size() + 1), first(line.size() + 1) {
    for (std::size_t i = 0; i < line.size(); ++i) {
      double h = sub(line[i].t, birth);
      cost[i] = mul(h, mul(h, k));
      prefix[i + 1] = add(prefix[i], cost[i]);
    }
  }

  // Called with downward rounding. Only exclude a state if a lower
  // bound on its unavoidable deletions exceeds a feasible upper bound.
  void narrow(const Line& line, double birth, double k, double cap) {
    double sum = 0;
    int j = 0;
    for (int i = 1; i <= int(line.size()); ++i) {
      double h = sub(line[i - 1].t, birth);
      cost[i - 1] = mul(h, mul(h, k));
      sum = add(sum, cost[i - 1]);
      while (j < i && sub(sum, prefix[j]) > cap) ++j;
      first[i] = j;
    }
    sum = 0;
    for (auto it = cost.rbegin(); it != cost.rend(); ++it) {
      sum = add(sum, *it);
      if (sum > cap) break;
      ++tail;
    }
  }
};

struct Row {
  int first, last;
  std::size_t start;
};

// Both the recurrence and the dual check use decreasing endpoints.
struct Rounded_squares {
  const Line &x, &y;
  double birth, k;

  double deletion(double t) const {
    double h = sub(t, birth);
    return mul(h, mul(h, k));
  }
  double pair(double a, double b) const { return power<2>(diff(a, b)); }

  // With downward rounding this is a lower bound on -(a-b)^2.
  double negative(double a, double b) const {
    double t = sub(min(a, b), max(a, b));
    return mul(t, -t);
  }
  double neg_deletion(double t) const { return mul(negative(t, birth), k); }
  using Deleted = double;
  static Deleted deleted(double t) { return t; }
  static double endpoint(double t) { return t; }

  // Minimize (x-y)^2 - k*(y-birth)^2 over deleted y. The two
  // neighbors of the continuous minimizer suffice. When rounding
  // obscures the bracket, use the continuous minimum as a lower bound.
  double cap(const vector<double>& deleted, std::size_t& pos, double t) const {
    double h = sub(t, birth), top = -sub(birth, t);
    double best = deletion(t);
    auto edge = [&](double u) { return add(pair(t, u), neg_deletion(u)); };
    while (pos < deleted.size() && mul(sub(deleted[pos], birth), 1 - k) > top) ++pos;
    if (pos) best = min(best, edge(deleted[pos - 1]));
    if (pos < deleted.size()) {
      double u = deleted[pos];
      if (-mul(sub(birth, u), 1 - k) > h) return divide(mul(mul(-top, k), top), 1 - k);
      best = min(best, edge(u));
    }
    return best;
  }
};

// Sorted real pairs are optimal by the Monge inequality. Each cell has
// just three predecessors (two possible deletions or a real pair).
// The retained row endpoints never decrease, so a single row suffices.
template <bool Trace, class Costs>
double prefix_cost(const Costs& c, const vector<Row>& rows, vector<unsigned char>& trace) {
  int n = c.x.size(), m = c.y.size();
  vector<double> row(m + 1, inf), cost(m);
  for (int j = 0; j < m; ++j) cost[j] = c.deletion(c.y[j].t);
  int start = 0;
  double dx = 0, shift = 0;
  for (int i = 0; i <= n; ++i) {
    auto [lo, hi, offset] = rows[i];
    double prev = lo > start ? row[lo - 1] : inf;
    start = lo;
    double left = inf;
    for (int j = lo; j <= hi; ++j) {
      double cur = row[j];
      [[maybe_unused]] unsigned char move = 0;
      double next = add(cur, dx);
      if (j == 0) {
        if (i == 0) next = 0;
      } else {
        double across = add(left, cost[j - 1]);
        if (across < next) {
          next = across;
          move = 1;
        }
        if (i) {
          double paired = add(prev, c.pair(c.x[i - 1].t, c.y[j - 1].t));
          if (paired < next) {
            next = paired;
            move = 2;
          }
        }
      }
      if constexpr (Trace) trace[offset + (j - lo)] = move;
      prev = cur;
      row[j] = left = next;
    }
    if (i == n) break;
    dx = c.deletion(c.x[i].t);
    // A large deletion can otherwise hide every subsequent decision.
    // Every continuation crosses this row. Subtract the same number
    // from all entries and restore it in the final cost. Both operations
    // use upward rounding, so the bound still covers the chosen path.
    if constexpr (Trace) {
      // Skip this pass while even a single deletion dominates the
      // smallest prefix cost. Use the first entry as a cheap upper bound.
      if (lo > hi || row[lo] <= dx) continue;
      double least = *std::min_element(row.begin() + lo, row.begin() + hi + 1);
      if (least > dx && least < inf) {
        for (int j = lo; j <= hi; ++j) row[j] = sub(row[j], least);
        shift = add(shift, least);
      }
    }
  }
  return add(row[m], shift);
}

// An ordered matching is a path through the prefix table. In row i, the
// horizontal run deletes Y[first:last]. Compared with the previous row,
// reaching 'first' consumes one X and either zero or one Y.
inline Line coarsen(const Line& line) {
  Line a;
  a.reserve((line.size() + 1) / 2);
  for (std::size_t i = 0; i < line.size(); i += 2)
    a.push_back({i + 1 == line.size() ? line[i].t : line[i].t * .5 + line[i + 1].t * .5, 0});
  return a;
}

inline constexpr std::size_t trace_limit = 64000000;

inline std::size_t widen(int n, int m, int radius, const vector<Row>& path, vector<Row>& rows) {
  rows.resize(n + 1);
  std::size_t count = 0;
  for (int i = 0; i <= n; ++i) {
    int l = max(0, 2 * path[max(0, i - radius) / 2].first - radius);
    int r = min(m, 2 * path[(min(n, i + radius) + 1) / 2].last + radius);
    rows[i] = {l, r, count};
    count += r - l + 1;
    if (count > trace_limit) break;
  }
  return count;
}

inline void traceback(vector<Row>& rows, const vector<unsigned char>& trace, int m) {
  int n = int(rows.size()) - 1;
  int j = m;
  for (int i = n; i >= 0; --i) {
    auto r = rows[i];
    int end = j;
    auto move = [&]() { return trace[r.start + (j - r.first)]; };
    while (move() == 1) --j;
    rows[i] = {j, end, 0};
    if (move() == 2) --j;
  }
}

// Guess a path on half-size inputs. Double its row and column indices,
// widen by 'radius' in both directions and solve inside that corridor.
// The guess has no effect on the validity of the eventual certificate.
// Return an upper bound and overwrite the corridor by the chosen path.
// Save the top-level corridor when a different power needs the same search region.
inline double refine(const Line& x, const Line& y, double birth, double k, int radius, vector<Row>& rows,
                     vector<Row>* corridor = nullptr) {
  int n = x.size(), m = y.size();
  std::size_t count = 0;
  if (min(n, m) <= 2 * radius) {
    if (std::size_t(n + 1) > trace_limit / std::size_t(m + 1)) return inf;
    rows.resize(n + 1);
    for (auto& row : rows) {
      row = {0, m, count};
      count += m + 1;
    }
  } else {
    vector<Row> path;
    if (!std::isfinite(refine(coarsen(x), coarsen(y), birth, k, radius, path))) return inf;
    count = widen(n, m, radius, path, rows);
    if (count > trace_limit) return inf;
  }
  if (corridor) *corridor = rows;
  vector<unsigned char> trace(count);
  double cost = prefix_cost<true>(Rounded_squares{x, y, birth, k}, rows, trace);
  if (!std::isfinite(cost)) return inf;
  traceback(rows, trace, m);
  return cost;
}

// Linear-time dual bound for *any* sorted partial matching. Number the
// real pairs in order and first seek tight prices u_i + v_i = c_ii.
// A deleted Y fixes an upper bound on each u_i. Also impose
//   u_i <= u_j + c_ij - c_jj
// for neighboring pairs j. Monge implies the inequalities for all pairs
// by telescoping. Adjacent two-cycles have nonnegative length, so forward
// and backward relaxation suffice. Finally lower each v_i as needed to
// respect deletions. The contribution of a real pair then becomes
// min(c_ii, u_i + cap_i). This expression is monotone, so we only need
// lower bounds on the exact relaxed u_i, even in floating point.
template <class Costs>
double ordered_dual(const Costs& c, const vector<Row>& rows) {
  struct Pair {
    double a, b, u, neg;
  };
  vector<Pair> matched;
  vector<typename Costs::Deleted> dx, dy;
  matched.reserve(min(c.x.size(), c.y.size()));
  double lo = 0;
  for (int i = 0; i < int(rows.size()); ++i) {
    if (i) {
      const auto& a = c.x[i - 1].t;
      int j = rows[i - 1].last;
      if (rows[i].first == j) {
        dx.push_back(c.deleted(a));
      } else {
        const auto& b = c.y[j].t;
        matched.push_back({a, b, 0, c.negative(a, b)});
      }
    }
    for (int j = rows[i].first; j < rows[i].last; ++j) dy.push_back(c.deleted(c.y[j].t));
  }
  // For general powers all the negated upper bounds are now cached.
  // The squared case computes both signs in downward mode throughout.
  if constexpr (!std::is_same_v<Costs, Rounded_squares>) rounding(FE_DOWNWARD);
  for (const auto& a : dx) lo = add(lo, c.deletion(c.endpoint(a)));
  std::size_t pos = 0;
  auto relax = [&](Pair& p, const Pair& q) {
    double next = add(q.u, add(c.pair(p.a, q.b), q.neg));
    if (next < p.u) p.u = next;
  };
  for (int i = 0; i < int(matched.size()); ++i) {
    matched[i].u = c.cap(dy, pos, matched[i].a);
    if (i) relax(matched[i], matched[i - 1]);
  }
  for (int i = int(matched.size()) - 2; i >= 0; --i) relax(matched[i], matched[i + 1]);
  pos = 0;
  for (const auto& p : matched) {
    double allowed = add(p.u, c.cap(dx, pos, p.b));
    lo = add(lo, min(c.pair(p.a, p.b), allowed));
  }
  pos = 0;
  for (const auto& b : dy) lo = add(lo, c.cap(dx, pos, c.endpoint(b)));
  return lo;
}

template <class C>
inline void emit_path(const C& c, const vector<Row>& rows, bool swap, Problem& problem) {
  auto pair = [&](int i, int j) { problem.pair(swap ? j : i, swap ? i : j); };
  for (int i = 0; i < int(rows.size()); ++i) {
    if (i) {
      int j = rows[i - 1].last;
      pair(c.x[i - 1].index, rows[i].first == j ? -1 : c.y[j].index);
    }
    for (int j = rows[i].first; j < rows[i].last; ++j) pair(-1, c.y[j].index);
  }
}

inline bool multiscale(const Rounded_squares& c, bool swap, Problem& problem) {
  for (int radius : {1, 4, 16, 64}) {
    if (2 * radius >= int(c.y.size())) break;
    vector<Row> rows;
    rounding(FE_UPWARD);
    double hi = refine(c.x, c.y, c.birth, c.k, radius, rows);
    if (!std::isfinite(hi)) break;
    rounding(FE_DOWNWARD);
    double lo = ordered_dual(c, rows);
    // Refine a loose corridor even if its gap is within the user's tolerance.
    if (problem.refine && radius < 64 && hi - lo > 1.e-10 * hi) continue;
    if (!problem.accept<2>({lo, hi})) continue;
    if (problem.matching) emit_path(c, rows, swap, problem);
    return true;
  }
  return false;
}

template <int P>
bool squared(Line& x, Line& y, double birth, Problem& problem) {
  bool swap = x.size() < y.size();
  if (swap) x.swap(y);
  int n = x.size(), m = y.size();
  constexpr double k = P == 0 ? .25 : .5;
  Rounded_squares c{x, y, birth, k};
  if (m >= 24 && multiscale(c, swap, problem)) return true;
  // Small problems and inconclusive dual checks use the exact recurrence.
  rounding(FE_UPWARD);
  Band a(x, birth, k), b(y, birth, k);
  double cap = 0;
  for (int i = 0; i < n; ++i) {
    if (i >= m)
      cap = add(cap, a.cost[i]);
    else
      cap = add(cap, min(power<2>(diff(x[i].t, y[i].t)), add(a.cost[i], b.cost[i])));
  }
  rounding(FE_DOWNWARD);
  a.narrow(x, birth, k, cap);
  b.narrow(y, birth, k, cap);
  int stop = -1;
  vector<Row> rows(n + 1);
  std::size_t count = 0;
  for (int i = 0; i <= n; ++i) {
    int lo = max(a.first[i], m - n + i - b.tail);
    int hi = min(m, m - n + i + a.tail);
    while (stop < hi && b.first[stop + 1] <= i) ++stop;
    rows[i] = {lo, stop, count};
    count += stop - lo + 1;
    // Keep traceback storage bounded. A general solver can take over.
    if (problem.matching && count > trace_limit) {
      rounding(FE_TONEAREST);
      return false;
    }
  }
  vector<unsigned char> trace;
  double lo = prefix_cost<false>(c, rows, trace);
  rounding(FE_UPWARD);
  if (problem.matching) trace.resize(count);
  double hi = problem.matching ? prefix_cost<true>(c, rows, trace) : prefix_cost<false>(c, rows, trace);
  if (!problem.accept<2>({lo, hi})) return false;
  if (problem.matching) traceback(rows, trace, m);
  if (problem.matching) emit_path(c, rows, swap, problem);
  return true;
}

// The Monge dual applies to every convex power. Let d be the distance
// to the diagonal per unit lifetime. For h,u >= 0 the function
// |h-u|^q - (d*u)^q decreases up to u = h/(1-d^(q/(q-1))) and then
// increases. Enclose that breakpoint once, independently of h.
struct Real_costs {
  const Line &x, &y;
  double birth, q, d_lo, d_hi, slope_lo, slope_hi;

  double pair(double a, double b) const { return real_power(diff(a, b), q); }
  double deletion(double t) const { return real_power(mul(sub(t, birth), d_lo), q); }

  // The first pass of ordered_dual runs in the same upward mode as
  // the primal recurrence. Negating its results gives lower bounds.
  struct Deleted {
    double t, neg;
  };
  double negative(double a, double b) const { return -pair(a, b); }
  Deleted deleted(double t) const { return {t, -real_power(mul(sub(t, birth), d_hi), q)}; }
  static double endpoint(const Deleted& d) { return d.t; }

  double cap(const vector<Deleted>& deleted, std::size_t& pos, double t) const {
    double h = sub(t, birth), top = -sub(birth, t);
    double best = deletion(t);
    auto edge = [&](const Deleted& u) { return add(pair(t, u.t), u.neg); };
    while (pos < deleted.size() && mul(sub(deleted[pos].t, birth), slope_lo) > top) ++pos;
    if (pos) best = min(best, edge(deleted[pos - 1]));
    // Include both bracketing neighbors and all ambiguous positions.
    // If too many are ambiguous, abandon this certificate.
    for (std::size_t j = pos; j < deleted.size(); ++j) {
      if (j - pos >= 8) return -inf;
      const auto& u = deleted[j];
      best = min(best, edge(u));
      if (-mul(sub(birth, u.t), slope_hi) <= h) break;
    }
    return best;
  }
};

// Generate a corridor using the cheap squared problem, then optimize
// with the requested powers on the original endpoints. The certificate
// uses all points and is independent of the surrogate and the corridor.
inline bool ordered_real(Line& x, Line& y, double birth, Problem& problem) {
  if (problem.order == 1) return path_flow<-1>(x, y, birth, problem);
  bool swap = x.size() < y.size();
  if (swap) x.swap(y);
  double q = problem.order;
  rounding(FE_DOWNWARD);
  double d_lo = Metric<-1, 0>(problem.ground, q, true).diagonal;
  double denom_lo = sub(q, 1), denom_hi = -sub(1, q);
  double exp_lo = add(inverse(denom_hi), 1.);
  rounding(FE_UPWARD);
  double d_hi = min(1., Metric<-1, 0>(problem.ground, q, true).diagonal);
  double exp_hi = add(inverse(denom_lo), 1.);
  double power_hi = real_power(d_hi, exp_lo);
  rounding(FE_DOWNWARD);
  double slope_lo = sub(1., power_hi);
  double slope_hi = -sub(real_power(d_lo, exp_hi), 1.);
  Real_costs c{x, y, birth, q, d_lo, d_hi, slope_lo, slope_hi};
  Real_costs upper = c;
  upper.d_lo = d_hi;
  for (int radius : {1, 4, 16, 64}) {
    vector<Row> rows, corridor;
    rounding(FE_UPWARD);
    if (!std::isfinite(refine(x, y, birth, .5, radius, rows, &corridor))) break;
    const auto& end = corridor.back();
    vector<unsigned char> trace(end.start + end.last - end.first + 1);
    double hi = prefix_cost<true>(upper, corridor, trace);
    if (!std::isfinite(hi)) break;
    traceback(corridor, trace, y.size());
    double lo = ordered_dual(c, corridor);
    if (problem.refine && radius < 64 && 2 * radius < int(y.size()) && hi - lo > 1.e-10 * hi) continue;
    if (lo > -inf && problem.accept<0>({lo, hi})) {
      if (problem.matching) emit_path(c, corridor, swap, problem);
      return true;
    }
    if (2 * radius >= int(y.size())) break;
  }
  rounding(FE_TONEAREST);
  return false;
}

template <int P, int Q>
bool common(const Diagram& a, const Diagram& b, Problem& problem) {
  auto p = a.front();
  auto same = [&](bool birth) {
    auto test = [&](Point v) { return birth ? v.x == p.x : v.y == p.y; };
    return std::all_of(a.begin(), a.end(), test) && std::all_of(b.begin(), b.end(), test);
  };
  bool birth = same(true);
  if (!birth && !same(false)) return false;
  // Reflection (birth, death) -> (-death, -birth) preserves the distance.
  auto line = [birth](const Diagram& d) {
    Line r;
    r.reserve(d.size());
    for (auto v : d) r.push_back({birth ? v.y : -v.x, v.index});
    sort_line(r);
    return r;
  };
  Line x = line(a), y = line(b);
  double origin = birth ? p.x : -p.y;
  if constexpr (P == 1)
    return by_rank<Q>(x, y, origin, problem);
  else if constexpr (Q == 0)
    return ordered_real(x, y, origin, problem);
  else if constexpr (Q == 1)
    return path_flow<P>(x, y, origin, problem);
  else
    return squared<P>(x, y, origin, problem);
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif
