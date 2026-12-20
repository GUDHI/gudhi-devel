/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */
#ifndef GUDHI_WASSERSTEIN_GRID_H_
#define GUDHI_WASSERSTEIN_GRID_H_

#include <gudhi/Wasserstein/geometry.h>
#include <numeric>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// W1 with the infinity norm on an exact lattice. In units of half a
// lattice step, each of the eight neighbor moves costs 2. A shortest
// path between bars can stay strictly above the diagonal. Join the first
// two rows of the triangle to a common reservoir at costs 1 and 2.
// Moving inward diagonally then realizes every deletion at its exact cost.
// For W2 use a directed bipartite graph on distinct sites instead, with
// the same reservoir and integer augmenting path solver.
template <int P, int Q>
class Grid_flow {
  struct Arc {
    int to, reverse, cost, flow;
    bool forward;
  };
  struct Site {
    vector<Arc> arcs;
    long long price = 0;
    int excess = 0;
    int distance = unseen, back = -1;
    vector<int> x, y;
  };
  static constexpr int unseen = std::numeric_limits<int>::max();
  static constexpr int diagonal = 0;
  vector<Site> sites;
  vector<int> touched, settled;
  // The undirected W1 problem has reduced lengths in [0,4]. In the
  // directed problem, a demand is reachable through the reservoir for
  // at most twice the maximum deletion cost. All prices are nonpositive
  // and a site still in deficit has never been settled, hence has price 0.
  vector<vector<int>> queue;
  vector<int> used;
  int offset;
  struct Bar {
    int b, d, id;
  };
  vector<Bar> left, right;

  static int cost(Bar x, Bar y) {
    int dx = std::abs(x.b - y.b), dy = std::abs(x.d - y.d);
    if constexpr (P == 0) return 4 * max(dx, dy) * max(dx, dy);
    if constexpr (P == 1) return (dx + dy) * (dx + dy);
    return 2 * (dx * dx + dy * dy);
  }
  void push(int u, int d) {
    int bucket = Q == 1 ? d % 5 : d;
    if (queue[bucket].empty()) used.push_back(bucket);
    queue[bucket].push_back(u);
  }

  void link(int a, int b, int cost) {
    auto &x = sites[a].arcs, &y = sites[b].arcs;
    x.push_back({b, int(y.size()), cost, 0, true});
    y.push_back({a, int(x.size() - 1), cost, 0, Q == 1});
  }

  // Send as many units as possible along a cheapest residual path.
  // Arc flow is signed. Undoing existing flow costs minus the arc length.
  void augment(int source) {
    for (int k : used) queue[k].clear();
    used.clear();
    for (int u : touched) sites[u].distance = unseen;
    touched.clear();
    settled.clear();
    sites[source].distance = 0;
    touched.push_back(source);
    push(source, 0);
    int d = 0, target = -1;
    for (;;) {
      if (Q == 2 && d >= int(queue.size())) throw std::logic_error("No augmenting path");
      auto& q = queue[Q == 1 ? d % 5 : d];
      if (q.empty()) {
        ++d;
        continue;
      }
      int u = q.back();
      q.pop_back();
      auto& s = sites[u];
      if (s.distance != d) continue;
      if (s.excess < 0) {
        target = u;
        break;
      }
      settled.push_back(u);
      for (auto e : s.arcs) {
        if (Q == 2 && !e.forward && e.flow == 0) continue;
        auto& v = sites[e.to];
        auto length = s.price - v.price + (e.flow < 0 ? -e.cost : e.cost);
        if (length < 0 || (Q == 1 && length > 4)) throw std::logic_error("Invalid reduced cost in Wasserstein flow");
        if (d + length >= v.distance || (Q == 2 && d + length >= int(queue.size()))) continue;
        if (v.distance == unseen) touched.push_back(e.to);
        v.distance = d + length;
        v.back = e.reverse;
        push(e.to, v.distance);
      }
    }
    for (int u : settled) sites[u].price += sites[u].distance - d;
    int amount = min(sites[source].excess, -sites[target].excess);
    for (int v = target; v != source;) {
      auto& back = sites[v].arcs[sites[v].back];
      if (back.flow > 0) amount = min(amount, back.flow);
      v = back.to;
    }
    sites[source].excess -= amount;
    sites[target].excess += amount;
    for (int v = target; v != source;) {
      auto& back = sites[v].arcs[sites[v].back];
      back.flow -= amount;
      sites[back.to].arcs[back.reverse].flow += amount;
      v = back.to;
    }
  }

  // Follow positive flow to a demand, splitting paths at the diagonal
  // even when the reservoir is balanced. There are no cycles since W1
  // prices strictly increase along flow and the W2 graph is acyclic.
  void extract(int u, int index, Problem& problem) {
    do {
      auto& arcs = sites[u].arcs;
      auto e = std::find_if(arcs.begin(), arcs.end(), [](Arc a) { return a.flow > 0; });
      if (e == arcs.end()) throw std::logic_error("Invalid Wasserstein flow");
      --e->flow;
      u = e->to;
    } while (u != diagonal && sites[u].y.empty());
    if (u == diagonal)
      problem.pair(index, -1);
    else {
      problem.pair(index, sites[u].y.back());
      sites[u].y.pop_back();
    }
  }

 public:
  static int id(int b, int d) { return 1 + d * (d - 1) / 2 + b; }
  explicit Grid_flow(int span)
      : sites(Q == 1 ? id(span, span) : 2 * id(span, span) - 1),
        queue(Q == 1 ? 5 : 2 * span * span + 1),
        offset(id(span, span) - 1) {
    if constexpr (Q == 2) return;
    for (int d = 1; d <= span; ++d)
      for (int b = 0; b < d; ++b) {
        int u = id(b, d);
        if (d - b <= 2) link(u, diagonal, d - b);
        if (b) link(u, id(b - 1, d), 2);
        for (int k = max(0, b - 1); k <= min(b + 1, d - 2); ++k) link(u, id(k, d - 1), 2);
      }
  }

  void add(int u, bool right, int index, bool matching) {
    if (Q == 2 && right) u += offset;
    int sign = right ? -1 : 1;
    sites[u].excess += sign;
    sites[diagonal].excess -= sign;
    if (matching) (right ? sites[u].y : sites[u].x).push_back(index);
  }

  // For squared costs a path through intermediate sites could be
  // cheaper than a direct pair. Use distinct copies of the sites and
  // allow only X -> Y, X -> diagonal and diagonal -> Y.
  void bipartite(int span, int radius) {
    for (int d = 1; d <= span; ++d)
      for (int b = 0; b < d; ++b) {
        int u = id(b, d);
        int deletion = (d - b) * (d - b);
        if (sites[u].excess) {
          left.push_back({b, d, u});
          link(u, diagonal, deletion);
        }
        if (sites[u + offset].excess) {
          right.push_back({b, d, u + offset});
          link(diagonal, u + offset, deletion);
        }
      }
    for (auto x : left)
      for (auto y : right)
        if (std::max(std::abs(x.b - y.b), std::abs(x.d - y.d)) <= radius) link(x.id, y.id, cost(x, y));
  }

  // Repair the row prices against every omitted pair, weighted by
  // the number of copies of that row in the original diagram.
  long long lower(long long value) {
    for (auto x : left) {
      long long gap = 0;
      for (auto y : right) gap = min(gap, cost(x, y) + sites[x.id].price - sites[y.id].price);
      if (gap)
        for (auto e : sites[x.id].arcs) value += gap * e.flow;
    }
    return max(0LL, value);
  }

  long long solve() {
    // Process real excesses before the high-degree diagonal.
    for (int u = int(sites.size()) - 1; u >= 0; --u)
      while (sites[u].excess > 0) augment(u);
    long long value = 0;
    for (auto& s : sites) {
      if (s.excess) throw std::logic_error("Unbalanced Wasserstein flow");
      for (auto e : s.arcs) {
        if (!e.forward) continue;
        auto slack = e.cost + s.price - sites[e.to].price;
        if (slack < 0 || (e.flow > 0 && slack)) throw std::logic_error("Invalid Wasserstein flow dual");
        if (e.flow > 0) value += static_cast<long long>(e.cost) * e.flow;
      }
    }
    return value;
  }

  void matching(Problem& problem) {
    for (auto& s : sites)
      while (!s.x.empty() && !s.y.empty()) {
        problem.pair(s.x.back(), s.y.back());
        s.x.pop_back();
        s.y.pop_back();
      }
    for (int u = 1; u < int(sites.size()); ++u)
      for (int i : sites[u].x) extract(u, i, problem);
    for (auto& s : sites)
      for (int j : s.y) problem.pair(-1, j);
  }
};

template <int P, int Q>
bool grid(const Diagram& a, const Diagram& b, Problem& problem) {
  if (a.size() + b.size() < 128) return false;
  double low = a.front().x, high = a.front().y;
  for (auto d : {&a, &b})
    for (auto v : *d) {
      low = min(low, v.x);
      high = max(high, v.y);
    }
  // Probe at most 256 levels in a power-of-two unit. Require an exact
  // round trip for every coordinate before any conversion to an integer.
  int shift = 7 - std::ilogb(high - low);
  double origin = std::scalbn(low, shift);
  if (std::abs(origin) > 0x1p52 || std::trunc(origin) != origin) return false;
  auto tick = [&](double v) { return int(std::scalbn(v, shift) - origin); };
  double range = std::scalbn(high, shift) - origin;
  if (!(range >= 1 && range <= 255) || std::trunc(range) != range || std::scalbn(origin, -shift) != low) return false;
  using Flow = Grid_flow<P, Q>;
  // The GCD can only decrease as more coordinates arrive. As soon
  // as the implied span is too large, no later point can rescue it.
  int extent = int(range), unit = extent;
  auto affordable = [&](int span) {
    auto sites = Flow::id(span, span);
    if constexpr (Q == 2) return span <= 40 && 5u * sites <= a.size() + b.size();
    return 2u * sites <= a.size() + b.size();
  };
  for (auto d : {&a, &b})
    for (auto v : *d)
      for (double t : {v.x, v.y}) {
        double z = std::scalbn(t, shift);
        if (std::trunc(z) != z || std::scalbn(z, -shift) != t || !(z - origin >= 0 && z - origin <= range))
          return false;
        if (unit != 1) {
          unit = std::gcd(unit, int(z - origin));
          if (!affordable(extent / unit)) return false;
        }
      }
  int span = extent / unit;
  // Try successively larger neighborhoods before falling back to the sparse solver.
  // At order two span <= 40, so there are at most 820 sites per side.
  for (int radius : {2, 4, 8}) {
    Flow flow(span);
    for (auto d : {&a, &b})
      for (auto v : *d) flow.add(Flow::id(tick(v.x) / unit, tick(v.y) / unit), d == &b, v.index, problem.matching);
    if constexpr (Q == 2) flow.bipartite(span, radius);
    auto value = flow.solve();
    auto lower = Q == 1 ? value : flow.lower(value);
    // Costs are integers in units of (grid spacing)^q / divisor.
    // The total number of points times 255^2 is below 2^53.
    int factor = Q == 1 ? unit : unit * unit;
    int exponent = -Q * shift - (Q == 1 ? 1 : P == 0 ? 2 : P == 1 ? 0 : 1);
    double hi = std::scalbn(double(value * factor), exponent);
    double lo = std::scalbn(double(lower * factor), exponent);
    if (std::scalbn(hi, -exponent) != value * factor || std::scalbn(lo, -exponent) != lower * factor) return false;
    if ((!problem.refine || lower == value) && problem.accept<Q>({lo, hi})) {
      if (problem.matching) flow.matching(problem);
      return true;
    }
    if (Q == 1 || radius >= span) break;
  }
  return false;
}
}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif
