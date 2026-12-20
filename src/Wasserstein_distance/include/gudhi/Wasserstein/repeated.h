/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */
#ifndef GUDHI_WASSERSTEIN_REPEATED_H_
#define GUDHI_WASSERSTEIN_REPEATED_H_

#include <gudhi/Wasserstein/geometry.h>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// Avoid a quadratic number of indistinguishable pairs. Each distinct
// location has an integral supply or demand. The last row and column
// stand for the diagonal, with multiplicity equal to the opposite size.
struct Location {
  Point p;
  int count = 0;
  vector<int> copies;
};
using Locations = vector<Location>;

inline bool group_locations(const Diagram& d, Locations& sites, bool matching) {
  for (auto p : d) {
    auto it = std::find_if(sites.begin(), sites.end(), [&](const Location& s) { return s.p.x == p.x && s.p.y == p.y; });
    if (it == sites.end()) {
      if (sites.size() == 16) return false;
      sites.push_back({p, 0, {}});
      it = sites.end() - 1;
    }
    ++it->count;
    if (matching) it->copies.push_back(p.index);
  }
  return true;
}

struct Shipment {
  double cost;
  int flow = 0;
};
using Transport = vector<vector<Shipment>>;

// Successive shortest augmenting paths on a small dense transportation
// problem. A step j -> k undoes one shipment i -> j and sends it to k.
// The column prices make these lengths nonnegative up to roundoff.
inline bool transport(const Locations& x, const Locations& y, Transport& plan, vector<double>& price) {
  int n = x.size(), m = y.size();
  vector<int> need, row(m), prev(m);
  vector<double> distance(m);
  vector<bool> seen(m);
  for (auto& site : y) need.push_back(site.count);
  int budget = 4 * n * m;
  for (int source = 0; source < n; ++source) {
    int supply = x[source].count;
    while (supply > 0) {
      if (--budget < 0) return false;
      for (int j = 0; j < m; ++j) {
        distance[j] = plan[source][j].cost - price[j];
        row[j] = source;
        prev[j] = -1;
        seen[j] = false;
      }
      int target = -1;
      for (;;) {
        int j = -1;
        for (int k = 0; k < m; ++k)
          if (!seen[k] && (j < 0 || distance[k] < distance[j])) j = k;
        if (j < 0 || !std::isfinite(distance[j])) return false;
        if (need[j]) {
          target = j;
          break;
        }
        seen[j] = true;
        for (int i = 0; i <= source; ++i) {
          if (!plan[i][j].flow) continue;
          double old = plan[i][j].cost - price[j];
          for (int k = 0; k < m; ++k) {
            if (seen[k]) continue;
            double d = distance[j] + max(0., (plan[i][k].cost - price[k]) - old);
            if (d < distance[k]) {
              distance[k] = d;
              row[k] = i;
              prev[k] = j;
            }
          }
        }
      }
      for (int j = 0; j < m; ++j)
        if (seen[j]) price[j] += distance[j] - distance[target];
      int amount = min(supply, need[target]);
      for (int j = target; prev[j] >= 0; j = prev[j]) amount = min(amount, plan[row[j]][prev[j]].flow);
      for (int j = target; j >= 0; j = prev[j]) {
        plan[row[j]][j].flow += amount;
        if (prev[j] >= 0) plan[row[j]][prev[j]].flow -= amount;
      }
      supply -= amount;
      need[target] -= amount;
    }
  }
  return true;
}

template <class M>
double site_cost(const Location& a, const Location& b, const M& metric) {
  if (a.p.index < 0) return b.p.index < 0 ? 0 : metric.diag(b.p);
  return b.p.index < 0 ? metric.diag(a.p) : metric.pair(a.p, b.p);
}

// Any column prices work. Recompute the largest feasible row prices
// against all sites with downward rounding. Bound the flow separately.
template <class M>
Costs transport_bounds(const Locations& x, const Locations& y, const Transport& plan, const vector<double>& price,
                       const M& metric) {
  Costs c;
  rounding(FE_DOWNWARD);
  auto lower = metric.certified();
  for (std::size_t j = 0; j < y.size(); ++j) c.lo = add(c.lo, mul(price[j], y[j].count));
  for (const auto& a : x) {
    double u = inf;
    for (std::size_t j = 0; j < y.size(); ++j) u = min(u, sub(site_cost(a, y[j], lower), price[j]));
    c.lo = add(c.lo, mul(u, a.count));
  }
  rounding(FE_UPWARD);
  auto upper = metric.certified();
  for (std::size_t i = 0; i < x.size(); ++i)
    for (std::size_t j = 0; j < y.size(); ++j)
      if (plan[i][j].flow) c.hi = add(c.hi, mul(site_cost(x[i], y[j], upper), plan[i][j].flow));
  return c;
}

template <int Q, class M>
bool repeated(const Diagram& a, const Diagram& b, Problem& problem, const M& metric) {
  if (a.size() + b.size() < 128) return false;
  Locations x, y;
  if (!group_locations(a, x, problem.matching) || !group_locations(b, y, problem.matching)) return false;
  x.push_back({{}, int(b.size()), {}});
  y.push_back({{}, int(a.size()), {}});
  Transport plan(x.size(), vector<Shipment>(y.size()));
  vector<double> price(y.size());
  for (std::size_t i = 0; i < x.size(); ++i)
    for (std::size_t j = 0; j < y.size(); ++j) plan[i][j].cost = site_cost(x[i], y[j], metric);
  if (!transport(x, y, plan, price) || !problem.accept<Q>(transport_bounds(x, y, plan, price, metric))) return false;
  if (problem.matching) {
    auto take = [](Location& s) {
      if (s.p.index < 0) return -1;
      int i = s.copies.back();
      s.copies.pop_back();
      return i;
    };
    for (std::size_t i = 0; i < x.size(); ++i)
      for (std::size_t j = 0; j < y.size(); ++j) {
        if (i + 1 == x.size() && j + 1 == y.size()) continue;
        for (int k = 0; k < plan[i][j].flow; ++k) problem.pair(take(x[i]), take(y[j]));
      }
  }
  return true;
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond
#endif  // GUDHI_WASSERSTEIN_REPEATED_H_
