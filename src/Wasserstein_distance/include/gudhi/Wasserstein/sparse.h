/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_WASSERSTEIN_SPARSE_H_
#define GUDHI_WASSERSTEIN_SPARSE_H_

#include <gudhi/Wasserstein/geometry.h>
#include <numeric>
#include <optional>
#include <type_traits>

/// \cond
namespace Gudhi::persistence_diagram::wasserstein_detail {

// Sparse optimization followed by a dual check on the whole diagram,
// inspired by Baptiste Genest and David Coeurjolly, Scalable Exact Optimal
// Transport Assignments, arXiv:2612.22399, especially Sections 4, 5 and 8.3.
// This independent implementation uses nearest neighbors and deterministic
// median partitions. No bid or augmenting path queries the kd-tree.
struct Edge {
  int j;
  double cost;
};
struct Vertex {
  Point p;
  double diag, price;
  int mate = -1;
  vector<Edge> adj;
  Vertex(Point pt, double a, double value) : p(pt), diag(a), price(value) {}
};
using Side = vector<Vertex>;

struct Box {
  double x0 = inf, x1 = -inf, y0 = inf, y1 = -inf, vmax = 0;
};
struct Item {
  Point p;  // Local index in Side. The vertex retains the original index.
  double v;
};
struct Neighbor {
  int j = -1;
  double val = inf;
};
template <int K>
struct Neighbors {
  Neighbor a[K];
  double worst() const { return a[K - 1].val; }
  void offer(int j, double value) {
    if (value >= worst()) return;
    int k = K - 1;
    while (k > 0 && value < a[k - 1].val) {
      a[k] = a[k - 1];
      --k;
    }
    a[k] = {j, value};
  }
};

// Retain the best candidate and its three predecessors. Only the
// best value controls pruning. The other costs are never needed.
struct Recent {
  double best = inf;
  std::array<int, 4> ids{-1, -1, -1, -1};
  double worst() const { return best; }
  void offer(int j, double value) {
    if (value >= best) return;
    std::copy_backward(ids.begin(), ids.end() - 1, ids.end());
    ids[0] = j;
    best = value;
  }
};
// Cheap lower bound on ||(dx,dy)||_p^q for tree pruning. For a costly
// fractional exponent, tabulate powers of two and eight tangents of
// t^q on [1,2). All positive coefficients are constructed downwards.
// Only the full cost routine supplies edge weights.
template <class M>
struct Screen {
  Screen(const M&, int) {}
};

template <>
struct Screen<Metric<-1, 0>> {
  double q;
  vector<double> scale;
  std::array<double, 8> value, slope;
  static constexpr int base = 1074;
  Screen(const Metric<-1, 0>& metric, int size) : q(metric.q) {
    if (q == 1 || q == 2 || q == 3 || q == 4 || q == 1.5 || q > 32 || size < 48) return;
    rounding(FE_DOWNWARD);
    scale.resize(base + 64);
    scale[base] = 1;
    double up = real_power(2., q), down = real_power(.5, q);
    // Generic inputs are scaled so differences are less than 2^43.
    for (int i = 1; i < 64 && i * q <= 1000; ++i) scale[base + i] = mul(scale[base + i - 1], up);
    for (int i = 1; i <= base; ++i) {
      scale[base - i] = mul(scale[base - i + 1], down);
      if (scale[base - i] == 0) break;
    }
    for (int i = 0; i < 8; ++i) {
      double t = 1. + i * .125;
      value[i] = real_power(t, q);
      slope[i] = mul(divide(value[i], t), q);
    }
    rounding(FE_TONEAREST);
  }
  double bound(double x) const {
    if (q == 1) return x;
    if (q == 2) return square(x);
    if (q == 3) return mul(square(x), x);
    if (q == 4) return square(square(x));
    if (q == 1.5) return mul(x, square_root(x));
    if (x == 0 || scale.empty()) return real_power(x, q);
    int k;
    double t = std::frexp(x, &k) * 2;
    int i = int((t - 1) * 8);
    // The bin endpoints and the offset within the bin are exact.
    double offset = t - (1 + i * .125);
    double v = add(value[i], mul(slope[i], offset));
    return k > 64 ? real_power(x, q) : mul(v, scale[base + k - 1]);
  }
  // The p-norm dominates both the maximum coordinate and the
  // distance to the diagonal of (-dx,dy), i.e. (dx+dy) * 2^(1/p-1).
  double bound(double dx, double dy, double diagonal) const {
    return bound(max(max(dx, dy), mul(add(dx, dy), diagonal)));
  }
};

// For W1 with the infinity norm, a column contributes the maximum
// of four affine functions. Bound each of them separately over a node,
// so the extremal coordinate and its price come from the same column.
// Other metrics use a static box and a separate price bound.
template <class M>
struct Tree {
  static constexpr int leaf = 12;
  vector<Item> items;
  vector<Box> boxes;
  M metric;
  Screen<M> screen;
  static constexpr bool general = std::is_same_v<M, Metric<-1, 0>>;
  static constexpr bool weighted_box = std::is_same_v<M, Metric<0, 1>>;
  Tree(const Side& side, M metric = {})
      : boxes(4 * side.size() / leaf + 4), metric(metric), screen(metric, side.size()) {
    items.reserve(side.size());
    for (int j = 0; j < int(side.size()); ++j) {
      auto p = side[j].p;
      items.push_back({{p.x, p.y, j}, 0});
    }
    if (!items.empty()) build(1, 0, items.size());
  }
  void build(int t, int l, int r) {
    Box& b = boxes[t];
    for (int k = l; k < r; ++k) {
      Point p = items[k].p;
      b.x0 = min(b.x0, p.x);
      b.x1 = max(b.x1, p.x);
      b.y0 = min(b.y0, p.y);
      b.y1 = max(b.y1, p.y);
    }
    if (r - l <= leaf) return;
    int h = (l + r) / 2;
    bool use_x = b.x1 - b.x0 >= b.y1 - b.y0;
    std::nth_element(items.begin() + l, items.begin() + h, items.begin() + r,
                     [use_x](Item a, Item b) { return use_x ? a.p.x < b.p.x : a.p.y < b.p.y; });
    build(2 * t, l, h);
    build(2 * t + 1, h, r);
  }
  double refresh(const Side& side, int t, int l, int r) {
    double v = -inf;
    Box& box = boxes[t];
    if (r - l <= leaf) {
      if constexpr (weighted_box) box = Box{};
      for (int k = l; k < r; ++k) {
        Item& a = items[k];
        a.v = min(side[a.p.index].price, metric.diag(a.p));
        v = max(v, a.v);
        if constexpr (weighted_box) {
          // In downward rounding, negate the upper endpoints twice.
          box.x0 = min(box.x0, sub(a.p.x, a.v));
          box.x1 = max(box.x1, -sub(-a.p.x, a.v));
          box.y0 = min(box.y0, sub(a.p.y, a.v));
          box.y1 = max(box.y1, -sub(-a.p.y, a.v));
        }
      }
    } else {
      int h = (l + r) / 2;
      v = max(refresh(side, 2 * t, l, h), refresh(side, 2 * t + 1, h, r));
      if constexpr (weighted_box) {
        const auto &left = boxes[2 * t], &right = boxes[2 * t + 1];
        box.x0 = min(left.x0, right.x0);
        box.x1 = max(left.x1, right.x1);
        box.y0 = min(left.y0, right.y0);
        box.y1 = max(left.y1, right.y1);
      }
    }
    return box.vmax = v;
  }
  double bound(Point p, int t) const {
    const Box& b = boxes[t];
    double dx = max(sub(b.x0, p.x), sub(p.x, b.x1));
    double dy = max(sub(b.y0, p.y), sub(p.y, b.y1));
    if constexpr (weighted_box) return max(-b.vmax, max(dx, dy));
    dx = max(0., dx);
    dy = max(0., dy);
    if constexpr (general)
      return sub(screen.bound(dx, dy, metric.diagonal), b.vmax);
    else
      return sub(metric.cost(dx, dy), b.vmax);
  }
  template <class Collector>
  void search(Point p, Collector& result, int t, int l, int r) const {
    if (r - l <= leaf) {
      for (int k = l; k < r; ++k) {
        const Item& a = items[k];
        if constexpr (general) {
          double d = screen.bound(diff(p.x, a.p.x), diff(p.y, a.p.y), metric.diagonal);
          if (sub(d, a.v) >= result.worst()) continue;
        }
        result.offer(a.p.index, sub(metric.pair(p, a.p), a.v));
      }
      return;
    }
    int h = (l + r) / 2;
    double left = bound(p, 2 * t), right = bound(p, 2 * t + 1);
    if (left < right) {
      if (left < result.worst()) search(p, result, 2 * t, l, h);
      if (right < result.worst()) search(p, result, 2 * t + 1, h, r);
    } else {
      if (right < result.worst()) search(p, result, 2 * t + 1, h, r);
      if (left < result.worst()) search(p, result, 2 * t, l, h);
    }
  }
};

inline bool connect(Side& a, int i, Side& b, int j, double c) {
  if (!(c < a[i].diag + b[j].diag)) return false;
  for (Edge e : a[i].adj)
    if (e.j == j) return false;
  a[i].adj.push_back({j, c});
  b[j].adj.push_back({i, c});
  return true;
}

// On a translated chain, almost all nearest neighbors can be distinct
// even though every row needs a partner outside its nearest neighbors.
// Include equal and adjacent ranks to connect the chain in both directions.
// The order only proposes edges, it imposes no constraint on the matching.
template <class M>
void seed_ranks(Side& a, Side& b, const M& metric) {
  auto order = [](const Side& side) {
    vector<int> ids(side.size());
    std::iota(ids.begin(), ids.end(), 0);
    std::sort(ids.begin(), ids.end(), [&](int i, int j) {
      auto u = side[i].p, v = side[j].p;
      return u.x == v.x ? u.y < v.y : u.x < v.x;
    });
    return ids;
  };
  auto x = order(a), y = order(b);
  for (int k = 0; k < int(x.size()); ++k)
    for (int t = max(0, k - 1); t <= k + 1 && t < int(y.size()); ++t)
      connect(a, x[k], b, y[t], metric.pair(a[x[k]].p, b[y[t]].p));
}

inline void split_at_median(Diagram::iterator begin, Diagram::iterator end, bool by_y) {
  auto mid = begin + (end - begin) / 2;
  if (by_y)
    std::nth_element(begin, mid, end, [](const Point& a, const Point& b) { return a.y < b.y; });
  else
    std::nth_element(begin, mid, end, [](const Point& a, const Point& b) { return a.x < b.x; });
}

// Split both lists at the same rank, even if the two medians differ.
// Within each small block propose every pair of original points.
template <class M>
void partition_pairs(Side& a, Side& b, Diagram& x, Diagram& y, int l, int r, bool by_y, const M& metric) {
  if (r - l <= 2) {
    for (int k = l; k < r; ++k)
      for (int t = l; t < r; ++t) {
        int i = x[k].index, j = y[t].index;
        if (i >= 0 && j >= 0) connect(a, i, b, j, metric.pair(a[i].p, b[j].p));
      }
    return;
  }
  split_at_median(x.begin() + l, x.begin() + r, by_y);
  split_at_median(y.begin() + l, y.begin() + r, by_y);
  int h = (l + r) / 2;
  partition_pairs(a, b, x, y, l, h, !by_y, metric);
  partition_pairs(a, b, x, y, h, r, !by_y, metric);
}

template <class M>
void seed(Side& a, Side& b, const M& metric) {
  Diagram x, y;
  x.reserve(a.size() + b.size());
  y.reserve(a.size() + b.size());
  auto insert = [](const Side& side, Diagram& pts, Diagram& diag) {
    for (int i = 0; i < int(side.size()); ++i) {
      auto p = side[i].p;
      pts.push_back({p.x, p.y, i});
      double t = (p.x + p.y) * .5;
      diag.push_back({t, t, -1});
    }
  };
  insert(a, x, y);
  insert(b, y, x);
  partition_pairs(a, b, x, y, 0, x.size(), false, metric);
  // Equal sizes also allow cuts without the diagonal projections.
  if (a.size() == b.size()) {
    for (auto pts : {&x, &y})
      pts->erase(std::remove_if(pts->begin(), pts->end(), [](Point p) { return p.index < 0; }), pts->end());
    partition_pairs(a, b, x, y, 0, x.size(), false, metric);
  }
  // One more partition along and across the diagonal.
  for (auto pts : {&x, &y})
    for (auto& p : *pts) p = {p.x + p.y, p.y - p.x, p.index};
  partition_pairs(a, b, x, y, 0, x.size(), false, metric);
}

struct Bid_limit {};
struct Bid_budget {
  long long bids = 0, limit = 0;
};
// An unowned vertex can always pay its diagonal cost. With the sign convention
// u+v<=c, a winning bid decreases the opposite price and makes the edge tight.
inline void bid(Side& a, int i, Side& b, double& eps, Bid_budget& stats) {
  // Nearest distances can miss an expensive deletion or a transfer
  // between clusters. If one chain of displaced owners keeps cycling,
  // raise the bid increment. Later passes can reduce it again.
  const long long stride = 8LL * (a.size() + b.size());
  long long next = min(stats.bids + stride, stats.limit);
  while (i >= 0) {
    if (++stats.bids > next) {
      if (stats.bids > stats.limit) throw Bid_limit{};
      eps *= 8;
      next = min(next + stride, stats.limit);
    }
    Vertex& x = a[i];
    double best = x.diag, second = x.diag;
    const Edge* winner = nullptr;
    for (const Edge& e : x.adj) {
      double z = e.cost - b[e.j].price;
      if (z < best) winner = &e;
      second = min(second, max(best, z));
      best = min(best, z);
    }
    if (best + eps >= x.diag || !winner) {
      x.mate = -1;
      x.price = x.diag;
      break;
    }
    // Limit overshooting when only one edge has been discovered so far.
    x.price = min(x.diag, min(second + eps, best + 256 * eps));
    x.mate = winner->j;
    auto& y = b[x.mate];
    y.price = winner->cost - x.price;
    std::swap(i, y.mate);
  }
}
// Keep the old matching. Only re-bid rows that violate a restricted
// constraint by more than eps. Repair free columns in the reverse auction.
inline void phase(Side& a, Side& b, double& eps, Bid_budget& stats) {
  for (int i = 0; i < int(a.size()); ++i) {
    Vertex& x = a[i];
    for (Edge e : x.adj) {
      if (x.price > (e.cost - b[e.j].price) + eps) {
        if (x.mate >= 0) {
          b[x.mate].mate = -1;
          x.mate = -1;
        }
        bid(a, i, b, eps, stats);
        break;
      }
    }
  }
  for (int j = 0; j < int(b.size()); ++j)
    if (b[j].mate < 0 && b[j].price < b[j].diag) bid(b, j, a, eps, stats);
}

// The full search just minimized c_ij - v_j in each row. Minimize
// c_ij - u_i in the other direction over the updated sparse graph.
// Transfer the change to the partner to preserve tightness. These
// prices only initialize the next pass and never supply a bound.
inline void reprice(Side& a, Side& b, const vector<Recent>& winners) {
  for (auto& col : b) {
    if (col.mate < 0) continue;
    double v = col.diag;
    for (auto e : col.adj) v = min(v, e.cost - winners[e.j].best);
    a[col.mate].price -= v - col.price;
    col.price = v;
  }
}

// A near tie can involve cancellation against either column price.
// Allow for accumulated updates along paths. This heuristic never
// enters the bounds or the test for accepting a distance.
inline double price_tolerance(double u, const Side& b, int j, int other) {
  double scale = max(std::abs(u), std::abs(b[j].price));
  if (other >= 0) scale = max(scale, std::abs(b[other].price));
  return 128 * std::numeric_limits<double>::epsilon() * scale;
}

// Minimum reduced cost alternating paths, with a terminal for deletions at
// each vertex. No epsilon scaling. This only optimizes the restricted graph.
struct PathSolver {
  struct Node {
    double d = inf;
    int parent = -1;
  };
  struct Arc {
    double d;
    int j;
    bool operator<(const Arc& rhs) const { return d > rhs.d; }
  };
  vector<Arc> heap;
  vector<Node> nodes;
  vector<int> touched, visited;
  explicit PathSolver(int n) : nodes(n) {}
  // Raise the dual of an unmatched root until an alternating path can
  // end at a free vertex or a deletion arc. All edge lengths are slacks.
  void augment(Side& a, int root, Side& b) {
    double end = inf, dist = 0;
    int last = -1, free_j = -1, i = root;
    heap.clear();
    visited.clear();
    touched.clear();
    for (;;) {
      auto& x = a[i];
      double offset = dist - x.price;
      double to_diag = offset + x.diag;
      if (to_diag < end) {
        end = to_diag;
        last = i;
        free_j = -1;
      }
      if (end > dist) {
        for (auto e : x.adj) {
          int j = e.j;
          auto& v = nodes[j];
          double nd = max(dist, offset + (e.cost - b[j].price));
          if (nd >= min(end, v.d)) continue;
          if (b[j].mate < 0) {
            end = nd;
            last = i;
            free_j = j;
            if (nd == dist) break;
          } else {
            if (v.d == inf) touched.push_back(j);
            v.d = nd;
            v.parent = i;
            heap.push_back({nd, j});
            std::push_heap(heap.begin(), heap.end());
          }
        }
      }
      int j = -1;
      while (!heap.empty() && heap.front().d < end) {
        auto h = heap.front();
        std::pop_heap(heap.begin(), heap.end());
        heap.pop_back();
        // Only strict improvements enter the heap. Older entries
        // for the same column have a larger distance.
        if (nodes[h.j].d == h.d) {
          j = h.j;
          dist = h.d;
          break;
        }
      }
      if (j < 0) break;
      // Relaxations use nd >= dist, so settled labels cannot change.
      visited.push_back(j);
      i = b[j].mate;
    }
    if (last < 0 || !std::isfinite(end)) throw std::runtime_error("path range");
    a[root].price += end;
    for (int j : visited) {
      double adjustment = end - nodes[j].d;
      b[j].price -= adjustment;
      a[b[j].mate].price += adjustment;
    }
    for (;;) {
      int old = a[last].mate;
      a[last].mate = free_j;
      if (free_j >= 0) b[free_j].mate = last;
      if (old < 0) break;
      free_j = old;
      last = nodes[old].parent;
    }
    for (int j : touched) nodes[j] = Node{};
  }

  void solve(Side& a, Side& b, bool initial, bool keep_ties = false) {
    if (initial) {
      for (auto& col : b) {
        col.price = col.diag;
        for (auto e : col.adj) col.price = min(col.price, e.cost);
      }
    }
    // Clip row potentials after insertion. Release a pair if it ceases
    // to be tight. A free vertex with slack to the diagonal has to augment.
    for (int i = 0; i < int(a.size()); ++i) {
      auto& x = a[i];
      double d = x.diag, old = inf;
      int arg = -1;
      for (auto e : x.adj) {
        double r = e.cost - b[e.j].price;
        if (e.j == x.mate) old = r;
        if (r < d || (r == d && b[e.j].mate < 0 && (arg < 0 || b[arg].mate >= 0))) {
          d = r;
          arg = e.j;
        }
      }
      x.price = d;
      if (x.mate >= 0 && old > d && (!keep_ties || old - d > price_tolerance(d, b, x.mate, arg))) {
        b[x.mate].mate = -1;
        x.mate = -1;
      }
      if (x.mate < 0 && arg >= 0 && b[arg].mate < 0) {
        x.mate = arg;
        b[arg].mate = i;
      }
    }
    for (int i = 0; i < int(a.size()); ++i)
      if (a[i].mate < 0 && a[i].price < a[i].diag) augment(a, i, b);
    for (int j = 0; j < int(b.size()); ++j)
      if (b[j].mate < 0 && b[j].price < b[j].diag) augment(b, j, a);
  }
};
// Upper bound from the actual assignment, lower bound from a feasible dual.
// Acceptance depends only on this pass. It never uses rounded savings or
// assumes that the sparse graph contains an optimum.
template <class M>
double plan_cost(const Side& a, const Side& b, const M& metric) {
  double c = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    auto& x = a[i];
    if (x.mate < 0)
      c = add(c, metric.diag(x.p));
    else {
      auto& y = b.at(x.mate);
      if (y.mate != i) throw std::runtime_error("bad pair");
      c = add(c, metric.pair(x.p, y.p));
    }
  }
  for (int j = 0; j < int(b.size()); ++j) {
    auto& y = b[j];
    if (y.mate < 0)
      c = add(c, metric.diag(y.p));
    else if (a.at(y.mate).mate != j)
      throw std::runtime_error("bad pair");
  }
  return c;
}
template <class M>
double lower(const Side& a, const Side& b, Tree<M>& tree, vector<Recent>& winners) {
  const auto& metric = tree.metric;
  tree.refresh(b, 1, 0, b.size());
  double total = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    auto& x = a[i];
    Recent r;
    r.best = metric.diag(x.p);
    // Start the search with the current partner as an incumbent.
    // Use the same clipped price and rounding as in the tree.
    if (x.mate >= 0) {
      const auto& y = b[x.mate];
      r.offer(x.mate, sub(metric.pair(x.p, y.p), min(y.price, metric.diag(y.p))));
    }
    tree.search(x.p, r, 1, 0, b.size());
    winners[i] = r;
    if (x.mate < 0) total = add(total, r.best);
  }
  // Sum each assigned row with its column to cancel large opposite
  // potentials before accumulation. plan_cost checked the matching.
  for (const auto& y : tree.items) {
    int i = b[y.p.index].mate;
    total = add(total, i < 0 ? y.v : add(y.v, winners[i].best));
  }
  return max(0., total);
}

// Add a missing minimum and its recent alternatives. Once the global
// bound passed, keep looking for local improvements, but ignore ties
// that can appear just from rounding the minimum down.
template <class M>
int expand_graph(Side& a, Side& b, const M& metric, const vector<Recent>& winners, bool ready) {
  int changed = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    const auto& row = a[i];
    const auto& list = winners[i];
    int j = list.ids[0];
    if (j < 0 || j == row.mate) continue;
    if (ready && row.price - list.best <= price_tolerance(row.price, b, j, row.mate)) continue;
    if (!connect(a, i, b, j, metric.pair(row.p, b[j].p))) continue;
    ++changed;
    for (std::size_t k = 1; k < list.ids.size(); ++k) {
      int t = list.ids[k];
      if (t >= 0) connect(a, i, b, t, metric.pair(row.p, b[t].p));
    }
  }
  return changed;
}

// When corresponding diagrams are close, the individual nearest choices
// may already form a bijection. Zero column prices and the row minima
// are then an optimal dual. Verify the second choice and deletion too.
template <int Q, class M>
bool nearest_plan(const Side& a, const Side& b, Tree<M>& tree, Problem& problem) {
  vector<Neighbor> nearest;
  nearest.reserve(a.size());
  vector<bool> seen(b.size());
  rounding(FE_DOWNWARD);
  tree.metric = tree.metric.certified();
  double lo = 0;
  for (auto& row : a) {
    Neighbors<2> r;
    tree.search(row.p, r, 1, 0, b.size());
    auto [j, cost] = r.a[0];
    double next = min(r.a[1].val, tree.metric.diag(row.p));
    if (j < 0 || seen[j] || cost > next || (nearest.size() < 4 && cost > .25 * next)) return false;
    seen[j] = true;
    nearest.push_back({j, next});
    lo = add(lo, cost);
  }
  rounding(FE_UPWARD);
  auto upper = tree.metric.certified();
  double hi = 0;
  for (int i = 0; i < int(a.size()); ++i) {
    auto [j, next] = nearest[i];
    double cost = upper.pair(a[i].p, b[j].p);
    if (cost > next) return false;
    hi = add(hi, cost);
  }
  if (!problem.accept<Q>({lo, hi})) return false;
  if (problem.matching)
    for (int i = 0; i < int(a.size()); ++i) problem.pair(a[i].p.index, b[nearest[i].j].p.index);
  return true;
}

// Group nearby queries and adjacency lists for cache locality.
// The order within each small block has no geometric significance.
inline void spatial_order(Diagram::iterator begin, Diagram::iterator end, bool axis = false) {
  if (end - begin <= 16) return;
  auto mid = begin + (end - begin) / 2;
  split_at_median(begin, end, axis);
  spatial_order(begin, mid, !axis);
  spatial_order(mid, end, !axis);
}

// Internal overrides allow benchmarks and tests to exercise each solver.
enum class Solver { automatic, auction, paths };

template <int P, int Q>
bool sparse(Diagram& x, Diagram& y, Problem& problem, Solver& method, Metric<P, Q> metric) {
  using M = Metric<P, Q>;
  const int n = x.size(), m = y.size();
  if (min(n, m) >= 2048) {
    spatial_order(x.begin(), x.end());
    spatial_order(y.begin(), y.end());
  }
  Side a, b;
  a.reserve(n);
  b.reserve(m);
  for (auto p : x) {
    double d = metric.diag(p);
    a.emplace_back(p, d, d);
  }
  for (auto p : y) b.emplace_back(p, metric.diag(p), 0.);

  Tree<M> tree(b, metric);
  const bool refine = problem.refine;
  if (n == m && n >= 64 && method == Solver::automatic) {
    if (nearest_plan<Q>(a, b, tree, problem)) return true;
    rounding(FE_TONEAREST);
    tree.metric = metric;
  }
  double sum = 0;
  vector<bool> seen(m);
  int unique = 0;
  long long density = 0;
  for (int i = 0; i < n; ++i) {
    Neighbors<6> r;
    tree.search(a[i].p, r, 1, 0, m);
    sum += min(a[i].diag, r.a[0].val);
    int j = r.a[0].j;
    if (j >= 0 && r.a[0].val < a[i].diag && !seen[j]) {
      ++unique;
      seen[j] = true;
    }
    // Reserve room on both sides for later passes in dense neighborhoods.
    if (r.worst() < a[i].diag) {
      a[i].adj.reserve(16);
      for (auto e : r.a) b[e.j].adj.reserve(16);
    }
    for (auto e : r.a)
      if (e.j >= 0) connect(a, i, b, e.j, e.val);
  }
  for (auto& col : b) {
    density += col.adj.size();
    double best = col.diag;
    for (Edge e : col.adj) best = min(best, e.cost);
    sum += best;
  }
  // Zero nearest-neighbor cost need not mean equal multiplicities.
  if (n && m && sum == 0) {
    for (auto& row : a) sum += row.diag;
    for (auto& col : b) sum += col.diag;
    sum *= .0625;
  }
  // Avoid median cuts on sparse or highly unbalanced instances.
  bool nearly_bijective = 100LL * unique >= 98LL * max(n, m);
  bool seed_now = !nearly_bijective && density >= 4LL * n && max(n, m) <= 2 * min(n, m);
  if (seed_now) {
    seed(a, b, metric);
  } else if (nearly_bijective && unique < max(n, m) && density >= 4LL * n) {
    seed_ranks(a, b, metric);
  }

  // With few conflicts shortest paths often finish in just one pass.
  // Prefer paths for tight tolerances. The same distance test applies
  // regardless of the optimizer, with no promise of an optimal plan.
  bool tight = refine || (method == Solver::automatic && problem.delta <= 1.e-6);
  bool use_paths =
      tight || method == Solver::paths || (method == Solver::automatic && (nearly_bijective || density < 2LL * n));
  method = use_paths ? Solver::paths : Solver::auction;
  PathSolver path(use_paths ? max(n, m) : 0);
  Bid_budget stats{0, 10000LL * (n + m + 1)};
  double eps = sum / (n + m);
  // For dense balanced problems, use auction passes to move prices
  // close to their final values before any shortest paths.
  bool warming = tight && seed_now && n >= 512 && density >= 5LL * n;
  // After warm-starting, rounding in the price updates can repeatedly
  // break almost tight pairs and trigger long alternating paths.
  bool keep_ties = warming;
  const bool alternate = seed_now && min(n, m) >= 2048 && (warming || !use_paths);
  std::optional<Tree<M>> reverse;
  bool swapped = false;
  vector<Recent> winners(alternate ? max(n, m) : n);
  constexpr int max_steps = 100;
  for (int step = 0; step < max_steps; ++step) {
    if (use_paths && !warming) {
      path.solve(a, b, step == 0, keep_ties);
    } else {
      try {
        if (!(eps > 0 && std::isfinite(eps))) throw Bid_limit{};
        phase(a, b, eps, stats);
        // Once the first pass has added candidates, alternate which
        // side searches for missing edges and starts the next auction.
        // Build the other index only if a second auction was needed.
        if (alternate && step > 0) {
          if (!reverse) reverse.emplace(a, metric);
          a.swap(b);
          swapped = !swapped;
        }
      } catch (const Bid_limit&) {
        if (!warming) return false;
        // A bid may have been interrupted. Reset to an empty plan.
        for (auto& row : a) row.mate = -1;
        for (auto& col : b) col.mate = -1;
        warming = false;
        keep_ties = false;
        path.solve(a, b, true);
      }
    }
    for (auto& col : b)
      if (!std::isfinite(col.price)) return false;
    double lo, hi;
    auto& index = swapped ? *reverse : tree;
    auto certify = [&]() {
      rounding(FE_UPWARD);
      hi = plan_cost(a, b, metric.certified());
      rounding(FE_DOWNWARD);
      index.metric = metric.certified();
      lo = lower<M>(a, b, index, winners);
      rounding(FE_TONEAREST);
    };
    bool checked = true;
    if constexpr (Q == 0) {
      // Untrusted libm costs suffice for proposing new edges. Repeat
      // both passes with directed arithmetic before accepting a result.
      index.metric = metric;
      hi = plan_cost(a, b, metric);
      lo = lower<M>(a, b, index, winners);
      if (problem.delta == inf) {
        // With refinement we can defer the expensive pass until there
        // are no new edges (below) or the last iteration is reached.
        checked = !warming && (!refine || step + 1 == max_steps);
      } else {
        double target = 1.01 * metric.q * problem.delta;
        checked = !warming && (target == inf || hi - lo <= target * hi);
      }
    }
    if (checked) certify();
    bool ready = checked && !warming && problem.accept<Q>({lo, hi});
    if (!ready || refine) {
      int changed = expand_graph(a, b, metric, winners, ready);
      if (warming || !use_paths) reprice(a, b, winners);
      if (warming) {
        // Each new minimum can force a costly path search. Stay with
        // bidding longer while many rows are still finding new edges.
        // Reserve at least three quarters of the passes for paths.
        double target = problem.order == 1 ? .06 : .02;
        if (changed > int(a.size()) / 8) target = problem.order == 1 ? .01 : .001;
        warming = step + 1 < max_steps / 4 && hi - lo > target * hi;
      } else if (refine && changed && step + 1 < max_steps) {
        ready = false;
      } else if (use_paths && !changed) {
        if (!checked) certify();
        ready = problem.accept<Q>({lo, hi});
        if (!ready) {
          // Retry without the local tie heuristic before giving up.
          if (!keep_ties) return false;
          keep_ties = false;
        }
      }
    }
    if (ready) {
      if (problem.matching) {
        if (swapped) a.swap(b);
        for (auto& row : a) problem.pair(row.p.index, row.mate < 0 ? -1 : b[row.mate].p.index);
        for (auto& col : b)
          if (col.mate < 0) problem.pair(-1, col.p.index);
      }
      return true;
    }
    // To first order, a relative error delta on distance corresponds
    // to order * delta on cost. Try this error per vertex before
    // bidding more finely. Only the full check controls acceptance.
    double next = min(max(eps / 5, (hi - lo) / (5. * (n + m))), hi / (n + m));
    if (!use_paths && problem.delta < inf && hi > 0) {
      double target = problem.order * problem.delta * hi / (n + m);
      if (eps > target) next = max(next, target);
    }
    eps = next;
  }
  return false;
}

}  // namespace Gudhi::persistence_diagram::wasserstein_detail
/// \endcond

#endif  // GUDHI_WASSERSTEIN_SPARSE_H_
