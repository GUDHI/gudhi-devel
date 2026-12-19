/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_BOTTLENECK_INCREMENTAL_MATCHING_H_
#define GUDHI_BOTTLENECK_INCREMENTAL_MATCHING_H_

#include <gudhi/Bottleneck/Index.h>
#include <gudhi/Bottleneck/Tolerance.h>
#include <gudhi/Persistence_graph.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace Gudhi {
namespace persistence_diagram {
namespace bottleneck_detail {

// In a chain of nested intervals, the points that cannot go to the
// diagonal form a prefix. This includes diagrams with a common birth.
inline bool nested(const std::vector<Vertex>& vertices, int begin, int end) {
  for (int i = begin + 1; i < end; ++i) {
    const auto& p = vertices[i - 1].point;
    const auto& q = vertices[i].point;
    if (p.x() > q.x() || p.y() < q.y()) return false;
  }
  return true;
}

template <typename Record>
inline double nested_distance(const std::vector<Vertex>& vertices, int split, Record record) {
  // If the first i intervals on one side must be covered, at least i
  // partners must reach far enough left and at least i far enough right.
  // By nesting, the i-th partner satisfies both conditions. Pair equal
  // ranks, allowing deletion of both when cheaper. The first side is larger.
  const int count = static_cast<int>(vertices.size()) - split;
  double answer = count < split ? vertices[count].deletion : 0.;
  if constexpr (records_pair<Record>) {
    if (count < split) record(vertices[count].point.point_index, -1);
  }
  for (int i = 0; i < count; ++i) {
    const auto& a = vertices[i];
    const auto& b = vertices[split + i];
    const double erase = (std::max)(a.deletion, b.deletion);
    const double edge = a.point.distance(b.point);
    const double cost = (std::min)(erase, edge);
    if constexpr (records_pair<Record>) {
      if (cost > answer) {
        if (edge <= erase)
          record(a.point.point_index, b.point.point_index);
        else if (a.deletion >= b.deletion)
          record(a.point.point_index, -1);
        else
          record(-1, b.point.point_index);
      }
    }
    answer = (std::max)(answer, cost);
  }
  return answer;
}

// If a prefix of k points in coordinate order must be covered, the
// opposite diagram needs at least k points up to the last coordinate + r.
// Check both ends of each axis, taking the cheapest deletion in each prefix.
inline double projection_bound(const std::vector<Vertex>& vertices, int split, double lower) {
  using Entry = std::pair<double, double>;
  std::vector<Entry> a, b;
  auto scan = [&](const auto& source, const auto& target) {
    double limit = (std::numeric_limits<double>::infinity)();
    for (std::size_t k = 0; k < source.size(); ++k) {
      limit = (std::min)(limit, source[k].second);
      if (limit <= lower) break;
      double needed = k < target.size() ? force_to_double(target[k].first - source[k].first) : limit;
      lower = (std::max)(lower, (std::min)(needed, limit));
    }
  };
  for (int axis = 0; axis < 2; ++axis) {
    a.clear();
    b.clear();
    for (int i = 0; i < static_cast<int>(vertices.size()); ++i)
      (i < split ? a : b).emplace_back(vertices[i].point.vec[axis], vertices[i].deletion);
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    scan(a, b);
    scan(b, a);
    for (auto* values : {&a, &b}) {
      std::reverse(values->begin(), values->end());
      for (auto& value : *values) value.first = -value.first;
    }
    scan(a, b);
    scan(b, a);
  }
  return lower;
}

// The optimum lies in [lower, upper]. Only an interrupted search needs
// to export pairs. Their cost is at most radius, which can exceed lower.
struct Matching_result {
  double lower, radius, upper;
  std::vector<std::pair<int, int>> pairs;
};

// Adapt the bottleneck augmenting paths of Derigs and Zimmermann (1978)
// to deletable points on both sides. Process points in order of decreasing
// deletion cost. Before considering a root of cost d > radius, the matching
// covers all previous points. At any distance below d, all those points
// and the root must be covered, but later points may still be optional.
class Incremental_matching {
  std::vector<Vertex>& vertices;
  const int split, n;
  const Tolerance tolerance;
  const std::uint64_t budget;
  std::uint64_t work = 0;
  Index a, b;
  double lower, radius;
  std::vector<Neighborhood> cache;
  std::vector<int> queue;
  std::vector<Edge> heap;
  bool projected = false;

  // Renew the tolerance only after proving a larger lower bound.
  void advance(double bound, double limit) {
    lower = bound;
    radius = (std::min)(limit, tolerance.limit(bound));
  }

  Matching_result interrupt() const {
    // Budget checks never interrupt a flip. Even during an unfinished
    // search the old pairs are valid, and every other point can be deleted.
    Matching_result result{lower, radius, radius, {}};
    for (int u = 0; u < n; ++u) {
      int v = vertices[u].mate;
      if (v < 0)
        result.upper = (std::max)(result.upper, vertices[u].deletion);
      else if (u < split)
        result.pairs.emplace_back(vertices[u].point.point_index, vertices[v].point.point_index);
    }
    return result;
  }

  void flip(int root, int last, Index& sources, Index& targets) {
    // Flip the path. Its last target is free or can release a partner
    // that has not yet been required. Interior vertices stay covered.
    int displaced = vertices[last].mate;
    if (displaced < 0) {
      targets.change_free_count(last, -1);
    } else {
      vertices[displaced].mate = -1;
      sources.change_free_count(displaced, 1);
    }
    sources.change_free_count(root, -1);
    while (last >= 0) {
      int u = vertices[last].parent;
      int previous = vertices[u].mate;
      vertices[u].mate = last;
      vertices[last].mate = u;
      last = previous;
    }
  }

  enum class Outcome { matched, finished, interrupted };

  Outcome augment(int root, double limit, Index& sources, Index& targets) {
    const double cutoff = std::nextafter(radius, (std::numeric_limits<double>::infinity)());
    int last = targets.next<true>(root, root, radius, cutoff).target;
    if (last >= 0) vertices[last].parent = root;

    // First explore just the current radius. Only if that fails do
    // we need a priority queue of edges leaving the alternating tree.
    queue.clear();
    heap.clear();
    queue.push_back(root);
    std::size_t front = 0;
    bool expand = false;
    while (last < 0) {
      if (work > budget) return Outcome::interrupted;
      if (front == queue.size()) {
        front = 0;
        if (!expand) {
          // A large failed search can indicate a regional imbalance.
          // Try the rank bounds once before expanding the search.
          if (!projected && queue.size() > 64) {
            double bound = projection_bound(vertices, split, radius);
            if (bound > radius) {
              advance((std::min)(bound, limit), limit);
              if (radius == limit) return Outcome::finished;
            }
            projected = true;
          }
          expand = true;
          continue;  // get a nearest outgoing edge for every reached source
        }
        // No path below limit. At limit the root can be deleted.
        if (heap.empty()) {
          lower = radius = limit;
          return Outcome::finished;
        }
        std::pop_heap(heap.begin(), heap.end());
        Edge edge = heap.back();
        heap.pop_back();
        // In the symmetric difference with any solution below limit,
        // the path from the root must end at a free target or displace
        // an optional source. Thus it must leave the alternating tree.
        // The cheapest outgoing edge bounds the optimum from below.
        // A stale heap key still bounds its replacement from below.
        // Recompute it before increasing the radius.
        if (vertices[edge.target].seen != root && edge.cost > radius) {
          advance(edge.cost, limit);
          if (radius == limit) return Outcome::finished;  // delete this root and the remaining suffix
        }
        queue.clear();
        queue.push_back(edge.source);
      }

      int u = queue[front];
      int v;
      if (expand) {
        Edge edge = targets.next(u, root, radius, limit);
        if (edge.cost > radius) {
          if (edge.target >= 0) {
            heap.push_back(edge);
            std::push_heap(heap.begin(), heap.end());
          }
          ++front;
          continue;
        }
        v = edge.target;
      } else {
        v = targets.in_range(cache[u], u, root, radius, cutoff);
        if (v < 0) {
          ++front;
          continue;
        }
      }
      vertices[v].seen = root;
      vertices[v].parent = u;
      int other = vertices[v].mate;
      // The mate is on the root's side. We process each side in
      // index order, so only later vertices are still optional.
      if (other < 0 || other > root)
        last = v;
      else
        queue.push_back(other);
    }

    flip(root, last, sources, targets);
    return Outcome::matched;
  }

 public:
  Incremental_matching(std::vector<Vertex>& vertices, int split, double lower, Tolerance tolerance,
                       std::uint64_t budget)
      : vertices(vertices),
        split(split),
        n(static_cast<int>(vertices.size())),
        tolerance(tolerance),
        budget(budget),
        a(vertices, 0, split, work),
        b(vertices, split, n, work),
        lower(lower),
        radius(lower) {}

  Matching_result run() {
    for (int i = 0; i < n; ++i) {
      double limit = vertices[i].deletion;
      if (limit <= radius) continue;
      // Each point must either reach the diagonal or have some partner.
      // Use a distinct stamp before the first alternating search.
      Index& targets = i < split ? b : a;
      Edge nearest = targets.next(i, -2, radius, limit);
      lower = radius = (std::max)(radius, nearest.cost);
      if (work > budget) return interrupt();
    }

    advance(lower, (std::max)(vertices.front().deletion, vertices[split].deletion));
    cache.resize(n);
    int i = 0, j = split;
    while (i < split || j < n) {
      if (work > budget) return interrupt();
      bool from_a = j == n || (i < split && vertices[i].deletion >= vertices[j].deletion);
      int root = from_a ? i++ : j++;
      double limit = vertices[root].deletion;
      if (limit <= radius) break;  // all remaining points can use the diagonal
      if (vertices[root].mate >= 0) continue;
      Outcome outcome = from_a ? augment(root, limit, a, b) : augment(root, limit, b, a);
      if (outcome == Outcome::interrupted) return interrupt();
      if (outcome == Outcome::finished) break;
    }

    // Tighten the upper bound to the realized cost before estimating.
    double upper = lower;
    if (radius > lower) {
      for (int u = 0; u < n; ++u) {
        int v = vertices[u].mate;
        if (v < 0)
          upper = (std::max)(upper, vertices[u].deletion);
        else if (u < split)
          upper = (std::max)(upper, vertices[u].point.distance(vertices[v].point));
      }
    }
    return {lower, radius, upper, {}};
  }
};

// Both finite diagrams are nonempty and the largest deletion cost
// exceeds the cost of matching the essential points.
template <typename Record = Ignore_pair>
inline Matching_result incremental_distance(const Persistence_graph& g, Tolerance tolerance, std::uint64_t budget,
                                            Record record = {}) {
  const int n = g.size();
  std::vector<Vertex> vertices;
  vertices.reserve(n);
  auto add = [&](Internal_point p) { vertices.push_back({p, p.distance_to_diagonal()}); };
  int split = 0;
  while (split < n && !g.on_the_u_diagonal(split)) add(g.get_u_point(split++));
  for (int i = 0; i < n - split; ++i) add(g.get_v_point(i));

  auto earlier = [](const Vertex& a, const Vertex& b) {
    if (a.deletion != b.deletion) return a.deletion > b.deletion;
    if (a.point.x() != b.point.x()) return a.point.x() < b.point.x();
    return a.point.y() > b.point.y();
  };
  std::sort(vertices.begin(), vertices.begin() + split, earlier);
  std::sort(vertices.begin() + split, vertices.end(), earlier);
  if (nested(vertices, 0, split) && nested(vertices, split, n)) {
    double d = (std::max)(g.bottleneck_alive(), nested_distance(vertices, split, record));
    return {d, d, d, {}};
  }

  auto result = Incremental_matching(vertices, split, g.bottleneck_alive(), tolerance, budget).run();
  if constexpr (records_pair<Record>) {
    // At a budget stop the upper bound comes from deleting all remaining
    // unmatched points. Keep its longest edge in case no better matching
    // is found. A lower bound alone need not identify a matched edge.
    for (int u = 0; u < n; ++u) {
      const auto& a = vertices[u];
      int v = a.mate;
      if (v < 0 && a.deletion == result.upper) {
        record(u < split ? a.point.point_index : -1, u < split ? -1 : a.point.point_index);
        break;
      }
      if (u < split && v >= 0 && a.point.distance(vertices[v].point) == result.upper) {
        record(a.point.point_index, vertices[v].point.point_index);
        break;
      }
    }
  }
  return result;
}

}  // namespace bottleneck_detail
}  // namespace persistence_diagram
}  // namespace Gudhi

#endif  // GUDHI_BOTTLENECK_INCREMENTAL_MATCHING_H_
