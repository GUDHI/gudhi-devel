/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author: Marc Glisse
 *
 *    Copyright (C) 2026 Inria
 */

#ifndef GUDHI_BOTTLENECK_INDEX_H_
#define GUDHI_BOTTLENECK_INDEX_H_

#include <gudhi/Internal_point.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace Gudhi {
namespace persistence_diagram {
namespace bottleneck_detail {

struct Vertex {
  Internal_point point;
  double deletion;
  int mate = -1;
  int parent = -1;  // source that first reached this target
  int seen = -1;    // root of that search
  int leaf = -1;
};

struct Edge {
  double cost;
  int source, target;
  bool operator<(const Edge& other) const { return cost > other.cost; }  // min-heap
};

// Store only short lists. A change of radius invalidates them lazily.
struct Neighborhood {
  static constexpr int capacity = 16;
  double radius = -1.;
  int length = 0;
  int next = 0;
  int root = -1;
  int targets[capacity];
};

// One median-split tree per diagram. The geometry is fixed. Each search
// can hide visited targets by stamping them with its unique root index.
// free_count supports a quick search for a length-one augmenting path.
// exhausted is a search stamp for subtrees with no unvisited points.
// All cutoffs are strict. Pass the successor of r to include edges of cost r.
class Index {
  struct Node {
    int first, last, parent, axis, free_count;
    int right = -1;  // left child immediately follows the parent
    int exhausted = -1;
    double split = 0.;
  };
  std::vector<Node> nodes;
  std::vector<Internal_point> points;
  std::vector<Vertex>& vertices;
  std::uint64_t& work;

  int build(int begin, int end, int axis, int parent) {
    int i = static_cast<int>(nodes.size());
    nodes.push_back({begin, end, parent, axis, end - begin});
    if (end - begin > 10) {
      int mid = begin + (end - begin) / 2;
      std::nth_element(points.begin() + begin, points.begin() + mid, points.begin() + end,
                       [axis](const auto& a, const auto& b) { return a.vec[axis] < b.vec[axis]; });
      nodes[i].split = points[mid].vec[axis];
      build(begin, mid, 1 - axis, i);
      int right = build(mid, end, 1 - axis, i);
      nodes[i].right = right;
    } else {
      for (int j = begin; j < end; ++j) vertices[points[j].point_index].leaf = i;
    }
    return i;
  }

  // Any eligible point at or below radius suffices. Otherwise return the
  // closest eligible point strictly below best.cost, if one exists.
  template <bool free_only>
  void find(int i, int root, const Internal_point& p, double radius, Edge& best) {
    ++work;
    Node& node = nodes[i];
    if (free_only ? node.free_count == 0 : node.exhausted == root) return;
    if (node.right < 0) {
      bool empty = true;
      for (int j = node.first; j < node.last; ++j) {
        const auto& q = points[j];
        int v = q.point_index;
        if (free_only ? vertices[v].mate >= 0 : vertices[v].seen == root) continue;
        empty = false;
        double w = p.distance(q);
        if (w < best.cost) {
          best.cost = w;
          best.target = v;
        }
      }
      if (!free_only && empty) node.exhausted = root;
      return;
    }
    // Use rounded differences, just as in the actual edge predicate.
    double dx = force_to_double(p.vec[node.axis] - node.split);
    int near_child = dx < 0 ? i + 1 : node.right, far_child = dx < 0 ? node.right : i + 1;
    find<free_only>(near_child, root, p, radius, best);
    if (best.cost <= radius) return;
    if (std::abs(dx) < best.cost) find<free_only>(far_child, root, p, radius, best);
    if (!free_only && nodes[near_child].exhausted == root && nodes[far_child].exhausted == root) node.exhausted = root;
  }

  bool collect(int i, const Internal_point& p, Neighborhood& list) {
    ++work;
    const auto& node = nodes[i];
    if (node.right < 0) {
      for (int j = node.first; j < node.last; ++j) {
        const auto& q = points[j];
        if (p.distance(q) <= list.radius) {
          if (list.length == Neighborhood::capacity) return false;
          list.targets[list.length++] = q.point_index;
        }
      }
      return true;
    }
    double dx = force_to_double(p.vec[node.axis] - node.split);
    return (dx > list.radius || collect(i + 1, p, list)) && (-dx > list.radius || collect(node.right, p, list));
  }

 public:
  Index(std::vector<Vertex>& v, int first, int end, std::uint64_t& work) : vertices(v), work(work) {
    points.reserve(end - first);
    for (int i = first; i < end; ++i) {
      points.push_back(v[i].point);
      points.back().point_index = i;  // leave the graph index in the original vertex
    }
    build(0, end - first, 0, -1);
  }

  void change_free_count(int v, int delta) {
    for (int i = vertices[v].leaf; i != -1; i = nodes[i].parent) nodes[i].free_count += delta;
  }

  template <bool free_only = false>
  Edge next(int u, int root, double radius, double limit) {
    Edge edge{limit, u, -1};
    find<free_only>(0, root, vertices[u].point, radius, edge);
    return edge;
  }

  int in_range(Neighborhood& list, int u, int root, double radius, double cutoff) {
    ++work;
    if (list.radius != radius) {
      list.radius = radius;
      list.length = 0;
      if (!collect(0, vertices[u].point, list)) list.length = -1;
    }
    if (list.length < 0) return next(u, root, radius, cutoff).target;
    if (list.root != root) {
      list.root = root;
      list.next = 0;
    }
    while (list.next < list.length) {
      int v = list.targets[list.next++];
      if (vertices[v].seen != root) return v;
    }
    return -1;
  }
};

}  // namespace bottleneck_detail
}  // namespace persistence_diagram
}  // namespace Gudhi

#endif  // GUDHI_BOTTLENECK_INDEX_H_
