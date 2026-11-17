/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <algorithm>
#include <set>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "steenrod_persistence"
#include <boost/test/unit_test.hpp>

#include <gudhi/Steenrod_barcode.h>

using namespace Gudhi::steenrod_persistence;

BOOST_AUTO_TEST_CASE(symm_diff_basic) {
  BOOST_CHECK((symm_diff({1, 3}, {2, 4}) == Column{1, 2, 3, 4}));
  BOOST_CHECK((symm_diff({1, 2, 3}, {2, 3, 4}) == Column{1, 4}));
  BOOST_CHECK(symm_diff({1, 2, 3}, {1, 2, 3}).empty());
  BOOST_CHECK((symm_diff({}, {1, 2}) == Column{1, 2}));
}

BOOST_AUTO_TEST_CASE(pivot_basic) {
  BOOST_CHECK_EQUAL(pivot(Column{}), -1);
  BOOST_CHECK_EQUAL(pivot(Column{3, 7, 9}), 3);
}

// Build a Filtration_by_dim from a list of top simplices — closes the complex
// by taking all subsets and assigns filtration values in insertion order.
static Filtration_by_dim make_filtration_from_top(const std::vector<Simplex>& top) {
  // 1. Close the complex: collect every subset of every top simplex.
  std::set<Simplex> all_simplices;
  for (const Simplex& t : top) {
    const int n = static_cast<int>(t.size());
    for (int mask = 1; mask < (1 << n); ++mask) {
      Simplex s;
      for (int i = 0; i < n; ++i) {
        if (mask & (1 << i)) s.push_back(t[i]);
      }
      std::sort(s.begin(), s.end());
      all_simplices.insert(s);
    }
  }

  // 2. Sort simplices by (dim, lexicographic) — dim-first ordering is the
  //    simplest filtration that closes downward correctly.
  std::vector<Simplex> sorted(all_simplices.begin(), all_simplices.end());
  std::sort(sorted.begin(), sorted.end(), [](const Simplex& a, const Simplex& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
  });

  // 3. Bucket by dimension with absolute indices in insertion order.
  Filtration_by_dim fbd;
  for (std::size_t i = 0; i < sorted.size(); ++i) {
    const int dim = static_cast<int>(sorted[i].size()) - 1;
    while (static_cast<int>(fbd.size()) <= dim) fbd.emplace_back();
    fbd[dim].idxs.push_back(static_cast<Index>(i));
    fbd[dim].tups.push_back(sorted[i]);
  }
  return fbd;
}

// Minimal triangulation of the real projective plane RP^2 (6 vertices,
// 15 edges, 10 triangles). Its Sq^1 barcode has exactly one essential bar in
// homological dimension 2.
BOOST_AUTO_TEST_CASE(rp2_steenrod_sq1_essential) {
  const std::vector<Simplex> top = {
      {1, 2, 4}, {2, 3, 4}, {1, 3, 5}, {2, 3, 5}, {1, 4, 5},
      {1, 2, 6}, {1, 3, 6}, {3, 4, 6}, {2, 5, 6}, {4, 5, 6}};
  const auto fbd = make_filtration_from_top(top);

  const auto result = barcodes(/*k=*/1, fbd);

  // Ordinary barcode sanity: RP^2 over F_2 is acyclic-free —
  // H^0 = F_2, H^1 = F_2, H^2 = F_2 — so three essential bars total.
  int essential = 0;
  for (const auto& bars_dim : result.ordinary) {
    for (const auto& bar : bars_dim) {
      if (bar[0] == -1) ++essential;
    }
  }
  BOOST_CHECK_EQUAL(essential, 3);

  // Sq^1 essential bar in dim 2: detects the non-orientability of RP^2.
  BOOST_REQUIRE_GE(static_cast<int>(result.steenrod.size()), 3);
  int sq1_essential_dim2 = 0;
  for (const auto& bar : result.steenrod[2]) {
    if (bar[0] == -1) ++sq1_essential_dim2;
  }
  BOOST_CHECK_EQUAL(sq1_essential_dim2, 1);
}

BOOST_AUTO_TEST_CASE(dense_column_basic) {
  // 130 rows: spans three 64-bit words.
  Dense_column c(Column{3, 70, 129}, 130);
  BOOST_CHECK(!c.empty());
  BOOST_CHECK_EQUAL(c.lowest(), 3);

  // Adding a sparse column with the same pivot clears it and moves the pivot
  // up; a new entry below the old pivot cannot appear in the reduction.
  c.add(Column{3, 5, 129});
  BOOST_CHECK_EQUAL(c.lowest(), 5);
  c.add(Column{5});
  BOOST_CHECK_EQUAL(c.lowest(), 70);

  // Dense addition.
  Dense_column d(Column{70, 100}, 130);
  c.add(d);
  BOOST_CHECK_EQUAL(c.lowest(), 100);
  c.add(Column{100});
  BOOST_CHECK(c.empty());
  BOOST_CHECK_EQUAL(c.lowest(), -1);

  // Zero column from an empty sparse column.
  Dense_column z(Column{}, 10);
  BOOST_CHECK(z.empty());
}

// Filtration of the cone on the complex closed from ``top``: all base
// simplices first (dim-lex order), then the apex and every base face joined
// with it (dim-lex order). Placing the whole base before the cone is what
// produces finite Steenrod bars, which a plain dim-lex ordering never does.
static Filtration_by_dim make_cone_filtration(const std::vector<Simplex>& top, Index apex) {
  const Filtration_by_dim base = make_filtration_from_top(top);
  std::vector<Simplex> cone_faces = {{apex}};
  for (const auto& slot : base) {
    for (Simplex s : slot.tups) {
      s.push_back(apex);
      cone_faces.push_back(std::move(s));
    }
  }
  std::sort(cone_faces.begin(), cone_faces.end(), [](const Simplex& a, const Simplex& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
  });

  Filtration_by_dim fbd = base;
  Index next = 0;
  for (const auto& slot : fbd) next += static_cast<Index>(slot.idxs.size());
  for (const Simplex& s : cone_faces) {
    const int dim = static_cast<int>(s.size()) - 1;
    while (static_cast<int>(fbd.size()) <= dim) fbd.emplace_back();
    fbd[dim].idxs.push_back(next++);
    fbd[dim].tups.push_back(s);
  }
  return fbd;
}

static Barcode sorted_copy(Barcode b) {
  std::sort(b.begin(), b.end());
  return b;
}

// For every degree, the dense-column reduction, the sparse reference
// reduction, and the dense routine forced onto its fallback (zero budget)
// must return the same bars.
static int check_dense_matches_sparse(const Filtration_by_dim& fbd, int k) {
  auto rt = compute_reduced_triangular(fbd, -1);
  auto br = compute_barcode_and_coho_reps(rt, nullptr);
  auto sm = compute_steenrod_matrix(k, br.coho_reps, fbd, rt.spx2idx, 1);

  int n_finite = 0;
  for (int dim = k; dim < static_cast<int>(sm.size()); ++dim) {
    if (dim - 1 >= static_cast<int>(rt.idxs.size()) || dim >= static_cast<int>(rt.idxs.size())) continue;
    std::vector<Index> births;
    for (const Bar& bar : br.barcode[dim - k]) births.push_back(bar[1]);
    if (births.empty()) continue;

    const int n_idxs_dim = static_cast<int>(rt.idxs[dim].size());
    Matrix st_a = sm[dim], red_a = rt.reduced[dim - 1];
    Matrix st_b = sm[dim], red_b = rt.reduced[dim - 1];
    Matrix st_c = sm[dim], red_c = rt.reduced[dim - 1];

    const Barcode dense = sorted_copy(steenrod_barcode_single_dim(st_a, n_idxs_dim, rt.idxs[dim - 1], red_a, births));
    const Barcode sparse =
        sorted_copy(steenrod_barcode_single_dim_sparse(st_b, n_idxs_dim, rt.idxs[dim - 1], red_b, births));
    const Barcode fallback =
        sorted_copy(steenrod_barcode_single_dim(st_c, n_idxs_dim, rt.idxs[dim - 1], red_c, births, /*budget=*/0));

    BOOST_CHECK(dense == sparse);
    BOOST_CHECK(fallback == sparse);
    for (const Bar& bar : dense) n_finite += (bar[0] != -1);
  }
  return n_finite;
}

// 9-vertex Kuhnel-Banchoff triangulation of CP^2 (36 top 4-simplices).
static const std::vector<Simplex> cp2_top = {
    {1, 2, 4, 5, 6}, {2, 3, 5, 6, 4}, {3, 1, 6, 4, 5}, {1, 2, 4, 5, 9}, {2, 3, 5, 6, 7}, {3, 1, 6, 4, 8},
    {2, 3, 6, 4, 9}, {3, 1, 4, 5, 7}, {1, 2, 5, 6, 8}, {3, 1, 5, 6, 9}, {1, 2, 6, 4, 7}, {2, 3, 4, 5, 8},
    {4, 5, 7, 8, 9}, {5, 6, 8, 9, 7}, {6, 4, 9, 7, 8}, {4, 5, 7, 8, 3}, {5, 6, 8, 9, 1}, {6, 4, 9, 7, 2},
    {5, 6, 9, 7, 3}, {6, 4, 7, 8, 1}, {4, 5, 8, 9, 2}, {6, 4, 8, 9, 3}, {4, 5, 9, 7, 1}, {5, 6, 7, 8, 2},
    {7, 8, 1, 2, 3}, {8, 9, 2, 3, 1}, {9, 7, 3, 1, 2}, {7, 8, 1, 2, 6}, {8, 9, 2, 3, 4}, {9, 7, 3, 1, 5},
    {8, 9, 3, 1, 6}, {9, 7, 1, 2, 4}, {7, 8, 2, 3, 5}, {9, 7, 2, 3, 6}, {7, 8, 3, 1, 4}, {8, 9, 1, 2, 5}};

static const std::vector<Simplex> rp2_top = {
    {1, 2, 4}, {2, 3, 4}, {1, 3, 5}, {2, 3, 5}, {1, 4, 5}, {1, 2, 6}, {1, 3, 6}, {3, 4, 6}, {2, 5, 6}, {4, 5, 6}};

BOOST_AUTO_TEST_CASE(dense_reduction_matches_sparse_reference) {
  const std::vector<Simplex> simplex9 = {{0, 1, 2, 3, 4, 5, 6, 7, 8, 9}};
  int n_finite = 0;
  for (int k = 1; k <= 3; ++k) {
    n_finite += check_dense_matches_sparse(make_filtration_from_top(rp2_top), k);
    n_finite += check_dense_matches_sparse(make_cone_filtration(rp2_top, 7), k);
    n_finite += check_dense_matches_sparse(make_filtration_from_top(cp2_top), k);
    n_finite += check_dense_matches_sparse(make_cone_filtration(cp2_top, 10), k);
    n_finite += check_dense_matches_sparse(make_filtration_from_top(simplex9), k);
  }
  // The cones contribute finite bars, so the comparison covers the
  // finite-bar path and not only essentials.
  BOOST_CHECK_GT(n_finite, 0);
}

// End-to-end: cone on CP^2 has one finite Sq^2 bar in degree 5 (the H^2
// class, born in CP^2 and killed by the cone, with Sq^2 landing in H^4).
BOOST_AUTO_TEST_CASE(cone_cp2_sq2_finite_bar) {
  const auto result = barcodes(/*k=*/2, make_cone_filtration(cp2_top, 10));
  BOOST_REQUIRE_GE(static_cast<int>(result.steenrod.size()), 6);
  int finite = 0, essential = 0;
  for (const Bar& bar : result.steenrod[5]) (bar[0] == -1 ? essential : finite)++;
  BOOST_CHECK_EQUAL(finite, 1);
  BOOST_CHECK_EQUAL(essential, 0);
}
