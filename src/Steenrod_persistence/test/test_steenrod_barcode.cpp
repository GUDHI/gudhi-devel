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
#include <cstddef>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#define BOOST_TEST_DYN_LINK
#define BOOST_TEST_MODULE "steenrod_persistence"
#include <boost/test/unit_test.hpp>

#include <gudhi/Steenrod_barcode.h>
#include <gudhi/Steenrod_barcode_values.h>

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

// Build a Filtration_by_dim from the simplices of a complex (each sorted, no
// duplicates): they enter by dimension, then in lexicographic order, the
// simplest filtration that closes downward correctly.
static Filtration_by_dim make_dim_lex_filtration(std::vector<Simplex> simplices) {
  std::sort(simplices.begin(), simplices.end(), [](const Simplex& a, const Simplex& b) {
    if (a.size() != b.size()) return a.size() < b.size();
    return a < b;
  });

  // Bucket by dimension with absolute indices in insertion order.
  Filtration_by_dim fbd;
  for (std::size_t i = 0; i < simplices.size(); ++i) {
    const int dim = static_cast<int>(simplices[i].size()) - 1;
    while (static_cast<int>(fbd.size()) <= dim) fbd.emplace_back();
    fbd[dim].idxs.push_back(static_cast<Index>(i));
    fbd[dim].tups.push_back(std::move(simplices[i]));
  }
  return fbd;
}

// Build a Filtration_by_dim from a list of top simplices: closes the complex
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

  // 2. Order them by (dim, lexicographic).
  return make_dim_lex_filtration(std::vector<Simplex>(all_simplices.begin(), all_simplices.end()));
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

  // Ordinary barcode sanity: RP^2 has H^0 = H^1 = H^2 = F_2 over F_2,
  // so three essential bars in total.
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

// Number of essential and of finite bars in one degree.
static std::pair<int, int> count_bars(const Barcode& bars) {
  int essential = 0, finite = 0;
  for (const Bar& bar : bars) (bar[0] == -1 ? essential : finite)++;
  return {essential, finite};
}

// Triangulation of the real projective space RP^n with 2^(n+1) - 1 vertices.
//
// The barycentric subdivision of the boundary of the (n+1)-simplex is an
// n-sphere whose vertices are the non-empty proper subsets of {0, ..., n+1}
// and whose simplices are the chains of such subsets. Complementation is a
// free simplicial involution on it, the antipodal map. No vertex is joined by
// an edge path of length less than 3 to its complement (a set comparable to
// both S and its complement would be empty or everything), so the quotient
// is a simplicial complex: its vertices are the pairs {S, complement of S},
// numbered here by the smaller of the two bit masks, and its simplices are
// the images of the chains.
static Filtration_by_dim make_projective_space_filtration(int n) {
  const int m = n + 2;                  // size of the ground set
  const Index full = (Index{1} << m) - 1;

  // Depth-first enumeration of the chains S_1 < S_2 < ... of non-empty proper
  // subsets; ``chain`` holds the vertices of the quotient met so far.
  std::vector<Simplex> simplices;
  Simplex chain;
  auto extend = [&](auto&& self, Index last) -> void {
    for (Index next = last + 1; next < full; ++next) {
      if ((next & last) != last) continue;   // not a superset of the last one
      chain.push_back(std::min(next, full ^ next));
      Simplex simplex = chain;
      std::sort(simplex.begin(), simplex.end());
      simplices.push_back(std::move(simplex));
      self(self, next);
      chain.pop_back();
    }
  };
  extend(extend, 0);

  // A chain and its image under complementation give the same simplex.
  std::sort(simplices.begin(), simplices.end());
  simplices.erase(std::unique(simplices.begin(), simplices.end()), simplices.end());
  return make_dim_lex_filtration(std::move(simplices));
}

// Sq^3 on RP^6. The mod 2 cohomology ring of RP^6 is F_2[x]/(x^7) with x in
// degree 1, and Sq^k x^j = binomial(j, k) x^(j+k). For k = 3 the coefficient
// binomial(j, 3) is odd for j = 3 (and j = 7, out of range), so the only
// non-zero value is Sq^3 x^3 = x^6: the cup square of the class of degree 3.
// With every simplex at its own filtration index, x^3 and x^6 are essential
// classes, hence the Sq^3 barcode is a single essential bar, in degree 6.
BOOST_AUTO_TEST_CASE(rp6_sq3_single_essential_bar) {
  const auto fbd = make_projective_space_filtration(6);
  BOOST_REQUIRE_EQUAL(static_cast<int>(fbd.size()), 7);
  BOOST_CHECK_EQUAL(static_cast<int>(fbd[0].idxs.size()), 127);
  BOOST_CHECK_EQUAL(static_cast<int>(fbd[6].idxs.size()), 20160);   // 8! / 2

  const auto result = barcodes(/*k=*/3, fbd);

  // H^d(RP^6; F_2) = F_2 for d = 0, ..., 6.
  BOOST_REQUIRE_EQUAL(static_cast<int>(result.ordinary.size()), 7);
  for (int d = 0; d <= 6; ++d) BOOST_CHECK_EQUAL(count_bars(result.ordinary[d]).first, 1);

  BOOST_REQUIRE_EQUAL(static_cast<int>(result.steenrod.size()), 7);
  for (int d = 0; d <= 5; ++d) BOOST_CHECK(result.steenrod[d].empty());
  BOOST_CHECK_EQUAL(count_bars(result.steenrod[6]).first, 1);
  BOOST_CHECK_EQUAL(count_bars(result.steenrod[6]).second, 0);
}

// The same formula on RP^4, for every k: Sq^1 x = x^2, Sq^1 x^3 = x^4 and
// Sq^2 x^2 = x^4 are the only non-zero values.
BOOST_AUTO_TEST_CASE(rp4_steenrod_squares) {
  const auto fbd = make_projective_space_filtration(4);
  const std::vector<std::vector<int>> expected = {
      /*k=1*/ {0, 0, 1, 0, 1}, /*k=2*/ {0, 0, 0, 0, 1}, /*k=3*/ {0, 0, 0, 0, 0}, /*k=4*/ {0, 0, 0, 0, 0}};
  for (int k = 1; k <= 4; ++k) {
    const auto result = barcodes(k, fbd);
    BOOST_REQUIRE_EQUAL(static_cast<int>(result.steenrod.size()), 5);
    for (int d = 0; d <= 4; ++d) {
      BOOST_CHECK_EQUAL(count_bars(result.steenrod[d]).first, expected[k - 1][d]);
      BOOST_CHECK_EQUAL(count_bars(result.steenrod[d]).second, 0);
    }
  }
}

// A k above the top dimension gives an empty Steenrod barcode with one entry
// per dimension of the complex, however large k is, and leaves the ordinary
// barcode as it is.
BOOST_AUTO_TEST_CASE(k_above_top_dimension) {
  const auto fbd = make_filtration_from_top(rp2_top);
  const auto reference = barcodes(/*k=*/1, fbd);
  for (int k : {3, 4, 1000000000}) {
    const auto result = barcodes(k, fbd);
    BOOST_CHECK(result.ordinary == reference.ordinary);
    BOOST_REQUIRE_EQUAL(static_cast<int>(result.steenrod.size()), 3);
    for (const Barcode& bars : result.steenrod) BOOST_CHECK(bars.empty());
  }

  std::vector<double> values;
  for (const auto& slot : fbd) values.resize(values.size() + slot.idxs.size());
  for (std::size_t i = 0; i < values.size(); ++i) values[i] = static_cast<double>(i);
  const auto in_values = barcode_values(/*k=*/1000000000, fbd, values);
  BOOST_REQUIRE_EQUAL(static_cast<int>(in_values.steenrod.finite.size()), 3);
  BOOST_REQUIRE_EQUAL(static_cast<int>(in_values.steenrod.infinite.size()), 3);
  for (int d = 0; d < 3; ++d) {
    BOOST_CHECK(in_values.steenrod.finite[d].empty());
    BOOST_CHECK(in_values.steenrod.infinite[d].empty());
  }
}

// The functions of Steenrod_barcode_values.h reject a negative k in every
// build type (barcodes() itself only checks it in debug mode).
BOOST_AUTO_TEST_CASE(negative_k_through_values_header) {
  const auto fbd = make_filtration_from_top(rp2_top);
  std::vector<double> values;
  for (const auto& slot : fbd) values.resize(values.size() + slot.idxs.size(), 0.);
  BOOST_CHECK_THROW(barcode_values(/*k=*/-1, fbd, values), std::invalid_argument);
  BOOST_CHECK_THROW(barcode_values_absolute(/*k=*/-1, fbd, values), std::invalid_argument);
  BOOST_CHECK_THROW(barcodes_capped(/*k=*/-1, fbd, values, /*n_jobs=*/1, /*max_dim=*/-1), std::invalid_argument);
}

// Filtration values that put several consecutive simplices at the same value,
// so that zero-length bars exist and are discarded.
static std::vector<double> make_coarse_values(const Filtration_by_dim& fbd) {
  std::size_t n = 0;
  for (const auto& slot : fbd) n += slot.idxs.size();
  std::vector<double> values(n);
  for (std::size_t i = 0; i < n; ++i) values[i] = static_cast<double>(i / 3);
  return values;
}

// One Steenrod_persistence object, asked for several k, must return what
// independent calls of barcodes() return: the reduction it keeps is not
// altered by a call. Checked without and with filtration values, on the whole
// filtration and with the reduction capped, and after a move of the object.
BOOST_AUTO_TEST_CASE(class_matches_wrapper_and_is_reusable) {
  const std::vector<Filtration_by_dim> filtrations = {
      make_filtration_from_top(rp2_top), make_cone_filtration(rp2_top, 7), make_filtration_from_top(cp2_top),
      make_cone_filtration(cp2_top, 10)};
  int n_bars = 0;
  for (const Filtration_by_dim& fbd : filtrations) {
    const std::vector<double> values = make_coarse_values(fbd);
    for (int maxdim : {-1, 2}) {
      Steenrod_persistence by_index(fbd, maxdim);
      Steenrod_persistence by_value(fbd, values, maxdim);
      // Twice over the range of k, the second time in reverse order.
      for (int k : {0, 1, 2, 3, 7, 3, 2, 1, 0}) {
        const auto ref_index = barcodes(k, fbd, nullptr, /*n_jobs=*/-1, maxdim);
        BOOST_CHECK(by_index.ordinary_barcode() == ref_index.ordinary);
        BOOST_CHECK(by_index.steenrod_barcode(k) == ref_index.steenrod);
        BOOST_CHECK_EQUAL(by_index.num_dimensions(), static_cast<int>(ref_index.ordinary.size()));

        const auto ref_value = barcodes(k, fbd, &values, /*n_jobs=*/1, maxdim);
        BOOST_CHECK(by_value.ordinary_barcode() == ref_value.ordinary);
        BOOST_CHECK(by_value.steenrod_barcode(k, /*n_jobs=*/1) == ref_value.steenrod);

        if (k > 0) {
          for (const Barcode& bars : ref_index.steenrod) n_bars += static_cast<int>(bars.size());
        }
      }

      Steenrod_persistence moved(std::move(by_value));
      const auto ref = barcodes(/*k=*/2, fbd, &values, /*n_jobs=*/-1, maxdim);
      BOOST_CHECK(moved.steenrod_barcode(2) == ref.steenrod);
      BOOST_CHECK(std::move(moved).ordinary_barcode() == ref.ordinary);
    }
  }
  // The comparison is not between empty barcodes.
  BOOST_CHECK_GT(n_bars, 0);
}

// Two Steenrod squares of RP^6 from one reduction, against
// Sq^k x^j = binomial(j, k) x^(j+k): Sq^2 is non-zero on x^2 and x^3 only
// (binomial(2, 2) = 1, binomial(3, 2) = 3, binomial(4, 2) = 6), and Sq^3 on
// x^3 only.
BOOST_AUTO_TEST_CASE(class_two_squares_from_one_reduction) {
  const Steenrod_persistence persistence(make_projective_space_filtration(6));
  BOOST_REQUIRE_EQUAL(persistence.num_dimensions(), 7);

  const std::vector<int> expected_sq2 = {0, 0, 0, 0, 1, 1, 0};
  const std::vector<int> expected_sq3 = {0, 0, 0, 0, 0, 0, 1};
  const BarcodeByDim sq2 = persistence.steenrod_barcode(2);
  const BarcodeByDim sq3 = persistence.steenrod_barcode(3);
  BOOST_REQUIRE_EQUAL(static_cast<int>(sq2.size()), 7);
  BOOST_REQUIRE_EQUAL(static_cast<int>(sq3.size()), 7);
  for (int d = 0; d <= 6; ++d) {
    BOOST_CHECK_EQUAL(count_bars(sq2[d]).first, expected_sq2[d]);
    BOOST_CHECK_EQUAL(count_bars(sq2[d]).second, 0);
    BOOST_CHECK_EQUAL(count_bars(sq3[d]).first, expected_sq3[d]);
    BOOST_CHECK_EQUAL(count_bars(sq3[d]).second, 0);
  }
  // Asking again gives the same bars.
  BOOST_CHECK(persistence.steenrod_barcode(2) == sq2);
}

// An empty filtration gives empty barcodes for every k.
BOOST_AUTO_TEST_CASE(class_empty_filtration) {
  const Steenrod_persistence persistence(Filtration_by_dim{});
  BOOST_CHECK_EQUAL(persistence.num_dimensions(), 0);
  BOOST_CHECK(persistence.ordinary_barcode().empty());
  BOOST_CHECK(persistence.steenrod_barcode(0).empty());
  BOOST_CHECK(persistence.steenrod_barcode(2).empty());
}
