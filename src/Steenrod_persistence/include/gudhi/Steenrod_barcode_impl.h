/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef STEENROD_BARCODE_IMPL_H_
#define STEENROD_BARCODE_IMPL_H_

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <utility>
#include <vector>

#if defined(_MSC_VER)
#include <intrin.h>
#endif

#ifdef GUDHI_USE_TBB
#include <tbb/parallel_for.h>
#endif

#include <gudhi/Steenrod_types.h>
#include <gudhi/Steenrod_utils.h>
#include <gudhi/Steenrod_reduction.h>
#include <gudhi/Steenrod_cocycles.h>
#include <gudhi/Steenrod_sq.h>

namespace Gudhi {

namespace steenrod_persistence {

/** \brief Count trailing zero bits of a non-zero 64-bit word.
 * \ingroup steenrod_persistence
 */
inline int count_trailing_zeros(std::uint64_t w) {
#if defined(_MSC_VER)
  unsigned long idx;
  _BitScanForward64(&idx, w);
  return static_cast<int>(idx);
#else
  return __builtin_ctzll(w);
#endif
}

/** \brief Dense GF(2) column over the dim-simplices.
 * \ingroup steenrod_persistence
 *
 * Used for the Steenrod columns during the augmented reduction in
 * \ref steenrod_barcode_single_dim. Steenrod columns are long (thousands of
 * entries on dense complexes) and are added to many times, whereas the R
 * columns they are reduced against are short. Storing the Steenrod columns as
 * bitsets makes one reduction step cost ``O(|R column|)`` bit flips plus a
 * word scan for the new pivot, instead of a full merge of the long column.
 *
 * The pivot (lowest set bit) is cached. Every addition in the reduction
 * clears the current pivot, so the pivot only ever increases and the scan for
 * the new one resumes from the previous position.
 */
class Dense_column {
 public:
  /** \brief Build from a sorted sparse column with row indices in ``[0, n_rows)``. */
  Dense_column(const Column& sparse, int n_rows)
      : words_((n_rows + 63) / 64, 0), lowest_(sparse.empty() ? Index{-1} : sparse.front()) {
    for (Index x : sparse) flip(x);
  }

  /** \brief ``true`` if the column is zero. */
  bool empty() const { return lowest_ < 0; }

  /** \brief Lowest set bit, or ``-1`` for a zero column. */
  Index lowest() const { return lowest_; }

  /** \brief Add a sparse column whose pivot equals this column's pivot. */
  void add(const Column& sparse) {
    for (Index x : sparse) flip(x);
    rescan(lowest_);
  }

  /** \brief Add a dense column whose pivot equals this column's pivot. */
  void add(const Dense_column& other) {
    // Both columns are zero below the shared pivot, so start at its word.
    for (std::size_t w = static_cast<std::size_t>(lowest_) >> 6; w < words_.size(); ++w) {
      words_[w] ^= other.words_[w];
    }
    rescan(lowest_);
  }

 private:
  void flip(Index x) { words_[x >> 6] ^= (std::uint64_t{1} << (x & 63)); }

  // Set ``lowest_`` to the first set bit at position >= ``from``.
  void rescan(Index from) {
    std::size_t w = static_cast<std::size_t>(from) >> 6;
    if (w < words_.size()) {
      const std::uint64_t masked = words_[w] & (~std::uint64_t{0} << (from & 63));
      if (masked != 0) {
        lowest_ = static_cast<Index>((w << 6) + count_trailing_zeros(masked));
        return;
      }
      ++w;
    }
    for (; w < words_.size(); ++w) {
      if (words_[w] != 0) {
        lowest_ = static_cast<Index>((w << 6) + count_trailing_zeros(words_[w]));
        return;
      }
    }
    lowest_ = -1;
  }

  std::vector<std::uint64_t> words_;
  Index lowest_;
};

/** \brief Memory (in bytes) that \ref steenrod_barcode_single_dim may spend
 * on dense Steenrod columns before falling back to the sparse routine.
 * \ingroup steenrod_persistence
 */
inline constexpr std::size_t default_dense_budget_bytes = std::size_t{1} << 30;

/** \brief Sparse-column reference implementation of \ref steenrod_barcode_single_dim.
 * \ingroup steenrod_persistence
 *
 * Same algorithm and same result as \ref steenrod_barcode_single_dim, with
 * every column stored as a sorted ``std::vector``. Used as the fallback when
 * the dense representation would exceed its memory budget, and as the oracle
 * in the unit tests. The Steenrod columns are reduced in place; the R columns
 * are only read.
 */
inline Barcode steenrod_barcode_single_dim_sparse(Matrix& steenrod_matrix_dim,
                                                  int n_idxs_dim,
                                                  const std::vector<Index>& idxs_prev_dim,
                                                  const Matrix& reduced_prev_dim,
                                                  const std::vector<Index>& births_dim_minus_k) {
  const int n_cols_red = static_cast<int>(reduced_prev_dim.size());
  const int n_cols_st = static_cast<int>(steenrod_matrix_dim.size());
  const int n_births = static_cast<int>(births_dim_minus_k.size());

  // Logical "augmented" view = [reduced_prev_dim | steenrod_matrix_dim], with
  // no copy: column ``i`` lives in ``reduced_prev_dim`` for i < n_cols_red and
  // in ``steenrod_matrix_dim`` for i >= n_cols_red.  Only the Steenrod
  // columns are ever modified.
  auto col = [&](int i) -> const Column& {
    return i < n_cols_red ? reduced_prev_dim[i] : steenrod_matrix_dim[i - n_cols_red];
  };
  auto st_col = [&](int i) -> Column& { return steenrod_matrix_dim[i - n_cols_red]; };

  std::vector<int> pivots_lookup(n_idxs_dim, -1);
  std::vector<bool> alive(n_cols_st, true);
  Barcode result;

  if (n_births != 0 && n_cols_red != 0) {
    // Find the first index ii in [0, n_births) where ``births_dim_minus_k[ii]
    // <= idxs_prev_dim.back()``, or n_births - 1 if no such index exists.
    // ``births_dim_minus_k`` is decreasing, so we use
    // ``std::lower_bound`` with ``std::greater<Index>{}`` (O(log n)) --
    // this includes equality, matching the original loop's
    // ``max_prev >= births_dim_minus_k[ii]`` break condition.
    int n_cols_st_curr = 0;
    {
      auto it = std::lower_bound(births_dim_minus_k.begin(), births_dim_minus_k.end(),
                                 idxs_prev_dim.back(), std::greater<Index>{});
      n_cols_st_curr = (it == births_dim_minus_k.end())
                           ? n_births - 1
                           : static_cast<int>(std::distance(births_dim_minus_k.begin(), it));
    }

    for (int i = n_cols_red - 1; i >= 0; --i) {
      const Index idx = idxs_prev_dim[i];

      // Unlock Steenrod columns whose birth lies between idxs_prev_dim[i-1]
      // (exclusive) and idx (inclusive).
      if (n_cols_st_curr < n_cols_st) {
        const Index next_birth = births_dim_minus_k[n_cols_st_curr];
        if (idx >= next_birth) {
          if (i > 0) {
            const Index next_idx = idxs_prev_dim[i - 1];
            for (int jj = n_cols_st_curr; jj < n_cols_st && next_idx < births_dim_minus_k[jj]; ++jj) {
              ++n_cols_st_curr;
            }
          } else {
            n_cols_st_curr = n_cols_st;
          }
        }
      }

      // Register the R-column pivot of this (dim-1)-simplex permanently.
      if (!col(i).empty()) {
        pivots_lookup[col(i).front()] = i;
      }

      // Reduce each unlocked Steenrod column against the permanent pivots.
      std::vector<Index> st_pivots_claimed;
      for (int ii = n_cols_red; ii < n_cols_red + n_cols_st_curr; ++ii) {
        Index highest_one = col(ii).empty() ? -1 : col(ii).front();
        int pc = (highest_one >= 0) ? pivots_lookup[highest_one] : -1;

        while (highest_one >= 0 && pc >= 0) {
          symm_diff_inplace(st_col(ii), col(pc));
          highest_one = col(ii).empty() ? -1 : col(ii).front();
          pc = (highest_one >= 0) ? pivots_lookup[highest_one] : -1;
        }

        if (highest_one >= 0) {
          // Column did not reduce to zero: claim pivot temporarily.
          pivots_lookup[highest_one] = ii;
          st_pivots_claimed.push_back(highest_one);
        } else {
          // Column reduced to zero: the class is killed here.
          const int st_idx = ii - n_cols_red;
          if (alive[st_idx]) {
            alive[st_idx] = false;
            const Index birth = births_dim_minus_k[st_idx];
            if (idx < birth) result.push_back({idx, birth});
          }
        }
      }

      // Reset pivots claimed temporarily by Steenrod columns.
      for (Index p : st_pivots_claimed) pivots_lookup[p] = -1;
    }
  }

  // Surviving alive Steenrod classes yield essential bars.
  for (int i = 0; i < n_cols_st; ++i) {
    if (alive[i]) result.push_back({Index{-1}, births_dim_minus_k[i]});
  }

  return result;
}

/** \brief Compute the Sq^k barcode for one cohomological degree.
 * \ingroup steenrod_persistence
 *
 * Augmented column reduction. The augmented matrix is the concatenation of
 * ``reduced_prev_dim`` and ``steenrod_matrix_dim``. Process (dim-1)-simplices
 * in reverse filtration order, registering their R-column pivots permanently.
 * After each (dim-1)-simplex, reduce any newly unlocked Steenrod column (those
 * with birth <= the current absolute index) against the permanent pivots.
 * A column that reduces to zero records a finite bar; surviving columns yield
 * essential bars.
 *
 * The Steenrod columns are held as \ref Dense_column bitsets and the R
 * columns stay sparse, so a reduction step costs ``O(|R column|)`` rather
 * than ``O(|Steenrod column|)``. The bitsets take
 * ``n_steenrod_columns * n_idxs_dim / 8`` bytes; when that exceeds
 * ``dense_budget_bytes`` the computation falls back to
 * \ref steenrod_barcode_single_dim_sparse, which returns the same bars.
 *
 * @param[in,out] steenrod_matrix_dim   Steenrod columns in dimension ``dim``.
 *                                      May be mutated in place (sparse
 *                                      fallback); not read after the call
 *                                      returns.
 * @param[in] n_idxs_dim            Number of dim-simplices.
 * @param[in] idxs_prev_dim         Absolute indices of (dim-1)-simplices, sorted.
 * @param[in] reduced_prev_dim      R-matrix columns from dimension ``dim-1``.
 * @param[in] births_dim_minus_k    Birth indices of (dim-k)-classes, decreasing.
 * @param[in] dense_budget_bytes    Memory cap for the dense Steenrod columns.
 * @return Barcode of finite + essential bars. ``death == -1`` marks essentials.
 */
inline Barcode steenrod_barcode_single_dim(Matrix& steenrod_matrix_dim,
                                           int n_idxs_dim,
                                           const std::vector<Index>& idxs_prev_dim,
                                           const Matrix& reduced_prev_dim,
                                           const std::vector<Index>& births_dim_minus_k,
                                           std::size_t dense_budget_bytes = default_dense_budget_bytes) {
  const int n_cols_red = static_cast<int>(reduced_prev_dim.size());
  const int n_cols_st = static_cast<int>(steenrod_matrix_dim.size());
  const int n_births = static_cast<int>(births_dim_minus_k.size());

  const std::size_t dense_bytes =
      static_cast<std::size_t>(n_cols_st) * static_cast<std::size_t>((n_idxs_dim + 63) / 64) * sizeof(std::uint64_t);
  if (dense_bytes > dense_budget_bytes) {
    return steenrod_barcode_single_dim_sparse(steenrod_matrix_dim, n_idxs_dim, idxs_prev_dim, reduced_prev_dim,
                                              births_dim_minus_k);
  }

  std::vector<Dense_column> st_cols;
  st_cols.reserve(n_cols_st);
  for (const Column& c : steenrod_matrix_dim) st_cols.emplace_back(c, n_idxs_dim);

  // ``pivots_lookup[row]`` is the column of the logical augmented matrix
  // [reduced_prev_dim | st_cols] whose pivot is ``row``: an R column for
  // values < n_cols_red, a Steenrod column (offset by n_cols_red) otherwise.
  std::vector<int> pivots_lookup(n_idxs_dim, -1);
  std::vector<bool> alive(n_cols_st, true);
  Barcode result;

  if (n_births != 0 && n_cols_red != 0) {
    // Find the first index ii in [0, n_births) where ``births_dim_minus_k[ii]
    // <= idxs_prev_dim.back()``, or n_births - 1 if no such index exists.
    // ``births_dim_minus_k`` is decreasing, so we use
    // ``std::lower_bound`` with ``std::greater<Index>{}`` (O(log n)) --
    // this includes equality, matching the original loop's
    // ``max_prev >= births_dim_minus_k[ii]`` break condition.
    int n_cols_st_curr = 0;
    {
      auto it = std::lower_bound(births_dim_minus_k.begin(), births_dim_minus_k.end(),
                                 idxs_prev_dim.back(), std::greater<Index>{});
      n_cols_st_curr = (it == births_dim_minus_k.end())
                           ? n_births - 1
                           : static_cast<int>(std::distance(births_dim_minus_k.begin(), it));
    }

    std::vector<Index> st_pivots_claimed;
    for (int i = n_cols_red - 1; i >= 0; --i) {
      const Index idx = idxs_prev_dim[i];

      // Unlock Steenrod columns whose birth lies between idxs_prev_dim[i-1]
      // (exclusive) and idx (inclusive).
      if (n_cols_st_curr < n_cols_st) {
        const Index next_birth = births_dim_minus_k[n_cols_st_curr];
        if (idx >= next_birth) {
          if (i > 0) {
            const Index next_idx = idxs_prev_dim[i - 1];
            for (int jj = n_cols_st_curr; jj < n_cols_st && next_idx < births_dim_minus_k[jj]; ++jj) {
              ++n_cols_st_curr;
            }
          } else {
            n_cols_st_curr = n_cols_st;
          }
        }
      }

      // Register the R-column pivot of this (dim-1)-simplex permanently.
      if (!reduced_prev_dim[i].empty()) {
        pivots_lookup[reduced_prev_dim[i].front()] = i;
      }

      // Reduce each unlocked Steenrod column against the permanent pivots.
      st_pivots_claimed.clear();
      for (int ii = 0; ii < n_cols_st_curr; ++ii) {
        Dense_column& c = st_cols[ii];
        int pc = c.empty() ? -1 : pivots_lookup[c.lowest()];

        while (pc >= 0) {
          if (pc < n_cols_red) {
            c.add(reduced_prev_dim[pc]);
          } else {
            c.add(st_cols[pc - n_cols_red]);
          }
          pc = c.empty() ? -1 : pivots_lookup[c.lowest()];
        }

        if (!c.empty()) {
          // Column did not reduce to zero: claim pivot temporarily.
          pivots_lookup[c.lowest()] = n_cols_red + ii;
          st_pivots_claimed.push_back(c.lowest());
        } else if (alive[ii]) {
          // Column reduced to zero: the class is killed here.
          alive[ii] = false;
          const Index birth = births_dim_minus_k[ii];
          if (idx < birth) result.push_back({idx, birth});
        }
      }

      // Reset pivots claimed temporarily by Steenrod columns.
      for (Index p : st_pivots_claimed) pivots_lookup[p] = -1;
    }
  }

  // Surviving alive Steenrod classes yield essential bars.
  for (int i = 0; i < n_cols_st; ++i) {
    if (alive[i]) result.push_back({Index{-1}, births_dim_minus_k[i]});
  }

  return result;
}

/** \brief Compute the Sq^k persistence barcode from the Steenrod matrix.
 * \ingroup steenrod_persistence
 *
 * Each per-dimension slot is independent: the outer loop is parallelised
 * with TBB when ``GUDHI_USE_TBB`` is defined, and runs serially otherwise.
 *
 * @param[in] k                  Steenrod square exponent.
 * @param[in,out] steenrod_matrix Output of \ref compute_steenrod_matrix for
 *                               the same ``k`` and the same reduction. May
 *                               be mutated in place; not to be read
 *                               afterwards.
 * @param[in] rt                 Output of \ref compute_reduced_triangular.
 * @param[in] br                 Output of \ref compute_barcode_and_coho_reps.
 * @param[in] filtration_values  Optional filtration values; when provided,
 *                               zero-length finite bars are discarded.
 * @param[in] n_jobs             Reserved; currently ignored.  The
 *                               parallelism is controlled by the TBB
 *                               task_arena set up at the top-level
 *                               ``barcodes()`` entry.
 * @return ``BarcodeByDim`` with one entry per dimension of the complex;
 *         entries ``0..k-1`` are empty, and so is every entry when ``k``
 *         exceeds the top dimension.
 */
inline BarcodeByDim compute_steenrod_barcode(int k,
                                             Steenrod_matrix& steenrod_matrix,
                                             const Reduced_triangular& rt,
                                             const Barcode_result& br,
                                             const std::vector<double>* filtration_values = nullptr,
                                             [[maybe_unused]] int n_jobs = -1) {
  const int n_st_dims = static_cast<int>(steenrod_matrix.size());
  BarcodeByDim sb(n_st_dims);

  // Concurrency control happens at the top-level ``barcodes()`` entry via
  // ``tbb::task_arena`` (when TBB is enabled); ``n_jobs`` is ignored here.
  // Writes to ``sb[dim]`` are slot-disjoint between iterations, so the
  // outer loop is safe to parallelise.
#ifdef GUDHI_USE_TBB
  tbb::parallel_for(k, n_st_dims, [&](int dim) {
#else
  for (int dim = k; dim < n_st_dims; ++dim) {
#endif
    const Barcode& barcode_src = br.barcode[dim - k];
    std::vector<Index> births;
    births.reserve(barcode_src.size());
    for (const Bar& bar : barcode_src) births.push_back(bar[1]);

    // ``steenrod_matrix`` has one entry per dimension of ``rt`` (see
    // compute_steenrod_matrix), so ``rt.idxs[dim - 1]`` and ``rt.idxs[dim]``
    // exist for every ``dim`` of this loop.
    Barcode sbd;
    if (!births.empty()) {
      sbd = steenrod_barcode_single_dim(steenrod_matrix[dim],
                                        static_cast<int>(rt.idxs[dim].size()),
                                        rt.idxs[dim - 1],
                                        rt.reduced[dim - 1],
                                        births);
    }

    if (filtration_values != nullptr) {
      Barcode filtered;
      filtered.reserve(sbd.size());
      for (const Bar& bar : sbd) {
        if (bar[0] == -1) {
          filtered.push_back(bar);
        } else if ((*filtration_values)[bar[0]] != (*filtration_values)[bar[1]]) {
          filtered.push_back(bar);
        }
      }
      sbd = std::move(filtered);
    }

    sb[dim] = std::move(sbd);
#ifdef GUDHI_USE_TBB
  });
#else
  }
#endif

  return sb;
}

}  // namespace steenrod_persistence

}  // namespace Gudhi

#endif  // STEENROD_BARCODE_IMPL_H_
