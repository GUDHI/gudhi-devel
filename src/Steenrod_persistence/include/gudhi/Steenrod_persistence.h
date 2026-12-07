/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef STEENROD_PERSISTENCE_H_
#define STEENROD_PERSISTENCE_H_

#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef GUDHI_USE_TBB
#include <tbb/task_arena.h>
#endif

#include <gudhi/Debug_utils.h>
#include <gudhi/Steenrod_types.h>
#include <gudhi/Steenrod_reduction.h>
#include <gudhi/Steenrod_cocycles.h>
#include <gudhi/Steenrod_sq.h>
#include <gudhi/Steenrod_barcode_impl.h>

namespace Gudhi {

namespace steenrod_persistence {

struct Barcodes_result;

/** \brief Persistent relative cohomology of a filtered simplicial complex
 * over GF(2), ready to compute Sq^k Steenrod barcodes.
 * \ingroup steenrod_persistence
 *
 * The constructor reduces the coboundary matrix (\f$R = DV\f$, with the
 * clearing optimisation) and extracts the ordinary barcode together with a
 * cocycle representative of every bar. This is the part of the computation
 * that does not depend on ``k``; it is done once. \ref steenrod_barcode then
 * computes the Sq^k barcode for any ``k`` from that state, so several
 * Steenrod squares of one filtration share a single reduction.
 *
 * The free function \ref barcodes is a shorthand for one construction
 * followed by one call of \ref steenrod_barcode.
 *
 * Bars are pairs ``{death_index, birth_index}`` of filtration positions (see
 * \ref Bar); ``death_index == -1`` marks an essential bar.
 *
 * An object can be moved but not copied.
 */
class Steenrod_persistence {
 public:
  /** \brief Reduce a filtration whose simplices are identified by their
   * position only.
   *
   * @param[in] filtration  Filtration grouped by dimension. The object keeps
   *                        it; pass an rvalue to avoid a copy.
   * @param[in] maxdim      Highest dimension processed by the reduction;
   *                        simplices of higher dimension are never read.
   *                        ``-1`` (default), or any value past the top
   *                        dimension, processes the whole filtration. See
   *                        \ref barcodes for the reliability of the last
   *                        degree when the reduction is capped.
   */
  explicit Steenrod_persistence(Filtration_by_dim filtration, int maxdim = -1)
      : input_(std::make_unique<Input>(Input{std::move(filtration), {}})),
        filtration_(&input_->filtration),
        filtration_values_(nullptr) {
    reduce(maxdim);
  }

  /** \brief Reduce a filtration with filtration values.
   *
   * Bars whose two endpoints have the same filtration value are discarded
   * from the ordinary barcode and from every Steenrod barcode.
   *
   * @param[in] filtration         Filtration grouped by dimension. The object
   *                               keeps it; pass an rvalue to avoid a copy.
   * @param[in] filtration_values  Filtration value of every simplex, indexed
   *                               by absolute filtration position.
   * @param[in] maxdim             As in the other constructor.
   */
  Steenrod_persistence(Filtration_by_dim filtration, std::vector<double> filtration_values, int maxdim = -1)
      : input_(std::make_unique<Input>(Input{std::move(filtration), std::move(filtration_values)})),
        filtration_(&input_->filtration),
        filtration_values_(&input_->filtration_values) {
    reduce(maxdim);
  }

  Steenrod_persistence(Steenrod_persistence&&) = default;
  Steenrod_persistence& operator=(Steenrod_persistence&&) = default;
  Steenrod_persistence(const Steenrod_persistence&) = delete;
  Steenrod_persistence& operator=(const Steenrod_persistence&) = delete;

  /** \brief Number of dimensions that were reduced: every barcode returned
   * by this object has that many entries. Zero for an empty filtration.
   */
  int num_dimensions() const { return static_cast<int>(reduction_.idxs.size()); }

  /** \brief Ordinary persistence barcode, per degree. */
  const BarcodeByDim& ordinary_barcode() const& { return ordinary_.barcode; }

  /** \brief Ordinary persistence barcode of an object that is going away:
   * moved out instead of copied.
   */
  BarcodeByDim ordinary_barcode() && { return std::move(ordinary_.barcode); }

  /** \brief Sq^k Steenrod barcode, per degree.
   *
   * Applies Sq^k to the cocycle representatives and reduces the resulting
   * columns against the stored decomposition, which is left untouched: the
   * method can be called any number of times, with any values of ``k``.
   * Sq^0 is the identity, so ``k = 0`` returns the ordinary barcode. Entries
   * ``0..k-1`` of the result are empty, and every entry is empty when ``k``
   * exceeds the top dimension.
   *
   * @param[in] k       Steenrod squaring operation Sq^k (non-negative).
   * @param[in] n_jobs  Maximum TBB worker threads for this call. ``-1``
   *                    (default) uses the global TBB scheduler default.
   *                    Honoured via ``tbb::task_arena`` only when the build
   *                    has ``GUDHI_USE_TBB`` defined.
   */
  BarcodeByDim steenrod_barcode(int k, int n_jobs = -1) const {
    // Debug-mode guard against negative k, the GUDHI way to flag direct C++
    // misuse; the Python interfaces check k themselves in every build mode.
    GUDHI_CHECK(k >= 0, std::invalid_argument("Sq^k exponent k must be non-negative"));

    // Sq^0 is the identity. This also keeps k = 0 away from the routines
    // below, which read dimension ``dim - 1`` for ``dim >= k``.
    if (k == 0 || num_dimensions() == 0) return ordinary_.barcode;

    // With TBB the two stages run inside a ``tbb::task_arena`` so that
    // ``n_jobs`` limits the concurrency of this call; their inner
    // ``tbb::parallel_for`` loops inherit the arena.
    // ``tbb::task_arena::automatic`` (= -1) means "use the global default".
    // Without TBB, ``n_jobs`` is ignored and the loops run serially.
    auto body = [&]() -> BarcodeByDim {
      auto steenrod_matrix = compute_steenrod_matrix(k, ordinary_.coho_reps, *filtration_, reduction_.spx2idx, n_jobs);
      return compute_steenrod_barcode(k, steenrod_matrix, reduction_, ordinary_, filtration_values_, n_jobs);
    };

#ifdef GUDHI_USE_TBB
    BarcodeByDim result;
    tbb::task_arena arena(n_jobs > 0 ? n_jobs : tbb::task_arena::automatic);
    arena.execute([&] { result = body(); });
    return result;
#else
    return body();
#endif
  }

 private:
  // The filtration and its values, when the object owns them. Held on the
  // heap so that the pointers below survive a move of the object.
  struct Input {
    Filtration_by_dim filtration;
    std::vector<double> filtration_values;
  };

  // For \ref barcodes only: works on the caller's filtration, without a
  // copy. The caller must keep both arguments alive as long as the object.
  struct Borrowed {};
  Steenrod_persistence(Borrowed, const Filtration_by_dim& filtration, const std::vector<double>* filtration_values,
                       int maxdim)
      : filtration_(&filtration), filtration_values_(filtration_values) {
    reduce(maxdim);
  }

  friend Barcodes_result barcodes(int, const Filtration_by_dim&, const std::vector<double>*, int, int);

  // R = DV, then the ordinary barcode and the cocycle representatives.
  void reduce(int maxdim) {
    // An empty filtration has no dimension 0 for the reduction to start
    // from; every barcode is then empty.
    if (filtration_->empty()) return;
    // compute_reduced_triangular clamps negative or out-of-range values of
    // ``maxdim`` to the top dimension.
    reduction_ = compute_reduced_triangular(*filtration_, maxdim);
    ordinary_ = compute_barcode_and_coho_reps(reduction_, filtration_values_);
  }

  std::unique_ptr<const Input> input_;             // null when the input is borrowed
  const Filtration_by_dim* filtration_;
  const std::vector<double>* filtration_values_;   // null when there are none
  Reduced_triangular reduction_;
  Barcode_result ordinary_;
};

}  // namespace steenrod_persistence

}  // namespace Gudhi

#endif  // STEENROD_PERSISTENCE_H_
