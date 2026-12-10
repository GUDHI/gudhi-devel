/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef STEENROD_BARCODE_H_
#define STEENROD_BARCODE_H_

#include <cstddef>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gudhi/Debug_utils.h>
#include <gudhi/Steenrod_types.h>
#include <gudhi/Steenrod_reduction.h>
#include <gudhi/Steenrod_cocycles.h>
#include <gudhi/Steenrod_sq.h>
#include <gudhi/Steenrod_barcode_impl.h>
#include <gudhi/Steenrod_persistence.h>

namespace Gudhi {

namespace steenrod_persistence {

/** \brief Ordinary persistence barcode + Sq^k Steenrod barcode over GF(2).
 * \ingroup steenrod_persistence
 */
struct Barcodes_result {
  BarcodeByDim ordinary;   /**< Ordinary persistence barcode, per degree. */
  BarcodeByDim steenrod;   /**< Sq^k Steenrod barcode,        per degree. */

  /** \brief Print bars-per-dimension summary for both barcodes. */
  friend std::ostream& operator<<(std::ostream& os, const Barcodes_result& r) {
    os << "ordinary barcode:\n";
    for (std::size_t d = 0; d < r.ordinary.size(); ++d) {
      os << "  dim " << d << " : " << r.ordinary[d].size() << " bar(s)\n";
    }
    os << "steenrod barcode:\n";
    for (std::size_t d = 0; d < r.steenrod.size(); ++d) {
      os << "  dim " << d << " : " << r.steenrod[d].size() << " bar(s)\n";
    }
    return os;
  }
};

/** \brief Run the full pipeline and return both barcodes.
 *
 * \ingroup steenrod_persistence
 *
 * Shorthand for constructing a \ref Steenrod_persistence and calling
 * \ref Steenrod_persistence::steenrod_barcode once. Use the class directly
 * to compute several Sq^k of one filtration with a single reduction.
 *
 * Coefficients are in GF(2): Steenrod squares exist only over \f$\mathbb{F}_2\f$.
 *
 * @param[in] k                  Steenrod squaring operation Sq^k (non-negative).
 * @param[in] fbd                Filtration grouped by dimension.
 * @param[in] filtration_values  Optional filtration values. When provided,
 *                               zero-length bars (birth and death at the
 *                               same value) are discarded from both barcodes.
 * @param[in] n_jobs             Maximum TBB worker threads for the
 *                               parallelised stages.  ``-1`` (default) uses
 *                               the global TBB scheduler default.  Honoured
 *                               via ``tbb::task_arena`` only when the build
 *                               has ``GUDHI_USE_TBB`` defined.
 * @param[in] maxdim             Highest dimension processed by the
 *                               reduction.  Simplices of dimension above
 *                               ``maxdim`` are never read (``fbd`` is not
 *                               copied or modified) and the returned
 *                               barcodes have ``maxdim + 1`` entries.
 *                               ``-1`` (default), or any value past the top
 *                               dimension, processes the whole filtration.
 *                               When ``maxdim`` is below the top dimension,
 *                               the bars at degrees ``0..maxdim - 1`` are
 *                               identical to those of a full computation,
 *                               but degree ``maxdim`` itself is not
 *                               reliable: the simplices that would kill
 *                               its classes were not processed, so
 *                               essential bars are over-reported there.
 *                               To get exact bars through degree ``M``,
 *                               pass ``maxdim = M + 1`` and discard the
 *                               last entry of each barcode; this is what
 *                               the Python binding does for ``max_dim``.
 * @return ``Barcodes_result`` with the ordinary and Steenrod barcodes.
 */
inline Barcodes_result barcodes(int k,
                                const Filtration_by_dim& fbd,
                                const std::vector<double>* filtration_values = nullptr,
                                int n_jobs = -1,
                                int maxdim = -1) {
  // Debug-mode guard against negative k.  Python users already get a clean
  // ValueError from the nanobind interface in any build mode; this guard is
  // the gudhi house-style way to flag direct C++ misuse in Debug builds.
  GUDHI_CHECK(k >= 0, std::invalid_argument("Sq^k exponent k must be non-negative"));

  // The object works on ``fbd`` and ``filtration_values`` in place (no copy);
  // both outlive it.
  Steenrod_persistence persistence(Steenrod_persistence::Borrowed{}, fbd, filtration_values, maxdim);
  auto steenrod = persistence.steenrod_barcode(k, n_jobs);
  return Barcodes_result{std::move(persistence).ordinary_barcode(), std::move(steenrod)};
}

}  // namespace steenrod_persistence

}  // namespace Gudhi

#endif  // STEENROD_BARCODE_H_
