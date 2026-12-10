/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef STEENROD_BARCODE_VALUES_H_
#define STEENROD_BARCODE_VALUES_H_

#include <algorithm>
#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <gudhi/Steenrod_types.h>
#include <gudhi/Steenrod_reduction.h>
#include <gudhi/Steenrod_barcode.h>

namespace Gudhi {
namespace steenrod_persistence {

/** \brief A barcode expressed in filtration values, split into finite and
 * essential bars, per dimension.
 * \ingroup steenrod_persistence
 *
 * In the relative-cohomology convention (the default):
 *   - ``finite[d]`` holds the pairs ``(a_p, a_{q+1})`` with
 *     ``a_p < a_{q+1}``, encoding the interval ``[a_p, a_{q+1})`` of
 *     \cite lupo2022persistencesteenrod, Section 2.4;
 *   - ``infinite[d]`` holds the single finite endpoint ``a`` of each
 *     essential bar, whose interval is ``[-inf, a)``.
 *
 * The C++ core keeps the index names of the original ``steenroder`` code,
 * which calls the lower endpoint ``death_idx`` and the upper ``birth_idx``.
 */
struct Barcode_values {
  std::vector<std::vector<std::array<double, 2>>> finite;   /**< Finite bars, per dimension. */
  std::vector<std::vector<double>> infinite;                /**< Essential bars, per dimension. */
};

/** \brief Ordinary and Sq^k Steenrod barcodes in filtration values.
 * \ingroup steenrod_persistence
 */
struct Barcode_values_result {
  Barcode_values ordinary;             /**< Ordinary persistence barcode. */
  Barcode_values steenrod;             /**< Sq^k Steenrod barcode. */
  /** \brief Degrees violating the duality condition.
   *
   * Filled by \ref barcode_values_absolute only; always empty in the
   * output of \ref barcode_values.
   */
  std::vector<int> problematic_dims;
};

/** \brief Convert index bars into filtration values, split into finite and
 * essential bars.
 * \ingroup steenrod_persistence
 *
 * @param[in] bars_by_dim        Bars ``{death_idx, birth_idx}`` per dimension.
 * @param[in] filtration_values  Filtration value of every simplex, indexed
 *                               by absolute filtration position.
 * @return The same bars in the relative-cohomology convention.
 */
inline Barcode_values to_values(const BarcodeByDim& bars_by_dim, const std::vector<double>& filtration_values) {
  Barcode_values out;
  const std::size_t n_dims = bars_by_dim.size();
  out.finite.resize(n_dims);
  out.infinite.resize(n_dims);
  for (std::size_t d = 0; d < n_dims; ++d) {
    out.finite[d].reserve(bars_by_dim[d].size());
    for (const auto& bar : bars_by_dim[d]) {
      const auto death_idx = bar[0];
      const auto birth_idx = bar[1];
      if (death_idx < 0) {
        // Essential bar: half-open interval [-inf, a_{q+1}) in relative
        // cohomology.  Expose only the upper endpoint a_{q+1}.
        out.infinite[d].push_back(filtration_values[birth_idx]);
      } else {
        // Finite bar: emitted as (lower, upper), encoding the
        // relative-cohomology interval [a_p, a_{q+1}); the reduction
        // guarantees filtration_values[death_idx] < filtration_values[birth_idx].
        out.finite[d].push_back({filtration_values[death_idx], filtration_values[birth_idx]});
      }
    }
  }
  return out;
}

/** \brief Drop every dimension above ``max_dim`` (no shift).
 * \ingroup steenrod_persistence
 *
 * Never pads: dimensions that the complex does not have stay absent.
 *
 * @param[in,out] values   Barcode in the relative convention.
 * @param[in]     max_dim  Largest dimension to keep; must be non-negative.
 */
inline void truncate(Barcode_values& values, int max_dim) {
  const std::size_t keep = std::min<std::size_t>(static_cast<std::size_t>(max_dim) + 1, values.finite.size());
  values.finite.resize(keep);
  values.infinite.resize(keep);
}

/** \brief Apply the relative-to-absolute dimension shift and truncate to
 * absolute dimensions ``[0, eff_max]``.
 * \ingroup steenrod_persistence
 *
 * A finite bar at relative dimension ``d`` represents an absolute class in
 * degree ``d - 1``, so finite bars shift down one dimension; essential bars
 * represent absolute classes in the same degree and stay where they are:
 *   - ``finite_abs[D]   = finite_rel[D + 1]`` for ``D`` in ``[0, eff_max]``;
 *   - ``infinite_abs[D] = infinite_rel[D]``   for ``D`` in ``[0, eff_max]``.
 *
 * The stored numerical values do not change.
 *
 * @param[in] rel      Barcode in the relative convention.
 * @param[in] eff_max  Largest absolute dimension to return; at most the
 *                     number of dimensions of ``rel`` minus one.
 */
inline Barcode_values to_absolute(Barcode_values&& rel, int eff_max) {
  const int n_dims = static_cast<int>(rel.infinite.size());
  Barcode_values abs;
  const int out_size = eff_max + 1;
  abs.finite.resize(out_size);
  abs.infinite.resize(out_size);
  for (int D = 0; D < out_size; ++D) {
    abs.infinite[D] = std::move(rel.infinite[D]);
    if (D + 1 < n_dims) {
      abs.finite[D] = std::move(rel.finite[D + 1]);
    }
  }
  return abs;
}

/** \brief Run the pipeline with the reduction capped for ``max_dim``.
 * \ingroup steenrod_persistence
 *
 * The reduction is capped at ``max_dim + 1``: the ``(max_dim + 1)``-simplices
 * are needed to kill classes in degree ``max_dim``, but higher dimensions can
 * be skipped.  The output is identical to a full reduction truncated to
 * ``max_dim``.  Throws ``std::invalid_argument`` when ``k`` is negative, in
 * every build type.
 */
inline Barcodes_result barcodes_capped(int k,
                                       const Filtration_by_dim& fbd,
                                       const std::vector<double>& filtration_values,
                                       int n_jobs,
                                       int max_dim) {
  if (k < 0) throw std::invalid_argument("Sq^k exponent k must be non-negative");
  const int reduction_cap = (max_dim < 0) ? -1 : max_dim + 1;
  return barcodes(k, fbd, &filtration_values, n_jobs, reduction_cap);
}

/** \brief Ordinary and Sq^k Steenrod barcodes in filtration values, in the
 * relative-cohomology convention.
 * \ingroup steenrod_persistence
 *
 * Zero-length bars (both endpoints at the same filtration value) are
 * discarded.
 *
 * @param[in] k                  Steenrod squaring operation Sq^k.
 * @param[in] fbd                Filtration grouped by dimension.
 * @param[in] filtration_values  Filtration value of every simplex, indexed
 *                               by absolute filtration position.
 * @param[in] n_jobs             Maximum number of TBB worker threads; ``-1``
 *                               uses the global default.  Honoured only when
 *                               ``GUDHI_USE_TBB`` is defined.
 * @param[in] max_dim            Largest dimension to return.  A negative
 *                               value keeps every dimension of the complex.
 * @exception std::invalid_argument If ``k`` is negative (in every build type).
 */
inline Barcode_values_result barcode_values(int k,
                                            const Filtration_by_dim& fbd,
                                            const std::vector<double>& filtration_values,
                                            int n_jobs = -1,
                                            int max_dim = -1) {
  const auto result = barcodes_capped(k, fbd, filtration_values, n_jobs, max_dim);

  Barcode_values_result out;
  out.ordinary = to_values(result.ordinary, filtration_values);
  out.steenrod = to_values(result.steenrod, filtration_values);

  // The reduction was capped at ``max_dim + 1``, so dimension ``max_dim + 1``
  // may carry over-reported essentials: its R-column was never built.  Drop
  // everything above ``max_dim``; the bars that remain are identical to
  // those of a full reduction.
  if (max_dim >= 0) {
    truncate(out.ordinary, max_dim);
    truncate(out.steenrod, max_dim);
  }
  return out;
}

/** \brief Ordinary and Sq^k Steenrod barcodes in filtration values, in the
 * absolute-cohomology convention.
 * \ingroup steenrod_persistence
 *
 * The conversion from the relative output is purely structural (see
 * \ref to_absolute).  It is well-defined only when the relative ordinary
 * barcode has no essential bars at degrees ``[1, max_dim]`` (the duality
 * condition; see \cite lupo2022persistencesteenrod, Section 3.3).
 * ``problematic_dims`` lists the degrees that violate the condition.
 * Degree 0 is excluded: essential bars in degree 0 (connected components)
 * cannot affect any absolute Sq^k bar with ``k >= 1``.
 *
 * @param[in] k                  Steenrod squaring operation Sq^k.
 * @param[in] fbd                Filtration grouped by dimension.
 * @param[in] filtration_values  Filtration value of every simplex, indexed
 *                               by absolute filtration position.
 * @param[in] n_jobs             Maximum number of TBB worker threads; ``-1``
 *                               uses the global default.  Honoured only when
 *                               ``GUDHI_USE_TBB`` is defined.
 * @param[in] max_dim            Largest absolute dimension to return.
 *                               Negative or out-of-range values keep every
 *                               dimension of the complex.
 * @exception std::invalid_argument If ``k`` is negative (in every build type).
 */
inline Barcode_values_result barcode_values_absolute(int k,
                                                     const Filtration_by_dim& fbd,
                                                     const std::vector<double>& filtration_values,
                                                     int n_jobs = -1,
                                                     int max_dim = -1) {
  const auto result = barcodes_capped(k, fbd, filtration_values, n_jobs, max_dim);

  auto ordinary = to_values(result.ordinary, filtration_values);
  auto steenrod = to_values(result.steenrod, filtration_values);

  const int n_dims = static_cast<int>(ordinary.infinite.size());
  const int eff_max = (max_dim < 0 || max_dim >= n_dims) ? n_dims - 1 : max_dim;

  Barcode_values_result out;
  // Duality-condition check: any essential ordinary bar at relative
  // dimension d in [1, eff_max] is a violation.
  for (int d = 1; d <= eff_max; ++d) {
    if (!ordinary.infinite[d].empty()) out.problematic_dims.push_back(d);
  }

  out.ordinary = to_absolute(std::move(ordinary), eff_max);
  out.steenrod = to_absolute(std::move(steenrod), eff_max);
  return out;
}

}  // namespace steenrod_persistence
}  // namespace Gudhi

#endif  // STEENROD_BARCODE_VALUES_H_
