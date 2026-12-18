/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Anibal M. Medina-Mardones
 *
 *    Copyright (C) 2026 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#ifndef INCLUDE_STEENROD_BARCODE_INTERFACE_H_
#define INCLUDE_STEENROD_BARCODE_INTERFACE_H_

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>

#include <gudhi/Steenrod_barcode_values.h>

#include <python_interfaces/numpy_utils.h>

namespace Gudhi {

/** \brief Python-interface wrapper that exposes Steenrod persistence barcodes
 *         to the nanobind SimplexTree bindings.
 *
 * Usage mirrors ``Persistent_cohomology_interface``:
 *   1. Construct with a pointer to a ``Simplex_tree_interface`` and the Sq^k exponent.
 *   2. Call ``_compute()``; receive a nanobind tuple
 *      ``(ordinary, steenrod)`` where each element is itself a 2-tuple
 *      ``(finites_per_dim, infinites_per_dim)``:
 *
 *        * ``finites_per_dim``  — ``list`` of numpy arrays of shape ``(n_bars, 2)``,
 *          rows are ``(birth, death)`` with ``birth < death`` (GUDHI
 *          labelling: slot 0 lower, slot 1 upper endpoint), encoding the
 *          relative-cohomology bar ``[a_p, a_{q+1})`` of
 *          Lupo, Medina-Mardones, Tauzin (2022) §2.4.
 *        * ``infinites_per_dim`` — ``list`` of numpy arrays of shape ``(n_bars,)``,
 *          the single finite endpoint ``a`` of each essential bar, whose
 *          relative-cohomology interval is ``[-inf, a)``.
 *
 * The C++ core keeps the index names of the original ``steenroder`` code,
 * which calls the lower endpoint ``death_idx`` and the upper ``birth_idx``.
 *
 * Coefficients are GF(2); no field parameter is exposed.
 */
template <class Simplex_tree_t>
class Steenrod_barcode_interface {
 public:
  using Filtration_value = typename Simplex_tree_t::Filtration_value;

  Steenrod_barcode_interface(Simplex_tree_t* stptr, int k) : stptr_(stptr), k_(k) {
    if (k < 0) throw std::invalid_argument("Sq^k exponent k must be non-negative");
  }

  /** Returns ``(ordinary, steenrod)`` in the (finite, infinite) per-dim
   * format in the **relative-cohomology convention**.
   *
   * @param[in] n_jobs  Maximum number of TBB worker threads for the
   *                    parallelised stages.  ``-1`` (default) uses the
   *                    global TBB scheduler default.  Honoured only when
   *                    the build has ``GUDHI_USE_TBB`` defined.
   */
  nanobind::tuple compute(int n_jobs = -1, int max_dim = -1) {
    std::vector<double> filt_values;
    const auto fbd = build_filtration(filt_values);
    auto result = steenrod_persistence::barcode_values(k_, fbd, filt_values, n_jobs, max_dim);

    nanobind::gil_scoped_acquire acquire;
    return nanobind::make_tuple(wrap_values(std::move(result.ordinary)),
                                wrap_values(std::move(result.steenrod)));
  }

  /** Returns ``(ordinary, steenrod, problematic_dims)`` in the
   * **absolute-cohomology convention**.
   *
   * Conversion from the relative output is purely structural: a finite bar
   * at relative dim ``d`` represents an absolute class in degree ``d - 1``,
   * so finite bars shift down one dimension; essential bars represent
   * absolute classes in the same degree and stay where they are.  The
   * stored numerical values do not change.
   *
   * The conversion is well-defined only when the relative ordinary barcode
   * has no essential bars at degrees ``[1, max_dim]`` (the duality
   * condition; see LMT 2022 §3.3).  ``problematic_dims`` lists the
   * degrees that violate the condition; the Python wrapper turns it into
   * a ``UserWarning``.
   *
   * @param[in] n_jobs   Maximum TBB worker threads (honoured only when
   *                     ``GUDHI_USE_TBB`` is defined; ``-1`` uses the
   *                     global default).
   * @param[in] max_dim  Largest absolute dimension to return.  Negative or
   *                     out-of-range values keep every dimension of the
   *                     complex.  Higher-dimensional simplices remain in
   *                     the reduction so classes at ``H^max_dim`` can be
   *                     killed correctly; only the returned arrays are
   *                     truncated.
   */
  nanobind::tuple compute_absolute(int n_jobs = -1, int max_dim = -1) {
    std::vector<double> filt_values;
    const auto fbd = build_filtration(filt_values);
    auto result = steenrod_persistence::barcode_values_absolute(k_, fbd, filt_values, n_jobs, max_dim);

    nanobind::gil_scoped_acquire acquire;
    nanobind::list problematic_list;
    for (int d : result.problematic_dims) problematic_list.append(d);
    return nanobind::make_tuple(wrap_values(std::move(result.ordinary)),
                                wrap_values(std::move(result.steenrod)),
                                std::move(problematic_list));
  }

 private:
  /** Walk the simplex tree and build a ``Filtration_by_dim`` together with
   * the filtration value of every simplex.  Pure GIL-free work: this
   * function does not touch any Python state.
   */
  steenrod_persistence::Filtration_by_dim build_filtration(std::vector<double>& filt_values) {
    using steenrod_persistence::Index;
    using steenrod_persistence::Filtration_by_dim;
    using steenrod_persistence::Simplex;

    Filtration_by_dim fbd;
    Index abs_idx = 0;
    for (auto sh : stptr_->filtration_simplex_range()) {
      const int dim = static_cast<int>(stptr_->dimension(sh));
      while (static_cast<int>(fbd.size()) <= dim) fbd.emplace_back();

      Simplex verts;
      for (auto v : stptr_->simplex_vertex_range(sh)) verts.push_back(static_cast<Index>(v));
      // The simplex tree lists the vertices in strictly decreasing order;
      // the Steenrod headers need them ascending.
      std::reverse(verts.begin(), verts.end());

      fbd[dim].idxs.push_back(abs_idx);
      fbd[dim].tups.push_back(std::move(verts));
      filt_values.push_back(static_cast<double>(stptr_->filtration(sh)));
      ++abs_idx;
    }
    return fbd;
  }

  /** Wrap each per-dim buffer as a zero-copy numpy array via
   * ``_wrap_as_numpy_array``.  Must be called with the GIL held.
   */
  static nanobind::tuple wrap_values(steenrod_persistence::Barcode_values&& s) {
    nanobind::list finite_per_dim;
    nanobind::list infinite_per_dim;
    for (std::size_t d = 0; d < s.finite.size(); ++d) {
      // Capture sizes before std::move so the shape argument cannot be
      // sequenced after the move.
      const auto inf_size = s.infinite[d].size();
      finite_per_dim.append(_wrap_as_numpy_array(std::move(s.finite[d])));
      infinite_per_dim.append(_wrap_as_numpy_array(std::move(s.infinite[d]), inf_size));
    }
    return nanobind::make_tuple(finite_per_dim, infinite_per_dim);
  }

  Simplex_tree_t* stptr_;
  int k_;
};

}  // namespace Gudhi

#endif  // INCLUDE_STEENROD_BARCODE_INTERFACE_H_
