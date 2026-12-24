/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber, David Loiseaux
 *
 *    Copyright (C) 2025 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

/**
 * @file vineyard_base.h
 * @author Hannah Schreiber, David Loiseaux
 * @brief Contains the implementation of the @ref Gudhi::vineyard::Vineyard_base class, as well as the
 * @ref Gudhi::vineyard::Default_vineyard_options struct.
 */

#ifndef GUDHI_VINEYARD_BASE_H_
#define GUDHI_VINEYARD_BASE_H_

#include <numeric>
#include <type_traits>
#include <vector>

#include <boost/range/adaptor/transformed.hpp>

#include <gudhi/Debug_utils.h>
#include <gudhi/Matrix.h>
#include <gudhi/persistence_matrix_options.h>

namespace Gudhi {
namespace vineyard {

/**
 * @private
 *
 * @ingroup vineyard
 *
 * @brief Options for the internal matrix of @ref Vineyard_base. Follows the
 * @ref Gudhi::persistence_matrix::PersistenceMatrixOptions concept.
 *
 * @tparam D Dimension type.
 * @tparam I Index type.
 * @tparam is_RU Boundary representation type: if true, the matrix is the RU decomposition, if false, the matrix
 * is non trivial chain complex base. The results are the same, but the efficiency can vary.
 * @tparam column_type Column type of the matrix.
 */
template <typename D, typename I, bool is_RU, Gudhi::persistence_matrix::Column_types column_type>
struct Vineyard_matrix_options : Gudhi::persistence_matrix::Default_options<column_type, true> {
  using Dimension = D;
  using Index = I;

  static const bool is_of_boundary_type = is_RU;
  // TODO: I choose position before giving the possibility to do a "swap by swap" vineyard as it looked easier
  // but now that the user can say "I want to swap this position", it could be better to let him say
  // "I want to swap this cell" so that he does not have to think about the internal order. Then using
  // "Gudhi::persistence_matrix::Column_indexation_types::IDENTIFIER" is probably the better option (just note that
  // everything needs to be readapted then...)
  static const Gudhi::persistence_matrix::Column_indexation_types column_indexation_type =
      Gudhi::persistence_matrix::Column_indexation_types::POSITION;
  static const bool has_column_pairings = true;
  static const bool has_vine_update = true;
  static const bool can_retrieve_representative_cycles = true;
};

/**
 * @ingroup vineyard
 *
 * @brief Default options for @ref Vineyard_base. Follows the @ref Gudhi::vineyard::VineyardOptions concept.
 */
struct Default_vineyard_options {
  using Index = std::uint32_t; /**< Index type. */
  using Dimension = int;       /**< Dimension value type. */

  static constexpr bool is_RU = false;  // TODO: benchmark both
  /**
   * @brief Column type use by the internal matrix.
   */
  static const Gudhi::persistence_matrix::Column_types column_type =
      Gudhi::persistence_matrix::Column_types::NAIVE_VECTOR;  // TODO: benchmark
};

/**
 * @class Vineyard_base vineyard_base.h gudhi/vineyard_base.h
 * @brief Class updating the barcode from the given filtration using vine swaps. Can also update the representative
 * cycles of the current barcode.
 *
 * @ingroup vineyard
 *
 * @tparam VineyardOptions Structure following the @ref VineyardOptions concept. Default value:
 * @ref Default_vineyard_options.
 */
template <class VineyardOptions = Default_vineyard_options>
class Vineyard_base {
 public:
  using Options = VineyardOptions;
  using Index = typename Options::Index;                            /**< Complex index type. */
  using Dimension = typename Options::Dimension;                    /**< Dimension type. */
  using Permutation = std::vector<Index>;                           /**< Filtration permutation map. */

 private:
  using Matrix_options = Vineyard_matrix_options<Dimension, Index, Options::is_RU, Options::column_type>;
  using Matrix = Gudhi::persistence_matrix::Matrix<Matrix_options>; /**< Matrix type. */

 public:
  using Bar = typename Matrix::Bar;                                 /**< Bar type. */
  using Cycle = typename Matrix::Cycle;                             /**< Cycle type. */

  /**
   * @brief `None` value for the dimension.
   */
  static constexpr Dimension nullDimension = Matrix::template get_null_value<Dimension>();

  /**
   * @brief Default constructor.
   */
  Vineyard_base() = default;

  /**
   * @brief Constructor initializing the first barcode.
   *
   * @tparam BoundaryRange Range of ranges of integers. Has to implement a `size` method and an `operator[]` with
   * a another nested `operator[]`.
   * @tparam DimensionRange Range of integers. Has to implement a `operator[]` method.
   * @tparam FiltrationRange Range of arithmetic values or at least of values with an `operator<`. Has to implement a
   * `operator[]` and a size() method.
   * @param boundaryMatrix Boundary container of the filtered complex. The container does not need to be ordered, but
   * the boundaries have to be represented by the indices of their faces in the container.
   * @param dimensions Dimension container of cells in the complex. A value at index \f$ i \f$ has to correspond to the
   * dimension of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * @param filtrationValues Filtration value container of cells in the complex. A value at index \f$ i \f$ has to
   * correspond to the filtration value of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * Note that the filtration is assumed to be a 1-parameter filtration.
   */
  template <class BoundaryRange, class DimensionRange, class FiltrationRange,
            class = std::enable_if_t<Gudhi::persistence_matrix::RangeTraits<FiltrationRange>::has_size> >
  Vineyard_base(const BoundaryRange& boundaryMatrix, const DimensionRange& dimensions,
                const FiltrationRange& filtrationValues)
      : matrix_(boundaryMatrix.size()), order_(boundaryMatrix.size()) {
    // All static_assert in this class are quite useless as Matrix_options is fixed and has those enabled
    // I keep them just here for now in case Matrix_options becomes a template argument instead later
    static_assert(Matrix_options::has_vine_update, "Underlying matrix has to support vine swaps.");
    static_assert(Matrix_options::has_column_pairings, "Underlying matrix has to store barcode.");
    static_assert(
        Matrix_options::column_indexation_type == Gudhi::persistence_matrix::Column_indexation_types::POSITION ||
            (Matrix_options::is_of_boundary_type &&
             Matrix_options::column_indexation_type == Gudhi::persistence_matrix::Column_indexation_types::CONTAINER),
        "Matrix has a non supported index scheme.");

    GUDHI_CHECK(boundaryMatrix.size() == filtrationValues.size(),
                std::invalid_argument("Boundary and filtration value range sizes are not matching."));

    if constexpr (!Matrix_options::is_of_boundary_type) {
      idToPos_.emplace();
      idToPos_->resize(order_.size());
    }

    _initialize(boundaryMatrix, dimensions,
                [&filtrationValues](Index i, Index j) { return filtrationValues[i] < filtrationValues[j]; });
  }

  /**
   * @brief Constructor initializing the first barcode.
   * 
   * @tparam BoundaryRange Range of ranges of integers. Has to implement a `size` method and an `operator[]` with
   * a another nested `operator[]`.
   * @tparam DimensionRange Range of integers. Has to implement a `operator[]` method.
   * @tparam F Method taking to integer values and returning a boolean.
   * @param boundaryMatrix Boundary container of the filtered complex. The container does not need to be ordered, but
   * the boundaries have to be represented by the indices of their faces in the container.
   * @param dimensions Dimension container of cells in the complex. A value at index \f$ i \f$ has to correspond to the
   * dimension of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * @param is_before_in_filtration Method taking two indices \f$ i \f$ and \f$ j \f$, returning `true` if and only if
   * the cell at index \f$ i \f$ in the boundary matrix should appear in the filtration strictly before the cell
   * at index \f$ j \f$. Note that the stored filtration will first be sorted by dimension, so there is no particular
   * need to distinguish two cells with same filtration value: the order induced by this parameter has to be total
   * for filtration values, but not for the cells them-selves.
   */
  template <class BoundaryRange, class DimensionRange, class F,
            class = std::enable_if_t<!Gudhi::persistence_matrix::RangeTraits<F>::has_size> >
  Vineyard_base(const BoundaryRange& boundaryMatrix, const DimensionRange& dimensions, F&& is_before_in_filtration)
      : matrix_(boundaryMatrix.size()), order_(boundaryMatrix.size()) {
    // All static_assert in this class are quite useless as Matrix_options is fixed and has those enabled
    // I keep them just here for now in case Matrix_options becomes a template argument instead later
    static_assert(Matrix_options::has_vine_update, "Underlying matrix has to support vine swaps.");
    static_assert(Matrix_options::has_column_pairings, "Underlying matrix has to store barcode.");
    static_assert(
        Matrix_options::column_indexation_type == Gudhi::persistence_matrix::Column_indexation_types::POSITION ||
            (Matrix_options::is_of_boundary_type &&
             Matrix_options::column_indexation_type == Gudhi::persistence_matrix::Column_indexation_types::CONTAINER),
        "Matrix has a non supported index scheme.");

    if constexpr (!Matrix_options::is_of_boundary_type) {
      idToPos_.emplace();
      idToPos_->resize(order_.size());
    }

    _initialize(boundaryMatrix, dimensions, std::forward<F>(is_before_in_filtration));
  }

  /**
   * @brief Initializes the first barcode by recomputing it from scratch.
   *
   * @tparam BoundaryRange Range of ranges of integers. Has to implement a `size` method and an `operator[]` with
   * a another nested `operator[]`.
   * @tparam DimensionRange Range of integers. Has to implement a `operator[]` method.
   * @tparam FiltrationRange Range of arithmetic values or at least of values with an `operator<`. Has to implement a
   * `operator[]` method.
   * @param boundaryMatrix Boundary container of the filtered complex. The container does not need to be ordered, but
   * the boundaries have to be represented by the indices of their faces in the container.
   * @param dimensions Dimension container of cells in the complex. A value at index \f$ i \f$ has to correspond to the
   * dimension of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * @param filtrationValues Filtration value container of cells in the complex. A value at index \f$ i \f$ has to
   * correspond to the filtration value of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * Note that the filtration is assumed to be a 1-parameter filtration.
   */
  template <class BoundaryRange, class DimensionRange, class FiltrationRange,
            class = std::enable_if_t<Gudhi::persistence_matrix::RangeTraits<FiltrationRange>::has_size> >
  void initialize(const BoundaryRange& boundaryMatrix, const DimensionRange& dimensions,
                  const FiltrationRange& filtrationValues) {
    GUDHI_CHECK(boundaryMatrix.size() == filtrationValues.size(),
                std::invalid_argument("Boundary and filtration value range sizes are not matching."));

    matrix_ = Matrix(boundaryMatrix.size());
    order_.resize(boundaryMatrix.size());
    if constexpr (!Matrix_options::is_of_boundary_type) {
      if (!idToPos_) idToPos_.emplace();
      idToPos_->resize(order_.size());
    }

    _initialize(boundaryMatrix, dimensions,
                [&filtrationValues](Index i, Index j) { return filtrationValues[i] < filtrationValues[j]; });
  }

  /**
   * @brief Initializes the first barcode by recomputing it from scratch.
   * 
   * @tparam BoundaryRange Range of ranges of integers. Has to implement a `size` method and an `operator[]` with
   * a another nested `operator[]`.
   * @tparam DimensionRange Range of integers. Has to implement a `operator[]` method.
   * @tparam F Method taking to integer values and returning a boolean.
   * @param boundaryMatrix Boundary container of the filtered complex. The container does not need to be ordered, but
   * the boundaries have to be represented by the indices of their faces in the container.
   * @param dimensions Dimension container of cells in the complex. A value at index \f$ i \f$ has to correspond to the
   * dimension of the cell represented by the boundary at index \f$ i \f$ in `boundaryMatrix`.
   * @param is_before_in_filtration Method taking two indices \f$ i \f$ and \f$ j \f$, returning `true` if and only if
   * the cell at index \f$ i \f$ in the boundary matrix should appear in the filtration strictly before the cell
   * at index \f$ j \f$. Note that the stored filtration will first be sorted by dimension, so there is no particular
   * need to distinguish two cells with same filtration value: the order induced by this parameter has to be total
   * for filtration values, but not for the cells them-selves.
   */
  template <class BoundaryRange, class DimensionRange, class F,
            class = std::enable_if_t<!Gudhi::persistence_matrix::RangeTraits<F>::has_size> >
  void initialize(const BoundaryRange& boundaryMatrix, const DimensionRange& dimensions, F&& is_before_in_filtration) {
    matrix_ = Matrix(boundaryMatrix.size());
    order_.resize(boundaryMatrix.size());
    if constexpr (!Matrix_options::is_of_boundary_type) {
      if (!idToPos_) idToPos_.emplace();
      idToPos_->resize(order_.size());
    }

    _initialize(boundaryMatrix, dimensions, std::forward<F>(is_before_in_filtration));
  }

  /**
   * @brief Updates the stored barcode with the new given filtration values. The underlying complex is assumed to be
   * the same as at initialization.
   *
   * The update is done with vine swaps, which not only will be more performant than recomputing from scratch
   * (if the new filtration is close enough to the previous one, i.e. there are not too many swaps), but
   * also allow to match the old and new barcode: the order is preserved, i.e., the "logical" bar at index \f$ i \f$ in
   * the old barcode is still at index \f$ i \f$ in the new one, just updated. That is, all bars at index \f$ i \f$
   * are from the same vine. TODO: explain the matching more mathematically?
   *
   * @pre The first barcode has to have been initialized (either with the initializing constructor or
   * with one of the two @ref initialize "").
   *
   * @tparam FiltrationRange Range of arithmetic values or at least of values with an `operator<`. Has to implement a
   * `operator[]` method.
   * @param filtrationValues New filtration value container. As at initialization, a value at index \f$ i \f$ has to
   * correspond to the filtration value of the cell represented by the boundary at index \f$ i \f$ in the initializing
   * argument `boundaryMatrix`. Note that the filtration is assumed to be a 1-parameter filtration.
   */
  template <class FiltrationRange, class = std::enable_if_t<!std::is_integral_v<FiltrationRange> > >
  void update(const FiltrationRange& filtrationValues) {
    GUDHI_CHECK(filtrationValues.size() == order_.size(),
                std::invalid_argument("Filtration value container size is not matching."));

    for (Index i = 1; i < order_.size(); i++) {
      int curr = i;
      // speed up because ordered by dim, to avoid unnecessary swaps
      while (curr > 0 && matrix_.get_column_dimension(curr) == matrix_.get_column_dimension(curr - 1) &&
             filtrationValues[order_[curr]] < filtrationValues[order_[curr - 1]]) {
        update(curr - 1);
        --curr;
      }
    }
  }

  /**
   * @brief Updates the barcode by swapping the \f$ i^{th} \f$ cell in the current filtration ordered by dimension with
   * the \f$ (i+1)^{th} \f$ cell. Assumes that the new order is still a valid filtration order, otherwise the behaviour
   * is undefined.
   *
   * @pre The first barcode has to have been initialized (either with the initializing constructor or
   * with one of the two @ref initialize "").
   * 
   * @param i Position of the cell to swap with the cell at position `i + 1`.
   */
  template <typename I, class = std::enable_if_t<std::is_integral_v<I> > >
  void update(I i) {
    GUDHI_CHECK(i < static_cast<I>(order_.size() - 1),
                std::invalid_argument("The given index cannot be the last index of the filtration."));
    if constexpr (!Matrix_options::is_of_boundary_type) {
      auto id1 = matrix_.get_pivot(i);
      auto id2 = matrix_.get_pivot(i + 1);
      std::swap((*idToPos_)[id1], (*idToPos_)[id2]);
    }
    matrix_.vine_swap(i);
    std::swap(order_[i], order_[i + 1]);
  }

  /**
   * @brief Returns true if and only if the first barcode was initialized (either with the initializing constructor or
   * with @ref initialize "")
   */
  [[nodiscard]] bool is_initialized() const { return !order_.empty(); }

  /**
   * @brief Returns the permutation map representing the current filtration order. That is `get_current_order()[i]`
   * will return the index in the initializing complex of the \f$ i^{th} \f$ cell in the discretized filtration. Just
   * note that the cells are first ordered by dimension and then by filtration value for technical reasons (this does
   * not impact the barcode), so what is meant by "discretized filtration" does correspond to the latter order, not
   * the "real" filtration order.
   */
  const Permutation& get_current_order() const { return order_; }

  /**
   * @brief Returns the current barcode in the form of a read only random access range with it's usual methods.
   * Each element in the range is a @ref Bar, so more precisely a @ref Gudhi::persistence_matrix::Persistence_interval
   * with template parameters < @ref Dimension, @ref Index >.
   */
  auto get_current_barcode() {
    const auto& barcode = matrix_.get_current_barcode();
    return boost::adaptors::transform(barcode, [&](const Bar& bar) -> Bar {
      return Bar(order_[bar.birth], bar.death == Bar::inf ? bar.death : order_[bar.death], bar.dim);
    });
  }

  /**
   * @brief Returns the representative cycles of the current barcode in the form of a read only random access range
   * with it's usual methods. A cycle is represented by the indices in the initializing complex of the cells composing
   * it. Note that no particular order for the cycles is guaranteed.
   * If only few particular cycles are needed, or the correspondence between bar and cycle, it is recommended to use
   * @ref get_current_representative_cycle instead.
   *
   * @param update If true, updates the underlying cycles before returning them. Which means it has to be true at least
   * the first time this method is called after the barcode changed.
   * @param dim If given (with a positive integer), only returns the cycles of this dimension. By default, returns all
   * cycles in all dimension.
   */
  std::vector<Cycle> get_all_current_representative_cycles(bool update = true, Dimension dim = nullDimension) {
    static_assert(Matrix_options::can_retrieve_representative_cycles,
                  "Underlying matrix has to support representative cycles.");

    if (update) matrix_.update_all_representative_cycles(dim);
    const auto& cycles = matrix_.get_all_representative_cycles();
    std::vector<Cycle> out;
    if (dim == nullDimension) out.reserve(cycles.size());
    // if update is false, there could be more than the right cycles in `cycles`
    for (const auto& c : cycles) {
      // c should never be empty
      if (dim == nullDimension || matrix_.get_column_dimension(c[0]) == dim) {
        out.emplace_back();
        out.back().reserve(c.size());
        std::transform(c.begin(), c.end(), std::back_inserter(out.back()), [&](Index i) {
          if constexpr (Matrix_options::is_of_boundary_type) {
            // works for RU because id == pos, but does not work for chain with vine
            // we need a id to pos map in that case
            return order_[i];
          } else {
            return order_[(*idToPos_)[i]];
          }
        });
      }
    }
    return out;
  }

  /**
   * @brief Returns the representative cycle of the given bar in the form of a read only random access range
   * with it's usual methods. A cycle is represented by the indices in the initializing complex of the cells composing
   * it.
   *
   * @param barcodeIndex Index in the barcode returned by @ref get_current_barcode of the bar.
   * @param update If true, updates the underlying cycle before returning them. Which means it has to be true at least
   * the first time this method is called after the barcode changed. Contrary to
   * @ref get_all_current_representative_cycles, it only updates the desired cycle and not all of them, which can be
   * a significant time gain if not all cycles are needed.
   */
  auto get_current_representative_cycle(Index barcodeIndex, bool update = true) {
    static_assert(Matrix_options::can_retrieve_representative_cycles,
                  "Underlying matrix has to support representative cycles.");

    const auto& bar = matrix_.get_current_barcode()[barcodeIndex];
    if (update) matrix_.update_representative_cycle(bar);
    const auto& cycle = matrix_.get_representative_cycle(bar);
    return boost::adaptors::transform(cycle, [&](const Index& i) -> Index {
      if constexpr (Matrix_options::is_of_boundary_type) {
        // works for RU because id == pos, but does not work for chain with vine
        // we need a id to pos map in that case
        return order_[i];
      } else {
        return order_[(*idToPos_)[i]];
      }
    });
  }

  // debug purposes mainly
  /**
   * @brief Outstream operator.
   */
  friend std::ostream& operator<<(std::ostream& stream, Vineyard_base& vyd) {
    stream << "Matrix:\n";
    stream << "[\n";
    for (auto i = 0U; i < vyd.matrix_.get_number_of_columns(); i++) {
      stream << "[";
      for (const auto& v : vyd.matrix_.get_column(i)) stream << v << ", ";
      stream << "]\n";
    }
    stream << "]\n";
    stream << "Permutation:\n";
    for (auto v : vyd.order_) {
      stream << v << " ";
    }
    stream << "\n";
    if constexpr (!Matrix_options::is_of_boundary_type) {
      stream << "ID to position map:\n";
      if (vyd.idToPos_) {
        for (auto v : *vyd.idToPos_) {
          stream << v << " ";
        }
      }
      stream << "\n";
    }
    return stream;
  }

 private:
  Matrix matrix_;                      /**< Underlying matrix for persistence and cycle computation. */
  Permutation order_;                  /**< Filtration order. */
  std::optional<Permutation> idToPos_; /**< ID to filtration position map. */

  template <class BoundaryRange, class DimensionRange, class F>
  void _initialize(const BoundaryRange& boundaryMatrix, const DimensionRange& dimensions, F&& is_before_in_filtration) {
    GUDHI_CHECK(boundaryMatrix.size() == dimensions.size(),
                std::invalid_argument("Boundary and dimension range sizes are not matching."));

    std::iota(order_.begin(), order_.end(), 0);
    std::sort(order_.begin(), order_.end(), [&](Index i, Index j) {
      if (dimensions[i] < dimensions[j]) return true;
      if (dimensions[i] > dimensions[j]) return false;
      return std::forward<F>(is_before_in_filtration)(i, j);
    });

    // simplex IDs need to be increasing in order, so the original ones cannot be used
    Permutation orderInv(boundaryMatrix.size());
    Permutation translatedBoundary;
    Index id = 0;
    for (auto i : order_) {
      orderInv[i] = id;  // order is assumed to be a valid filtration
      translatedBoundary.resize(boundaryMatrix[i].size());
      for (Index j = 0; j < boundaryMatrix[i].size(); ++j) {
        translatedBoundary[j] = orderInv[boundaryMatrix[i][j]];
      }
      std::sort(translatedBoundary.begin(), translatedBoundary.end());
      matrix_.insert_boundary(id, translatedBoundary, dimensions[i]);
      if constexpr (!Matrix_options::is_of_boundary_type) {
        (*idToPos_)[id] = id;  // before any vine swaps, id == pos
      }
      ++id;  // IDs corresponds to the indices in order_
    }
  }
};

}  // namespace vineyard
}  // namespace Gudhi

#endif  // GUDHI_VINEYARD_BASE_H_
