/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Hannah Schreiber
 *
 *    Copyright (C) 2025 Inria
 *
 *    Modification(s):
 *      - YYYY/MM Author: Description of the modification
 */

#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>

#include <gudhi/vineyard_builder.h>
#include <gudhi/vineyard_helper.h>
#include <python_interfaces/Simplex_tree_interface.h>
#include <python_interfaces/Cubical_complex_interface.h>
#include <python_interfaces/numpy_utils.h>

namespace nb = nanobind;

namespace Gudhi {
namespace vineyard {

class Vineyard_interface {
  template <typename T>
  struct Range {
    using value_type = T;
    using size_type = std::size_t;
    using const_reference = const value_type&;
    using const_pointer = value_type const*;
    using const_iterator = const_pointer;
    using iterator = const_iterator;
    using difference_type = std::ptrdiff_t;

    Range() {}

    Range(const nb::ndarray<const T, nb::ndim<1>>& range) : range_(range.view()) {}

    size_type size() const { return range_.shape(0); }

    const_reference operator[](size_type n) const { return range_(n); }

   private:
    using Data = decltype(std::declval<nb::ndarray<const T, nb::ndim<1>>>().view());

    Data range_;
  };

 public:
  using value_type = double;
  using Index = Default_vineyard_options::Index;
  using Dimension = Default_vineyard_options::Dimension;
  using VB = Vineyard_builder<value_type, Default_vineyard_options, true>;

  Vineyard_interface(bool storeRepCycles, Dimension repCyclesDim) : vineyard_(storeRepCycles, repCyclesDim) {}

  template <typename F, typename I>
  void initialize(nb::list boundaryMatrix, nb::ndarray<const I, nb::ndim<1>> dimensions,
                  nb::ndarray<const F, nb::ndim<1>> filtrationValues, int numberOfUpdates = 0,
                  bool storeLastPersDim = true) {
    if (boundaryMatrix.size() != dimensions.shape(0) || boundaryMatrix.size() != filtrationValues.shape(0))
      throw std::invalid_argument("Boundary, dimension and filtration value container should have the same size.");

    std::vector<Range<I>> boundaries(boundaryMatrix.size());
    // views are faster than the direct `nb::ndarray`s, but they get destructed together with the array,
    // so everything needs to be stored until initialization finishes. Normally, they should be no copies,
    // if boundaries are of the right type, so it should be negligible enough compared to all the rest
    std::vector<nb::ndarray<const I, nb::ndim<1>>> numpy_b(boundaryMatrix.size());

    for (std::size_t i = 0; i < boundaries.size(); ++i) {
      if (!nb::try_cast<nb::ndarray<const I, nb::ndim<1>>>(boundaryMatrix[i], numpy_b[i]))
        throw std::invalid_argument("The boundary container has to be a list/tuple of ArrayLike.");
      boundaries[i] = Range<I>(numpy_b[i]);
    }

    {
      nb::gil_scoped_release release;
      vineyard_.initialize(boundaries, Range<I>(dimensions), Range<F>(filtrationValues), numberOfUpdates,
                           storeLastPersDim);
      discrete_ = false;
    }
  }

  template <typename I>
  void initialize(nb::list boundaryMatrix, nb::ndarray<const I, nb::ndim<1>> dimensions,
                  nb::callable is_before_in_filtration, int numberOfUpdates = 0, bool storeLastPersDim = true) {
    if (boundaryMatrix.size() != dimensions.shape(0))
      throw std::invalid_argument("Boundary and dimension container should have the same size.");

    std::vector<Range<I>> boundaries(boundaryMatrix.size());
    // views are faster than the direct `nb::ndarray`s, but they get destructed together with the array,
    // so everything needs to be stored until initialization finishes. Normally, they should be no copies,
    // so it should be negligible enough compared to all the rest
    std::vector<nb::ndarray<const I, nb::ndim<1>>> numpy_b(boundaryMatrix.size());

    for (std::size_t i = 0; i < boundaries.size(); ++i) {
      if (!nb::try_cast<nb::ndarray<const I, nb::ndim<1>>>(boundaryMatrix[i], numpy_b[i]))
        throw std::invalid_argument("The boundary container has to be a list/tuple of ArrayLike.");
      boundaries[i] = Range<I>(numpy_b[i]);
    }

    auto comp = [is_before_in_filtration](int i, int j) -> bool {
      nb::gil_scoped_acquire acquire;
      // cannot use nb::cast<bool> as the result could be a np.bool_ or an int
      nb::object result = is_before_in_filtration(i, j);
      int truth = PyObject_IsTrue(result.ptr());
      // if something fails in PyObject_IsTrue, truth is set to -1 and
      // the error can be propagated with nb::python_error
      if (truth < 0) throw nb::python_error();
      return truth != 0;
    };

    {
      nb::gil_scoped_release release;
      vineyard_.initialize(boundaries, Range<I>(dimensions), comp, numberOfUpdates, storeLastPersDim);
      discrete_ = true;
    }
  }

  template <class FilteredComplex>
  void initialize_from_complex(FilteredComplex& complex, int numberOfUpdates = 0, bool storeLastPersDim = true) {
    {
      nb::gil_scoped_release release;
      std::vector<std::vector<std::uint32_t>> boundaries;
      std::vector<int> dimensions;
      std::vector<double> filtrationValues;

      Gudhi::vineyard::build_boundary_matrix_from_complex(complex, boundaries, dimensions, filtrationValues);
      vineyard_.initialize(boundaries, dimensions, filtrationValues, numberOfUpdates, storeLastPersDim);
      discrete_ = false;
    }
  }

  template <typename F>
  void update(nb::ndarray<const F, nb::ndim<1>> filtrationValues) {
    if (vineyard_.get_filtration_size() == 0)
      throw std::logic_error("The vineyard has to be initialized before any update.");
    if (discrete_)
      throw std::logic_error(
          "Update with filtration values is only possible when the vineyard was initialized with filtration values.");
    {
      nb::gil_scoped_release release;
      vineyard_.update(Range<F>(filtrationValues));
    }
  }

  void update_from_swap(int i, bool store) {
    if (vineyard_.get_filtration_size() == 0)
      throw std::logic_error("The vineyard has to be initialized before any update.");
    if (!discrete_)
      throw std::logic_error(
          "Update without filtration values is only possible when the vineyard was initialized without filtration "
          "values.");
    if (i < 0 || static_cast<std::size_t>(i) >= vineyard_.get_filtration_size() - 1)
      throw std::out_of_range("Index of first cell to swap is out of bound.");
    {
      nb::gil_scoped_release release;
      vineyard_.update(i, store);
    }
  }

  template <class FilteredComplex>
  void update_from_complex(FilteredComplex& complex) {
    if (vineyard_.get_filtration_size() == 0)
      throw std::logic_error("The vineyard has to be initialized before any update.");
    if (discrete_)
      throw std::logic_error(
          "Update with filtration values is only possible when the vineyard was initialized with filtration values.");
    {
      nb::gil_scoped_release release;
      std::vector<double> filtrationValues;
      Gudhi::vineyard::build_boundary_matrix_from_complex(complex, filtrationValues);
      vineyard_.update(filtrationValues);
    }
  }

  nb::list get_current_vineyard_view() const {
    const auto& vy = vineyard_.get_current_vineyard();
    const std::vector<Index>& nberDims = vineyard_.get_number_of_vines_by_dimension();

    if (vy.empty()) return nb::list();

    std::size_t numberOfSteps = vy[0].size() / nberDims[0];

    nb::list ret;
    for (std::size_t d = 0; d < vy.size(); ++d) {
      // read only, ownership is not transferred
      ret.append(_wrap_view_as_numpy_array(nb::find(*this), vy[d], numberOfSteps, nberDims[d], 2));
    }

    return ret;
  }

  nb::dict get_latest_representative_cycles() {
    nb::dict ret;
    for (auto cycle : vineyard_.get_latest_representative_cycles()) {
      ret[nb::make_tuple(get<1>(cycle), get<2>(cycle))] =
          _wrap_as_numpy_array(std::move(get<0>(cycle)), get<0>(cycle).size());
    }
    return ret;
  }

  auto get_current_order() {
    return _wrap_view_as_numpy_array(nb::find(*this), vineyard_.get_current_order(),
                                     vineyard_.get_current_order().size());
  }

 private:
  VB vineyard_;
  bool discrete_;
};

template <class FilteredComplex>
inline nb::tuple build_python_boundary_matrix_from_complex(FilteredComplex& complex) {
  std::vector<std::vector<typename FilteredComplex::Simplex_key>> boundaries;
  std::vector<int> dimensions;
  std::vector<typename FilteredComplex::Filtration_value> filtrationValues;

  {
    nb::gil_scoped_release release;
    build_boundary_matrix_from_complex(complex, boundaries, dimensions, filtrationValues);
  }

  nb::list b;
  for (auto& boundary : boundaries) {
    b.append(_wrap_as_numpy_array(std::move(boundary), boundary.size()));
  }
  return nb::make_tuple(std::move(b), _wrap_as_numpy_array(std::move(dimensions), dimensions.size()));
}

}  // namespace vineyard
}  // namespace Gudhi

namespace gvy = Gudhi::vineyard;
using gvyi = gvy::Vineyard_interface;

using ST = Gudhi::Simplex_tree_interface;
using CC = Gudhi::cubical_complex::Cubical_complex_interface;
using PCC = Gudhi::cubical_complex::Periodic_cubical_complex_interface;

NB_MODULE(_vineyard_ext, m) {
  m.attr("__license__") = "MIT";

  // TODO: be more precise with double/float/int to be sure to avoid a copy?
  // Or is the possible copy negligible compared to constructing the actual vineyard anyway?
  nb::class_<gvyi>(m, "Vineyard_interface")
      .def(nb::init<bool, typename gvyi::Dimension>())
      .def("_initialize", &gvyi::initialize<double, int>)
      .def("_initialize", &gvyi::initialize<float, int>)
      .def("_initialize", &gvyi::initialize<int>)
      .def("_initialize_from_complex", &gvyi::initialize_from_complex<ST>)
      .def("_initialize_from_complex", &gvyi::initialize_from_complex<CC>)
      .def("_initialize_from_complex", &gvyi::initialize_from_complex<PCC>)
      .def("_update", nb::overload_cast<nb::ndarray<const double, nb::ndim<1>>>(&gvyi::update<double>))
      .def("_update", nb::overload_cast<nb::ndarray<const float, nb::ndim<1>>>(&gvyi::update<float>))
      .def("_update", &gvyi::update_from_swap)
      .def("_update_from_complex", &gvyi::update_from_complex<ST>)
      .def("_update_from_complex", &gvyi::update_from_complex<CC>)
      .def("_update_from_complex", &gvyi::update_from_complex<PCC>)
      .def("_get_current_vineyard_view", &gvyi::get_current_vineyard_view)
      .def("get_current_order", &gvyi::get_current_order, R"doc(
Read-only 1D numpy array containing the current order of the cells in the stored filtration.
`get_current_order()[i]` will return the index in the initializing matrix of the `i`th cell in the discretized
filtration. Just note that the cells are first ordered by dimension and then by filtration value for technical reasons
(this does not impact the barcode), so what is meant by "discretized filtration" corresponds to the latter order,
not the "real" filtration order.

:rtype:  np.ndarray
           )doc")
      .def("get_latest_representative_cycles", &gvyi::get_latest_representative_cycles, R"doc(
The output is a dictionary of the form :code:`{(dim, idx) : cycle}`, such that:

  - `vines[idx][-1]` is the bar corresponding to `cycle`, where `vines` is
    :meth:`get_current_vineyard_view(dim=dim) <gudhi.vineyard.Vineyard.get_current_vineyard_view>`
    (or equivalently ``get_current_vineyard_view()[dim]``)
  - the cells contained in `cycle` are represented by their index in the original boundary container.

:rtype:  dict[tuple[np.number, np.number], np.ndarray]
           )doc");

  m.def("_build_boundary_matrix_from_complex", &gvy::build_python_boundary_matrix_from_complex<ST>);
  m.def("_build_boundary_matrix_from_complex", &gvy::build_python_boundary_matrix_from_complex<CC>);
  m.def("_build_boundary_matrix_from_complex", &gvy::build_python_boundary_matrix_from_complex<PCC>);
}
