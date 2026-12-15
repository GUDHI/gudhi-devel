/*    This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
 *    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
 *    Author(s):       Vincent Rouvreau
 *
 *    Copyright (C) 2016 Inria
 *
 *    Modification(s):
 *      - 2023/02 Vincent Rouvreau: Add serialize/deserialize for pickle feature
 *      - 2025/03 Alexis Gobé & Hannah Schreiber: Use nanobind instead of Cython for python bindings.
 *      - YYYY/MM Author: Description of the modification
 */

#include <cstddef>
#include <vector>

// Nanobind/Sphinx bug hack: Required to remove collections.abc.* in the documentation
#include <nanobind/nb_defs.h>
#undef NB_TYPING_ABC
#define NB_TYPING_ABC ""

#include <nanobind/nanobind.h>
#include <nanobind/stl/vector.h>
#include <nanobind/stl/tuple.h>
#include <nanobind/operators.h>
#include <nanobind/ndarray.h>

#include <python_interfaces/Persistent_cohomology_interface.h>
#include <python_interfaces/Simplex_tree_interface.h>
#include <python_interfaces/numpy_utils.h>

namespace nb = nanobind;

using gsti = Gudhi::Simplex_tree_interface;
using gpers = Gudhi::Persistent_cohomology_interface<gsti>;
using Complex_iterator = gsti::Complex_simplex_iterator;
using Skeleton_iterator = gsti::Skeleton_simplex_iterator;
using Boundary_iterator = gsti::Boundary_simplex_iterator;
using Dimension_iterator = gsti::Dimension_simplex_iterator;

gsti deserialize_from_python(const nb::ndarray<const char, nb::ndim<1>, nb::numpy> &state)
{
  gsti st;
  {
    nb::gil_scoped_release release;
    st.deserialize(state.data(), state.shape(0));
  }
  return st;
}

NB_MODULE(_simplex_tree_ext, m)
{
  m.attr("__license__") = "MIT";

  nb::class_<gsti>(m, "_Simplex_tree_python_interface")
      .def(nb::init<>(), nb::call_guard<nb::gil_scoped_release>())
      .def(nb::init<const gsti &>(), nb::call_guard<nb::gil_scoped_release>())
      .def("filtration", &gsti::simplex_filtration, nb::arg("simplex"), R"doc(
This function returns the filtration value for a given N-simplex in this simplicial complex, or +infinity if it is not
in the complex.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int
:returns:  The simplicial complex filtration value.
:rtype:  float
           )doc")
      .def("assign_filtration",
           &gsti::assign_simplex_filtration,
           nb::arg("simplex"),
           nb::arg("filtration"),
           R"doc(
This function assigns a new filtration value to a given N-simplex.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int
:param filtration:  The new filtration value.
:type filtration:  float

.. note::

    Beware that after this operation, the structure may not be a valid filtration anymore, a simplex could have a lower
    filtration value than one of its faces. Callers are responsible for fixing this (with more
    :meth:`assign_filtration` or :meth:`make_filtration_non_decreasing` for instance) before calling any function that
    relies on the filtration property, like :meth:`persistence`.
           )doc")
      .def("_initialize_filtration", &gsti::initialize_filtration, nb::call_guard<nb::gil_scoped_release>())
      .def("num_vertices",
           &gsti::num_vertices,
           R"doc(
This function returns the number of vertices of the simplicial complex.

:returns:  The simplicial complex number of vertices.
:rtype:  int
           )doc")
      .def("num_simplices",
           nb::overload_cast<>(&gsti::num_simplices, nb::const_),
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function returns the number of simplices of the simplicial complex.

:returns:  the simplicial complex number of simplices.
:rtype:  int
           )doc")
      .def("is_empty",
           &gsti::is_empty,
           R"doc(
This function returns whether the simplicial complex is empty.

:returns:  `True` if the simplicial complex is empty.
:rtype:  bool
           )doc")
      .def("set_dimension",
           &gsti::set_dimension,
           nb::arg("dimension"),
           nb::arg("exact") = true,
           R"doc(
This function sets the dimension of the simplicial complex.

:param dimension: The new dimension value.
:type dimension: int

.. note::

    This function must be used with caution because it disables dimension recomputation when required (this
    recomputation can be triggered by  :func:`remove_maximal_simplex` or :func:`prune_above_filtration` ).
           )doc")
      .def("dimension",
           nb::overload_cast<>(&gsti::dimension, nb::const_),
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function returns the dimension of the simplicial complex.

:returns:  the simplicial complex dimension.
:rtype:  int

.. note::

    This function is not constant time because it can recompute dimension if required (can be triggered by
    :func:`remove_maximal_simplex` or  :func:`prune_above_filtration` methods).
           )doc")
      .def("upper_bound_dimension",
           &gsti::upper_bound_dimension,
           R"doc(
This function returns a valid dimension upper bound of the simplicial complex.

:returns:  an upper bound on the dimension of the simplicial complex.
:rtype:  int
           )doc")
      .def("num_simplices_by_dimension",
           &gsti::num_simplices_by_dimension,
           R"doc(
Computes and returns the number of simplices of each dimension in the complex.

:returns:  Array containing at index `d` the number of simplices of dimension `d` in the complex.
:rtype:  1-dimensional numpy.array of length `maximal dimension + 1`.
           )doc")
      .def("euler_characteristic",
           &gsti::euler_characteristic,
           R"doc(
This function computes and returns the Euler characteristic of the non-filtered underlying complex represented
by the simplex tree.

:returns:  The Euler characteristic.
:rtype:  int
           )doc")
      .def("find", &gsti::find_simplex, nb::arg("simplex"), nb::call_guard<nb::gil_scoped_release>(), R"doc(
This function returns if the N-simplex was found in the simplicial complex or not.

:param simplex: The N-simplex to find, represented by a list of vertex.
:type simplex: list of int
:returns:  `True` if the simplex was found, `False` otherwise.
:rtype:  bool
           )doc")
      .def("insert",
           &gsti::insert,
           nb::arg("simplex"),
           nb::arg("filtration") = 0.0,
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function inserts the given N-simplex and its subfaces with the given filtration value (default value is '0.0'). If
some of those simplices are already present with a higher filtration value, their filtration value is lowered.

:param simplex: The N-simplex to insert, represented by a list of vertex.
:type simplex: list of int
:param filtration: The filtration value of the simplex.
:type filtration: float
:returns:  `True` if the simplex was not yet in the complex, `False` otherwise (whatever its original filtration value)
:rtype:  bool
           )doc")
      .def("_insert_matrix",
           &gsti::insert_matrix,
           nb::call_guard<nb::gil_scoped_release>())
      .def("_insert_batch",
           &gsti::insert_batch,
           nb::call_guard<nb::gil_scoped_release>())
      .def("_insert_batch_vertices",
           &gsti::insert_batch_vertices<std::vector<int>>,
           nb::call_guard<nb::gil_scoped_release>())
      .def("get_star", 
          [](gsti& self, const gsti::Simplex& simplex, bool with_filtration_values) -> nb::object {
           if (with_filtration_values)
              return nb::cast(self.get_filtered_star(simplex));
            else
              return nb::cast(self.get_star(simplex));
          }, nb::arg("simplex"), nb::arg("with_filtration_values") = true, R"doc(
This function returns the star of a given N-simplex and, if `with_filtration_values` set to `True` (default value),
their given filtration values.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int
:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.
:returns:  The (simplices of the) cofaces of a simplex.
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
           )doc")
      .def("get_cofaces", 
          [](gsti& self, const gsti::Simplex& simplex, int codimension, bool with_filtration_values) -> nb::object {
           if (with_filtration_values)
              return nb::cast(self.get_filtered_cofaces(simplex, codimension));
            else
              return nb::cast(self.get_cofaces(simplex, codimension));
          }, nb::arg("simplex"), nb::arg("codimension"), nb::arg("with_filtration_values") = true, R"doc(
This function returns the cofaces of a given N-simplex with a given codimension and, if `with_filtration_values` set to
`True` (default value), their given filtration values.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int
:param codimension: The codimension. If codimension = 0, all cofaces are returned (equivalent of get_star function)
:type codimension: int
:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.
:returns:  The (simplices of the) cofaces of a simplex.
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
           )doc")
      .def("expansion",
           &gsti::expansion,
           nb::arg("max_dimension"),
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
Expands the simplex tree containing only its one skeleton until dimension max_dim.

The expanded simplicial complex until dimension :math:`d` attached to a graph :math:`G` is the maximal simplicial
complex of dimension at most :math:`d` admitting the graph :math:`G` as :math:`1`-skeleton.
The filtration value assigned to a simplex is the maximal filtration value of one of its edges.

The simplex tree must contain no simplex of dimension bigger than 1 when calling the method.

:param max_dimension: The maximal dimension.
:type max_dimension: int
           )doc")
      .def("remove_maximal_simplex",
           &gsti::remove_maximal_simplex,
           nb::arg("simplex"),
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function removes a given maximal N-simplex from the simplicial complex.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int

.. note::

    The dimension of the simplicial complex may be lower after calling remove_maximal_simplex than it was before.
    However, :func:`upper_bound_dimension` method will return the old value, which remains a valid upper bound. If you
    care, you can call :func:`dimension` to recompute the exact dimension.
           )doc")
      .def("prune_above_filtration",
           &gsti::prune_above_filtration,
           nb::arg("filtration"),
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
Prune above filtration value given as parameter.

:param filtration: Maximum threshold value.
:type filtration: float
:returns: The filtration modification information.
:rtype: bool

.. note::

    Note that the dimension of the simplicial complex may be lower after calling :func:`prune_above_filtration` than it
    was before. However, :func:`upper_bound_dimension` will return the old value, which remains a  valid upper bound.
    If you care, you can call :func:`dimension` method to recompute the exact dimension.
           )doc")
      .def("prune_above_dimension",
           &gsti::prune_above_dimension,
           nb::call_guard<nb::gil_scoped_release>(),
           nb::arg("dimension"),
           R"doc(
Remove all simplices of dimension greater than a given value.

:param dimension: Maximum dimension value.
:type dimension: int
:returns: The modification information.
:rtype: bool
           )doc")
      .def("make_filtration_non_decreasing",
           &gsti::make_filtration_non_decreasing,
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function ensures that each simplex has a higher filtration value than its faces by increasing the filtration
values.

:returns: `True` if any filtration value was modified, `False` if the filtration was already non-decreasing.
:rtype: bool
           )doc")
      .def("extend_filtration",
           &gsti::compute_extended_filtration,
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
Extend filtration for computing extended persistence. This function only uses the filtration values at the
0-dimensional simplices, and computes the extended persistence diagram induced by the lower-star filtration
computed with these values.

.. note::

    Note that after calling this function, the filtration values are actually modified within the simplex tree.
    The function :func:`extended_persistence` retrieves the original values.

.. note::

    Note that this code creates an extra vertex internally, so you should make sure that the simplex tree does not
    contain a vertex with the largest possible value (i.e., 4294967295).

This `notebook <https://github.com/GUDHI/TDA-tutorial/blob/master/tutorials/Tuto-GUDHI-extended-persistence.ipynb>`_
explains how to compute an extension of persistence called extended persistence.
           )doc")
      .def("_collapse_edges",
           &gsti::collapse_edges,
           nb::call_guard<nb::gil_scoped_release>())
      .def("reset_filtration",
           &gsti::reset_filtration,
           nb::arg("filtration"),
           nb::arg("min_dim") = 0,
           nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
This function resets the filtration value of all the simplices of dimension at least min_dim. Resets all the simplex
tree when `min_dim = 0`.
`reset_filtration` may break the filtration property with `min_dim > 0`, and it is the user's responsibility to make it
a valid filtration (using a large enough `filt_value`, or calling `make_filtration_non_decreasing` afterwards for
instance).

:param filtration: New threshold value.
:type filtration: float.
:param min_dim: The minimal dimension. Default value is 0.
:type min_dim: int.
           )doc")
      .def(nb::self == nb::self, nb::arg("other"), R"doc(
Equality operator in order to compare 2 SimplexTree data structures.

:returns: `True` if the 2 complexes have the same simplices with the same filtration values, `False` otherwise.
:rtype: bool
           )doc")
      .def("get_simplices", 
          [](gsti& self, bool with_filtration_values) -> nb::object {
            if (with_filtration_values)
              return nb::cast(self.get_simplex_python_iterator<gsti::Simplex_filtration_iterator<Complex_iterator>>());
            else
              return nb::cast(self.get_simplex_python_iterator<gsti::Simplex_iterator<Complex_iterator>>());
          }, nb::arg("with_filtration_values") = true, R"doc(
This function returns an iterator over simplices and, if `with_filtration_values` set to `True` (default value), their
given filtration values.

:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.

:returns:  The simplices.
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
          )doc")
      .def("get_filtration", &gsti::get_filtration_python_iterator, R"doc(
This function returns an iterator over simplices and their given
filtration values sorted by increasing filtration values.

:returns:  The simplices sorted by increasing filtration values.
:rtype:  Iterator over tuples(simplex, filtration)
          )doc")
      .def("get_skeleton", 
          [](gsti& self, int dimension, bool with_filtration_values) -> nb::object {
           if (with_filtration_values)
              return nb::cast(
                self.get_skeleton_python_iterator<gsti::Simplex_filtration_iterator<Skeleton_iterator>>(dimension)
              );
            else
              return nb::cast(
                self.get_skeleton_python_iterator<gsti::Simplex_iterator<Skeleton_iterator>>(dimension)
              );
          }, nb::arg("dimension"), nb::arg("with_filtration_values") = true, R"doc(
This function returns an iterator over the (simplices of the) skeleton of a maximum given dimension and, if
`with_filtration_values` set to `True` (default value), their given filtration values.

:param dimension: The skeleton dimension value.
:type dimension: int
:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.

:returns:  The (simplices of the) skeleton of a maximum dimension.
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
          )doc")
      .def("get_boundaries", 
          [](gsti& self, const gsti::Simplex& spx, bool with_filtration_values) -> nb::object {
           if (with_filtration_values)
              return nb::cast(
                self.get_boundary_python_iterator<gsti::Simplex_filtration_iterator<Boundary_iterator>>(spx)
              );
            else
              return nb::cast(
                self.get_boundary_python_iterator<gsti::Simplex_iterator<Boundary_iterator>>(spx)
              );
          }, nb::arg("dimension"), nb::arg("with_filtration_values") = true, R"doc(
This function returns an iterator over the boundaries of a given N-simplex and, if `with_filtration_values` set to
`True` (default value), their given filtration values.
If you do not need the filtration values, the boundary can also be obtained as
:code:`itertools.combinations(simplex,len(simplex)-1)`.

:param simplex: The N-simplex, represented by a list of vertex.
:type simplex: list of int.
:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.

:returns:  The (simplices of the) boundary of a simplex
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
          )doc")
      .def("get_simplices_by_dimension", 
          [](gsti& self, int dimension, bool with_filtration_values) -> nb::object {
           if (with_filtration_values)
              return nb::cast(
                self.get_simplex_by_dimension_python_iterator<gsti::Simplex_filtration_iterator<Dimension_iterator>>(dimension)
              );
            else
              return nb::cast(
                self.get_simplex_by_dimension_python_iterator<gsti::Simplex_iterator<Dimension_iterator>>(dimension)
              );
          }, nb::arg("dimension"), nb::arg("with_filtration_values") = true, R"doc(
This function returns an iterator over the simplices and, if `with_filtration_values` set to `True` (default value),
their given filtration values of a given dimension.

:param dimension: The dimension value.
:type dimension: int
:param with_filtration_values: Modify the return type to return also filtration values or not.
:type with_filtration_values: bool.

:returns:  The simplices with a given dimension.
:rtype:  Iterator over tuples(simplex, filtration) or over simplices.
          )doc")
      .def("expansion_with_blockers",
           &gsti::expansion_with_blockers_callback,
           nb::arg("max_dim"),
           nb::arg("blocker_func"),
           R"doc(
Expands the SimplexTree containing only a graph. Simplices corresponding to cliques in the graph are added
incrementally, faces before cofaces, unless the simplex has dimension larger than `max_dim` or `blocker_func`
returns `True` for this simplex.

The function identifies a candidate simplex whose faces are all already in the complex, inserts it with a
filtration value corresponding to the maximum of the filtration values of the faces, then calls `blocker_func`
with this new simplex (represented as a list of int). If `blocker_func` returns `True`, the simplex is removed,
otherwise it is kept. The algorithm then proceeds with the next candidate.

.. warning::

    Several candidates of the same dimension may be inserted simultaneously before calling `blocker_func`, so
    if you examine the complex in `blocker_func`, you may hit a few simplices of the same dimension that have
    not been vetted by `blocker_func` yet, or have already been rejected but not yet removed.

:param max_dim: Expansion maximal dimension value.
:type max_dim: int
:param blocker_func: Blocker oracle.
:type blocker_func: Callable[[List[int]], bool]
           )doc")
      .def("clear", &gsti::clear, nb::call_guard<nb::gil_scoped_release>(),
           R"doc(
Remove all the simplices, leaving an empty complex.
           )doc")
      .def("__getstate__",
           [](const gsti &st) -> nb::ndarray<nb::numpy, char> {
             std::size_t buffer_size;
             char *buffer;
             {
               nb::gil_scoped_release release;
               buffer_size = st.get_serialization_size();
               buffer = new char[buffer_size];
               st.serialize(buffer, buffer_size);
             }
             return _wrap_as_numpy_array(buffer, buffer_size);
           },
           R"doc(
Serialize (or flatten) the SimplexTree data structure in order to pickle SimplexTree

:returns: Serialized SimplexTree data structure.
:rtype: numpy.array of shape (n,)
           )doc")
      .def("__setstate__", [](gsti &st, const nb::ndarray<const char, nb::ndim<1>, nb::numpy> &state) -> void {
             new (&st) gsti(deserialize_from_python(state));
           },
           nb::arg("state"), R"doc(
Construct the SimplexTree data structure from a Numpy Array (cf. :func:`~gudhi.SimplexTree.__getstate__`) in order to
unpickle a SimplexTree.

:param state: Serialized SimplexTree data structure
:type state: numpy.array of shape (n,)
           )doc");

  nb::class_<gpers>(m, "_Simplex_tree_persistence_interface")
      .def(nb::init<gsti &, bool>(), nb::call_guard<nb::gil_scoped_release>())
      .def("_compute_persistence", &gpers::compute_persistence, nb::call_guard<nb::gil_scoped_release>())
      .def("_get_persistence", &gpers::get_persistence)
      .def("_betti_numbers", &gpers::betti_numbers)
      .def("_persistent_betti_numbers", &gpers::persistent_betti_numbers)
      .def("_intervals_in_dimension", &gpers::intervals_in_dimension)
      .def("_write_output_diagram", &gpers::write_output_diagram, nb::call_guard<nb::gil_scoped_release>())
      .def("_persistence_pairs", &gpers::persistence_pairs)
      .def("_lower_star_generators", &gpers::lower_star_generators)
      .def("_flag_generators", &gpers::flag_generators)
      .def("_compute_extended_persistence_subdiagrams", &gpers::compute_extended_persistence_subdiagrams);
}
