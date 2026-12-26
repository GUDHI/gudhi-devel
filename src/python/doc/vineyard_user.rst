:orphan:

.. To get rid of WARNING: document isn't included in any toctree

Vineyard user manual
====================
.. include:: vineyard_sum.inc

.. note::
    The graphical tools used in those examples require additionally third party library
    `Matplotlib <installation.html#matplotlib>`_.

Definition
----------

From a filtration of the form
:math:`\mathcal{K}_0 \rightarrow \mathcal{K}_1 \rightarrow \cdots \rightarrow \mathcal{K}_n` we can compute the
persistence diagram. For example, let us take two adjacent triangles and add their faces one after the other:

.. code::

    from gudhi import SimplexTree
    
    st = SimplexTree()
    st.insert([0], 0)
    st.insert([1], 1)
    st.insert([2], 2)
    st.insert([3], 3)
    st.insert([0, 3], 4)
    st.insert([0, 2], 5)
    st.insert([1, 2], 6)
    st.insert([2, 3], 7)
    st.insert([0, 1], 8)
    st.insert([0, 1, 2], 9)
    st.insert([0, 2, 3], 10)

This will result in the following diagram:

.. plot::
    :context: reset

    from gudhi import SimplexTree, plot_persistence_diagram
    
    st = SimplexTree()
    st.insert([0], 0)
    st.insert([1], 1)
    st.insert([2], 2)
    st.insert([3], 3)
    st.insert([0, 3], 4)
    st.insert([0, 2], 5)
    st.insert([1, 2], 6)
    st.insert([2, 3], 7)
    st.insert([0, 1], 8)
    st.insert([0, 1, 2], 9)
    st.insert([0, 2, 3], 10)
    ax = plot_persistence_diagram(st.persistence(homology_coeff_field=2, min_persistence=-1, persistence_dim_max=True))

But now we could decide to let :math:`[2, 3]` appear before :math:`[1, 2]` and the resulting filtration would still be
valid (any face appears before its cofaces), but the first 1-cycle would be born one step earlier:

.. plot::
    :context: close-figs
    :include-source:
    
    st.assign_filtration([2, 3], 6)
    st.assign_filtration([1, 2], 7)
    ax = plot_persistence_diagram(st.persistence(homology_coeff_field=2, min_persistence=-1, persistence_dim_max=True))

Note that the number of bars does not change as the final complex remains the same. And because persistence diagrams
are stable under the right distance functions, the points in the diagram will not move a lot. Therefore we can "stack"
those diagrams and obtain lines which are tracing the changes of the barcode under those "swap operations".
One of those lines is called a **Vine** and the set of all the vines of the same filtered complex is called a
**Vineyard**.

Implementation Details
----------------------

To ensure the right matching of a point in a persistence diagram with the next diagram and to avoid recomputing
all persistence pairs from scratch, the first layer of the vineyard is computed like any other diagram, but the
remaining layers are computed by updating the columns and rows corresponding to the two swapped cells in the underlying
matrix from the initial computation. The implementation is based on :cite:`vineyards` and :cite:`zigzag`.

The python interface has two classes: :class:`~gudhi.vineyard.Vineyard` and
:class:`~gudhi.vineyard.PointCloudRipsVineyard`. The first one is a general interface, which can take any filtered
complex as input. The second one is a special case of the first: it takes point clouds or distance matrices as input
and computes their Rips filtrations to obtain the vineyard.

Two ways of building a vineyard
-------------------------------

The underlying complex is given once, at initialization, and stays the same afterwards. There are then two ways for
:class:`~gudhi.vineyard.Vineyard` to describe the filtration and its changes.

.. list-table::
    :header-rows: 1
    :widths: 20 40 40

    * -
      - With filtration values
      - Swap by swap
    * - Initialization
      - :meth:`~gudhi.vineyard.Vineyard.initialize`
      - :meth:`~gudhi.vineyard.Vineyard.discrete_initialize`
    * - Update
      - :meth:`~gudhi.vineyard.Vineyard.update`
      - :meth:`~gudhi.vineyard.Vineyard.discrete_update`
    * - A vine point is
      - (birth value, death value)
      - (birth cell, death cell)
    * - A layer is added
      - at each update
      - only if `store=True`

The two ways cannot be mixed: calling the update method of the other one raises a `RuntimeError`.

With filtration values
^^^^^^^^^^^^^^^^^^^^^^

The complex is given either as a :class:`~gudhi.SimplexTree`, a :class:`~gudhi.CubicalComplex` or a
:class:`~gudhi.PeriodicCubicalComplex` (argument `filtered_cpx`), or as `boundaries`, `dimensions` and
`filtration_values`. Each update then takes either the same complex with new filtration values, or a new array of
values.

The new filtration values can differ completely from the previous ones. The sequence of swaps is deduced
automatically, but the resulting vineyard only shows the start and end state of the points, not the intermediate
swaps. It is therefore up to the user to provide filtration steps as close as necessary to obtain the desired
approximation of the vineyard.

Swap by swap
^^^^^^^^^^^^

This gives complete control over the path followed from one filtration to another. The complex is given with
`boundaries` and `dimensions`, the initial filtration with a function `is_before_in_filtration(i, j)` returning
`True` if and only if cell `i` appears strictly before cell `j`, and each update swaps the cells at positions `p` and
`p + 1`. A few points to keep in mind:

- A position refers to the current order of the cells, which is first sorted by dimension and only then by the given
  function. It is therefore not necessarily the index of the cell in `boundaries`.
- :meth:`~gudhi.vineyard.Vineyard.get_current_order` returns this order: its element at position `p` is the index in
  `boundaries` of the cell at that position.
- The order obtained after a swap has to remain a valid filtration (a face cannot be moved after one of its cofaces),
  otherwise the behaviour is undefined.
- Several swaps can be done before recording a layer with `store=True`.
- As the points are cell indices, a swap only moves them when it changes the pairing. They are returned as floating
  point numbers, with `np.inf` for infinite bars.

Restricting what is stored
^^^^^^^^^^^^^^^^^^^^^^^^^^

By default, the bars of all dimensions are stored. When the complex was truncated, the bars of maximal dimension are
often meaningless: triangles are needed to compute the 1-dimensional bars of a Rips complex, but its 2-dimensional
bars are then artifacts of the truncation. With `store_max_pers_dim=False`, given to either initialization method, the
bars of maximal dimension are not stored. The cells are still part of the computation.

The argument `number_of_updates` of both methods is optional: it is the predicted number of layers added after the
first one and is only used to preallocate memory.

Representative cycles
^^^^^^^^^^^^^^^^^^^^^

Both classes can also retrieve a **representative cycle** for the points of a diagram, if asked for at construction
(`store_latest_cycles` or `store_cycles`). :class:`~gudhi.vineyard.Vineyard` only keeps the cycles of the latest
layer, and `cycles_dim` restricts them to one dimension. With swaps, the cycles are only updated when a layer is
added. :class:`~gudhi.vineyard.PointCloudRipsVineyard` keeps the 1-cycles of every step.

Simple example with general filtration
--------------------------------------

This example builds the vineyard from a hand constructed filtration, based on the same two triangles as above.

.. plot::
    :context: reset
    :include-source:

    import numpy as np
    from gudhi.vineyard import Vineyard
    from gudhi.vineyard_graphical_tools import plot_vineyards

    # boundaries from two adjacent triangles sharing the edge [0, 2]
    # note that different from the simplex tree, the boundary cells are represented by their position in the array
    # and not by their vertices, as the cells do not have to be simplicial
    boundaries = [[], [], [], [], [0, 3], [0, 2], [1, 2], [2, 3], [0, 1], [5, 6, 8], [4, 5, 7]]
    dimensions = [0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
    f1 = np.array([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10], dtype=float)
    f2 = np.array([0, 1, 2, 3, 4, 7, 6, 5, 8, 9, 10], dtype=float)
    f3 = np.array([0, 1, 2, 3, 4, 5, 7, 6, 8, 9, 10], dtype=float)

    vy = Vineyard(store_latest_cycles=False)
    vy.initialize(
        boundaries=boundaries, 
        dimensions=dimensions, 
        filtration_values=f1, 
        number_of_updates=2    #not obligatory, but better for memory pre-allocation
    )
    vy.update(filtration_values=f2)
    vy.update(filtration_values=f3)

    ax = plot_vineyards(vy, dim=None, square_scaling=False)


Simple example swap by swap
---------------------------

The same complex, but the filtration is modified one swap at a time.

.. code-block:: python

    import numpy as np
    from gudhi.vineyard import Vineyard

    boundaries = [[], [], [], [], [0, 3], [0, 2], [1, 2], [2, 3], [0, 1], [5, 6, 8], [4, 5, 7]]
    dimensions = [0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2]
    values = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10]

    vy = Vineyard()
    vy.discrete_initialize(boundaries, dimensions, lambda i, j: values[i] < values[j])

    # inverse of the current order: position_of[cell] is the position of the cell
    order = vy.get_current_order()
    position_of = np.empty(len(order), dtype=int)
    position_of[order] = np.arange(len(order))

    def swap(first, second, store=False):
        """Swaps the cell `first` with the cell `second`, which comes just after it."""
        position = int(position_of[first])
        assert position + 1 == position_of[second]
        vy.discrete_update(position, store)
        position_of[first], position_of[second] = position + 1, position

    # swaps {0, 2} (cell 5) with {1, 2} (cell 6), without recording a layer
    swap(5, 6)
    # swaps {0, 2} with {2, 3} (cell 7)
    swap(5, 7)
    # swaps {1, 2} with {2, 3} and records a layer
    swap(6, 7, store=True)
    # swaps {1, 2} with {0, 2}, without recording a layer
    swap(6, 5)
    # swaps {2, 3} with {0, 2} and records a layer
    swap(7, 5, store=True)

    print(vy.get_current_vineyard(dim=1))

The two 1-dimensional vines are printed, each with one (birth cell, death cell) pair per layer:

.. code-block:: none

    [[[ 7. 10.]
      [ 5. 10.]
      [ 7. 10.]]

     [[ 8.  9.]
      [ 8.  9.]
      [ 8.  9.]]]

Note that if you apply `f1`, `f2` and `f3` from the previous example to the right layers of those vines, we retrieve
the same result as in the previous example.

Simple example with rips filtration from file
---------------------------------------------

This example builds the vineyard from rips filtration based on point clouds stored in files.
See :meth:`PointCloudRipsVineyard.from_files <gudhi.vineyard.PointCloudRipsVineyard.from_files>` for more information
about path and file formats.
The data set in this example is provided by
`Francesca Bertoglio <https://github.com/frabertoglio/TDAdynamicdata/tree/main/simulations/rings>`_.

.. plot::
    :context: reset
    :include-source:

    from gudhi.vineyard import PointCloudRipsVineyard
    from gudhi.vineyard_graphical_tools import plot_vineyards, plot_1D_representative_cycles

    rvy = PointCloudRipsVineyard.from_files(
        path_prefix="../../data/points/unknotting_rings/rings", 
        store_point_coordinates=True, 
        store_cycles=True
    )

.. list-table::
    :widths: 50 50

    * - .. plot::
                :context: close-figs
                :include-source:

                fig = plt.figure()
                ax = fig.add_subplot(projection="3d");
                plot_vineyards(rvy, ax_finite=ax, dim=1, min_bar_length=4.5,
                                noise_option="gray_band")
      - .. plot::
                :context: close-figs
                :include-source:

                plot_1D_representative_cycles(rvy, 10, min_bar_length=4.5)