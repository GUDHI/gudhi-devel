:orphan:

.. To get rid of WARNING: document isn't included in any toctree

Wasserstein distance user manual
================================
Definition
----------

.. include:: wasserstein_distance_sum.inc

For :math:`1 \leq q < \infty`, the Wasserstein distance of order :math:`q`
is the minimum, over all matchings, of the :math:`q`-th root of the sum
of the :math:`q`-th powers of the edge lengths. Each point must be paired
with a point of the other diagram or with the diagonal. Lengths are
measured with the :math:`\ell_p` norm for :math:`1 \leq p \leq \infty`.

Distance Functions
------------------

Use :func:`gudhi.wasserstein.wasserstein_distance` to compute a distance
or a matching. It requires only NumPy. The function now uses GUDHI's
CPU solver and keeps the positional arguments of the earlier POT version.
That version is available as :func:`gudhi.wasserstein.pot_wasserstein_distance`.
You can also call :ref:`Hera <wasserstein-hera>` directly.

GUDHI
*****

The sparse solver adapts the method of Baptiste Genest and David
Coeurjolly in `Scalable Exact Optimal Transport Assignments
<https://arxiv.org/abs/2612.22399>`_ (Sections 4, 5 and 8.3).

Each row of a diagram gives the birth and death of a feature. For example,
to compute the distance of order 2 with the Euclidean ground metric, use

.. testcode::

    from gudhi.wasserstein import wasserstein_distance

    X = [[0, 3], [0, 10]]
    Y = [[0, 3], [0, 1]]
    distance = wasserstein_distance(X, Y, order=2, internal_p=2)
    print(round(distance, 3))

.. testoutput::

    7.106

**Choosing the accuracy.** The function returns an upper bound on the
distance. With a finite positive ``delta``, the result is at most
``1 + delta`` times the true distance. The default is ``delta=1e-8``.
A larger value can speed up the search. For example, ``delta=0.001``
allows up to 0.1% overestimation. Request both bounds to see how
precisely the distance is known.

.. testcode::

    lower, upper = wasserstein_distance(
        X, Y, order=2, internal_p=2, delta=0.001, return_bounds=True
    )
    print(upper <= 1.001 * lower)

.. testoutput::

    True

**Inspecting the matching.** Set ``matching=True`` to get pairs of row
indices. An index of -1 represents the diagonal.

.. testcode::

    distance, pairs = wasserstein_distance(
        X, Y, order=2, internal_p=2, matching=True
    )
    print(sorted(pairs.tolist()))

.. testoutput::

    [[-1, 1], [0, 0], [1, -1]]

The two copies of (0, 3) pair together. The other two points go to the
diagonal, giving a total squared cost of :math:`10^2/2 + 1^2/2 = 50.5`.

The error bound applies to the total cost after taking the root. Two
different matchings can have nearly the same cost, so even a small
``delta`` can allow several choices.

**When the pairs matter.** By default the search can stop as soon as the
bounds meet the requested tolerance. Requesting the matching or enabling
autodiff leaves this choice unchanged.

Use ``refine=True`` to search more thoroughly for a low-cost matching.
This changes the search from the start and can keep it going after the
tolerance is met. It can take longer. Either search can find the cheaper
matching, especially near ties. Neither guarantees optimality.

The same ``delta`` applies with or without refinement. For example, the
following call still requires a result within 1% of the true distance.

.. testcode::

    lower, upper, pairs = wasserstein_distance(
        X, Y, matching=True, order=2, internal_p=2,
        delta=0.01, return_bounds=True, refine=True
    )
    assert upper <= 1.01 * lower

**Checking accuracy afterwards.** Set ``delta=np.inf`` to accept any valid
bounds. The lower bound can then be zero even for a positive distance.
Use ``return_bounds=True`` and check the gap ``upper - lower`` against your
own error budget. With ``refine=True`` the solver still looks for a
low-cost matching. Otherwise it can stop at the first valid bounds.
In both cases the calculation can still fail, for example if the
coordinates span too wide a range.

**Infinite endpoints.** Points on the diagonal pair with the diagonal at
zero cost. Among the remaining points, each :math:`(b,+\infty)` needs a
partner of the same form in the other diagram. The same rule applies
separately to :math:`(-\infty,d)` and :math:`(-\infty,+\infty)`.
If any count differs, the distance is infinite and the matching is
``None``. To compare only finite points, pass ``keep_essential_parts=False``.
The indices still refer to the original rows.

**Differentiation.** With EagerPy installed, pass ``enable_autodiff=True``
to differentiate the cost of the selected matching with respect to the
input tensors. The pairs are held fixed when computing the gradient.
Two matchings with nearly equal costs can have very different gradients.
By default, essential intervals contribute to both the value and the
gradient. Pass ``keep_essential_parts=False`` to ignore them as in the
earlier POT implementation of differentiation.

With PyTorch or TensorFlow in eager mode, you can pass tensors on a GPU.
GUDHI copies their coordinates to the CPU to choose a matching. The
tensor library evaluates the cost and its gradient on the input device.
Choosing the matching requires concrete coordinates, so JAX tracers
such as the arguments of ``jax.jit`` are unsupported.

**Distance matrices.** :class:`~gudhi.representations.metrics.WassersteinDistance`
and the ``"wasserstein"`` metric of
:func:`~gudhi.representations.metrics.pairwise_persistence_diagram_distances`
use GUDHI with ``delta=0.01`` by default. To reproduce the earlier Hera
behavior, select ``mode="hera"`` or ``metric="hera_wasserstein"``,
respectively. The corresponding POT options are ``mode="pot"`` and
``metric="pot_wasserstein"``.

.. autofunction:: gudhi.wasserstein.wasserstein_distance

.. _wasserstein-hera:

Hera
****

This implementation comes from `Hera
<https://bitbucket.org/grey_narn/hera/src/master/>`_ (BSD-3-Clause) which is
based on "Geometry Helps to Compare Persistence Diagrams"
:cite:`Kerber:2017:GHC:3047249.3064175` by Michael Kerber, Dmitriy
Morozov, and Arnur Nigmetov.

.. autofunction:: gudhi.hera.wasserstein_distance

.. _wasserstein-pot:

Optimal Transport
*****************

.. table::

    +-----------------------------------------------------------------------------------------------------------------------------------------------------+
    | :Requires: `Python Optimal Transport <installation.html#python-optimal-transport>`_ (POT) :math:`\geq` 0.5.1 and `SciPy <installation.html#scipy>`_ |
    +-----------------------------------------------------------------------------------------------------------------------------------------------------+

This version solves the transport problem on a full cost matrix without a
relative tolerance parameter. It uses the `Python Optimal Transport <installation.html#python-optimal-transport>`_
library and is based on ideas from "Large Scale Computation of Means and Cluster for Persistence
Diagrams via Optimal Transport" :cite:`10.5555/3327546.3327645`.

.. autofunction:: gudhi.wasserstein.pot_wasserstein_distance

Example using POT
^^^^^^^^^^^^^^^^^

This example uses the Euclidean ground metric and diagrams given as
NumPy arrays with two columns to compute the 1-Wasserstein distance.

.. testcode::

    from gudhi.wasserstein import pot_wasserstein_distance
    import numpy as np

    dgm1 = np.array([[2.7, 3.7],[9.6, 14.],[34.2, 34.974]])
    dgm2 = np.array([[2.8, 4.45],[9.5, 14.1]])

    print(f"Wasserstein distance value = {pot_wasserstein_distance(dgm1, dgm2, order=1., internal_p=2.):.2f}")

The output is:

.. testoutput::

    Wasserstein distance value = 1.45

With POT, ``matching=True`` also returns an optimal matching.
It is encoded as a list of indices (i,j), meaning that the i-th point in X
is mapped to the j-th point in Y.
An index of -1 represents the diagonal.
If the diagrams have different numbers of essential points of the same
type, the function returns ``(np.inf, None)``.

.. testcode::

    from gudhi.wasserstein import pot_wasserstein_distance
    import numpy as np

    dgm1 = np.array([[2.7, 3.7],[9.6, 14.],[34.2, 34.974], [3, np.inf]])
    dgm2 = np.array([[2.8, 4.45], [5, 6], [9.5, 14.1], [4, np.inf]])
    cost, matchings = pot_wasserstein_distance(dgm1, dgm2, matching=True, order=1, internal_p=2)

    print(f"Wasserstein distance value = {cost:.2f}")
    dgm1_to_diagonal = matchings[matchings[:,1] == -1, 0]
    dgm2_to_diagonal = matchings[matchings[:,0] == -1, 1]
    off_diagonal_match = np.delete(matchings, np.where(matchings == -1)[0], axis=0)

    for i,j in off_diagonal_match:
        print(f"point {i} in dgm1 is matched to point {j} in dgm2")
    for i in dgm1_to_diagonal:
        print(f"point {i} in dgm1 is matched to the diagonal")
    for j in dgm2_to_diagonal:
        print(f"point {j} in dgm2 is matched to the diagonal")

    # An example where essential part cardinalities differ
    dgm3 = np.array([[1, 2], [0, np.inf]])
    dgm4 = np.array([[1, 2], [0, np.inf], [1, np.inf]])
    cost, matchings = pot_wasserstein_distance(dgm3, dgm4, matching=True, order=1, internal_p=2)
    print("\nSecond example:")
    print(f"cost: {cost}")
    print(f"matchings: {matchings}")


The output is: 

.. testoutput::

    Wasserstein distance value = 3.15
    point 0 in dgm1 is matched to point 0 in dgm2
    point 1 in dgm1 is matched to point 2 in dgm2
    point 3 in dgm1 is matched to point 3 in dgm2
    point 2 in dgm1 is matched to the diagonal
    point 1 in dgm2 is matched to the diagonal

    Second example:
    cost: inf
    matchings: None


Barycenters
-----------

.. table::

    +-----------------------------------------------------------------------------------------------------------------------------------------------------+
    | :Requires: `Python Optimal Transport <installation.html#python-optimal-transport>`_ (POT) :math:`\geq` 0.5.1 and `SciPy <installation.html#scipy>`_ |
    +-----------------------------------------------------------------------------------------------------------------------------------------------------+

A Frechet mean (or barycenter) is a generalization of the arithmetic
mean in a non linear space such as the one of persistence diagrams.
Given a set of persistence diagrams :math:`\mu_1 \dots \mu_n`, it is
defined as a minimizer of the variance functional, that is of
:math:`\mu \mapsto \sum_{i=1}^n d_2(\mu,\mu_i)^2`.
where :math:`d_2` denotes the Wasserstein-2 distance between
persistence diagrams.
It is known to exist and is generically unique. However, an exact
computation is in general untractable. Current implementation
available is based on (Turner et al., 2014),
:cite:`turner2014frechet`
and uses an EM-scheme to
provide a local minimum of the variance functional (somewhat similar
to the Lloyd algorithm to estimate a solution to the k-means
problem). The local minimum returned depends on the initialization of
the barycenter.
The combinatorial structure of the algorithm limits its
performances on large scale problems (thousands of diagrams and of points
per diagram).

.. figure::
     ./img/barycenter.png
     :figclass: align-center

     Illustration of Frechet mean between persistence
     diagrams.


.. autofunction:: gudhi.wasserstein.barycenter.lagrangian_barycenter

Basic example
*************

This example estimates the Frechet mean (aka Wasserstein barycenter) between
four persistence diagrams.
It is initialized on the 4th diagram.
As the algorithm is not convex, its output depends on the initialization and
is only a local minimum of the objective function.
Initialization can be either given as an integer (in which case the i-th
diagram of the list is used as initial estimate) or as a diagram.
If None, it will randomly select one of the diagrams of the list
as initial estimate.
Note that persistence diagrams must be submitted as
(n x 2) numpy arrays and must not contain inf values.


.. testcode::

    from gudhi.wasserstein.barycenter import lagrangian_barycenter
    import numpy as np

    dg1 = np.array([[0.2, 0.5]])
    dg2 = np.array([[0.2, 0.7]])
    dg3 = np.array([[0.3, 0.6], [0.7, 0.8], [0.2, 0.3]])
    dg4 = np.array([])
    pdiagset = [dg1, dg2, dg3, dg4]
    bary = lagrangian_barycenter(pdiagset=pdiagset,init=3)

    print("Wasserstein barycenter estimated:")
    print(bary)

The output is:

.. testoutput::

    Wasserstein barycenter estimated:
    [[0.27916667 0.55416667]
     [0.7375     0.7625    ]
     [0.2375     0.2625    ]]

Tutorial
********

This
`notebook <https://github.com/GUDHI/TDA-tutorial/blob/master/tutorials/Tuto-GUDHI-Barycenters-of-persistence-diagrams.ipynb>`_
presents the concept of barycenter, or Fréchet mean, of a family of persistence diagrams.
