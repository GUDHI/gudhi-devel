:orphan:

.. To get rid of WARNING: document isn't included in any toctree

Bottleneck distance user manual
===============================
Definition
----------

.. include:: bottleneck_distance_sum.inc

The GUDHI implementation by François Godi requires
`CGAL <installation.html#cgal>`_ (`GPL v3 </licensing/>`_).
It processes points of both diagrams in decreasing order of persistence,
adapting the augmenting path method of Derigs and Zimmermann
:cite:`DerigsZimmermann1978`. If this search becomes costly, it continues
from the current matching and bounds using geometric threshold tests
:cite:`DBLP:journals/algorithmica/EfratIK01,Kerber:2017:GHC:3047249.3064175`.

.. autofunction:: gudhi.bottleneck_distance

This other implementation comes from `Hera
<https://bitbucket.org/grey_narn/hera/src/master/>`_ (BSD-3-Clause) which is
based on "Geometry Helps to Compare Persistence Diagrams"
:cite:`Kerber:2017:GHC:3047249.3064175` by Michael Kerber, Dmitriy
Morozov, and Arnur Nigmetov.

The third positional argument of the Hera function is a relative tolerance.
For :func:`gudhi.bottleneck_distance`, the third positional argument is an
absolute tolerance. Use the keyword ``delta`` to request a relative tolerance.

.. autofunction:: gudhi.hera.bottleneck_distance


Distance computation
--------------------

The following example explains how the distance is computed:

.. testcode::

    import gudhi
    import numpy as np

    message = "Bottleneck distance = " + '%.1f' % gudhi.bottleneck_distance([[0., 0.]], [[0., 13.]])
    print(message)

.. testoutput::

    Bottleneck distance = 6.5

.. figure::
    ../../doc/Bottleneck_distance/bottleneck_distance_example.png
    :figclass: align-center
    
    The point (0, 13) is at distance 6.5 from the diagonal and more
    specifically from the point (6.5, 6.5).


Basic example
-------------

This other example computes the bottleneck distance from 2 persistence diagrams:

.. testcode::

    import gudhi
    import numpy as np

    diag1 = np.array([[2.7, 3.7],[9.6, 14.],[34.2, 34.974], [3.,float('Inf')]])
    diag2 = np.array([[2.8, 4.45],[9.5, 14.1],[3.2,float('Inf')]])

    exact = gudhi.bottleneck_distance(diag1, diag2, e=0)
    print(f"Bottleneck distance = {exact:.2f}")

    absolute = gudhi.bottleneck_distance(diag1, diag2, e=0.1)
    assert abs(absolute - exact) <= 0.1
    relative = gudhi.bottleneck_distance(diag1, diag2, delta=0.01)
    assert exact / 1.01 <= relative <= 1.01 * exact

.. testoutput::

    Bottleneck distance = 0.75

For diagrams with very different scales, a relative tolerance avoids having
to choose an absolute error for each pair. The call
``gudhi.bottleneck_distance(diag1, diag2, e=1e-5, delta=0.01)`` adds an
absolute allowance of ``1e-5`` even near zero. Reversing the arguments
may give different approximations within the stated bounds.


A pair realizing the distance
-----------------------------

With ``return_pair=True``, the function computes the exact distance and
returns one longest edge of an optimal matching. The two indices refer
to the original diagrams. An index of -1 denotes the diagonal.

.. testcode::

    import gudhi

    a = [(0., 2.), (0., 3.)]
    b = [(0., 4.), (2., 5.)]
    distance, pair = gudhi.bottleneck_distance(a, b, return_pair=True)
    print(distance, pair)

.. testoutput::

    1.5 (-1, 1)

Here the interval ``b[1]`` is matched to the diagonal. The pair is
``None`` for zero or infinite distance. If several pairs qualify, any
one may be returned. Supplying a nonzero tolerance raises ``ValueError``.
