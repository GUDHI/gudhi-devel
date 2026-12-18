# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
# Author(s):       Hannah Schreiber
#
# Copyright (C) 2025 Inria
#
# Modification(s):
#   - YYYY/MM Author: Description of the modification

__license__ = "GPL v3"

from numpy.typing import ArrayLike

from gudhi import _bottleneck_ext as t
from gudhi.hera import _diagram_as_numpy_array


def bottleneck_distance(diagram_1: ArrayLike, diagram_2: ArrayLike, e: float = None, *, delta: float = None) -> float:
    r"""Compute the bottleneck distance between two diagrams.
    Points at infinity and on the diagonal are supported.

    For a finite distance :math:`D`, the result :math:`x` satisfies
    :math:`|x-D| \le e + \delta \min(x,D)` up to rounding error.
    An infinite distance is returned as infinity.

    If neither tolerance is supplied, the absolute tolerance defaults to the
    smallest positive normal double. If either is supplied, the other defaults
    to zero. Set both to zero for the exact distance with double-precision
    edge weights.

    :param diagram_1: The first diagram.
    :type diagram_1: numpy array of shape (m,2)
    :param diagram_2: The second diagram.
    :type diagram_2: numpy array of shape (n,2)
    :param e: Absolute tolerance in the same units as the coordinates.
        Intervals of persistence at most ``e`` may be skipped.
    :type e: float
    :param delta: Relative tolerance. With ``e=0``, ``delta=0.01`` allows a
        factor of 1.01 in either direction and preserves zero distances.
    :type delta: float
    :raises ValueError: If either tolerance is negative or nonfinite.
    :rtype: float
    """
    return t._bottleneck_distance(
        _diagram_as_numpy_array(diagram_1), _diagram_as_numpy_array(diagram_2), e, delta=delta
    )
