# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
# Author(s):       Hannah Schreiber
#
# Copyright (C) 2025 Inria
#
# Modification(s):
#   - YYYY/MM Author: Description of the modification

__license__ = "GPL v3"

from collections.abc import Sequence
from numpy.typing import ArrayLike

from gudhi import _bottleneck_ext as t
from gudhi.hera import _diagram_as_numpy_array


def bottleneck_distance(diagram_1: ArrayLike, diagram_2: ArrayLike, e: float = None) -> float:
    """Compute the Bottleneck distance between two diagrams.
    Points at infinity and on the diagonal are supported.

    :param diagram_1: The first diagram.
    :type diagram_1: numpy array of shape (m,2)
    :param diagram_2: The second diagram.
    :type diagram_2: numpy array of shape (n,2)
    :param e: If `e` is 0, compute the exact distance for double-precision edge weights.
        A positive `e` requests an additive `e`-approximation, up to rounding error.
        Larger tolerances can speed up the search and allow skipping short intervals.
        By default (`e=None`), `e` is the smallest positive normal double.
    :type e: float
    :rtype: float
    :returns: the bottleneck distance.
    """
    return t._bottleneck_distance(
        _diagram_as_numpy_array(diagram_1), _diagram_as_numpy_array(diagram_2), e
    )
