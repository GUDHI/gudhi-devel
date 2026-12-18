# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
# Author(s):       Hannah Schreiber
#
# Copyright (C) 2025 Inria
#
# Modification(s):
#   - YYYY/MM Author: Description of the modification

__license__ = "GPL v3"

import numpy as np
from numpy.typing import ArrayLike

from gudhi import _bottleneck_ext as t


def _as_diagram(diagram: ArrayLike) -> np.ndarray:
    d = np.asarray(diagram, np.double)
    # Accept [] as an empty diagram. Nanobind checks all other shapes.
    if d.ndim == 1 and d.size == 0:
        return d.reshape(0, 2)
    return d


def bottleneck_distance(
    diagram_1: ArrayLike,
    diagram_2: ArrayLike,
    e: float | None = None,
    *,
    delta: float | None = None,
    return_pair: bool = False,
) -> float | tuple[float, tuple[int, int] | None]:
    r"""Compute the bottleneck distance between two diagrams.
    Points at infinity and on the diagonal are supported.

    For a finite distance :math:`D`, the result :math:`x` satisfies
    :math:`|x-D| \le e + \delta \min(x,D)` up to rounding error.
    An infinite distance is returned as infinity.

    If neither tolerance is supplied, the absolute tolerance defaults to the
    smallest positive normal double, or zero with ``return_pair=True``.
    If either is supplied, the other defaults to zero. Set both to zero
    for the exact distance with double-precision edge weights.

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
    :param return_pair: If true, compute the exact distance and return
        ``(distance, (i, j))`` for one longest edge of an optimal matching.
        The indices refer to rows of the original diagrams, starting at zero.
        An index of -1 denotes the diagonal. For zero or infinite distance,
        return ``(distance, None)``. Ties may be resolved arbitrarily.
    :type return_pair: bool
    :raises ValueError: If either tolerance is negative or nonfinite, or if
        a nonzero tolerance is supplied with ``return_pair=True``.
    :rtype: float or tuple
    """
    d1 = _as_diagram(diagram_1)
    d2 = _as_diagram(diagram_2)
    if return_pair:
        if (e is not None and e != 0) or (delta is not None and delta != 0):
            raise ValueError("return_pair=True requires zero or omitted tolerances")
        return t._bottleneck_distance_with_pair(d1, d2)
    return t._bottleneck_distance(d1, d2, e, delta=delta)
