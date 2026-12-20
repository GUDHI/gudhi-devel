# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
# Author(s):       Theo Lacombe
#
# Copyright (C) 2019 Inria
#
# Modification(s):
#   - YYYY/MM Author: Description of the modification

__license__ = "MIT"


import math
import warnings
from itertools import chain

import numpy as np

from . import wasserstein_distance


def _diagram(points):
    d = np.asarray(points, dtype=float)
    if d.shape == (0,):
        return d.reshape(0, 2)
    if d.ndim != 2 or d.shape[1] != 2 or not np.isfinite(d).all() or np.any(d[:, 0] > d[:, 1]):
        raise ValueError("Expected a finite diagram of shape (n, 2) with birth <= death")
    return d


def _match(y, d):
    return wasserstein_distance(y, d, order=2, internal_p=2, matching=True, refine=True, delta=1e-8)


def _normalize(diagrams):
    # Avoid rounding centers to a coarse grid at every iteration when
    # all coordinates share a large offset. Subtraction is exact for
    # numbers of the same sign within a factor of two (Sterbenz's lemma).
    low = min((float(d[:, 0].min()) for d in diagrams if len(d)), default=0.0)
    high = max((float(d[:, 1].max()) for d in diagrams if len(d)), default=0.0)
    origin = 0.0
    if low >= high / 2:
        origin = low
    elif high <= low / 2:
        origin = high
    if origin:
        diagrams = [d - origin for d in diagrams]

    # Keep sums and squared residuals in range. Reject any loss of input
    # coordinates when scaling all diagrams by the same power of two.
    exponent = math.frexp(max(high - origin, origin - low))[1]
    if abs(exponent) <= 400:
        return diagrams, origin, 0
    scaled = [np.ldexp(d, -exponent) for d in diagrams]
    for d, s in zip(diagrams, scaled):
        if not np.array_equal(np.ldexp(s, exponent), d):
            raise ValueError("Barycenter coordinate range too wide to rescale")
    return scaled, origin, exponent


def _update(diagrams, points, y):
    """Propose a grouping, its minimizing centers and its squared cost terms."""
    m = len(diagrams)
    groups = np.empty(len(points), dtype=np.intp)
    start, size = 0, len(y)
    for d in diagrams:
        _, pairs = _match(y, d)
        i, j = pairs.T
        real = j >= 0
        # Each input point belongs to one group. An input matched to
        # the diagonal starts its own group, in input order.
        ids = groups[start : start + len(d)]
        ids[j[real]] = i[real]
        alone = ids < 0
        count = np.count_nonzero(alone)
        ids[alone] = np.arange(size, size + count)
        size += count
        start += len(d)

    counts = np.bincount(groups, minlength=size)
    active = counts > 0
    # Compact away centers that lost every observation.
    index = np.cumsum(active)[groups] - 1
    k = counts[active]

    def average(values):
        sums = np.column_stack([np.bincount(index, weights=c) for c in values.T])
        return sums / k[:, None]

    # Correct for rounding in the sums, in particular when a group
    # contains many copies of one point far from the origin.
    mean = average(points)
    mean += average(points - mean[index])
    # The m-k missing observations move the mean towards its projection
    # on the diagonal, leaving a fully observed group unchanged.
    shift = (mean[:, 1] - mean[:, 0]) * ((m - k) / (2 * m))
    new = np.column_stack((mean[:, 0] + shift, mean[:, 1] - shift))

    error = points - new[index]
    squared = np.einsum("ij,ij->i", error, error)
    deleted = (m - k) * 0.5 * (new[:, 1] - new[:, 0]) ** 2
    return new, np.concatenate((squared, deleted))


def lagrangian_barycenter(pdiagset, init=None, verbose=False):
    """Estimate a barycenter for the squared Euclidean Wasserstein distance.

    :param pdiagset: Sequence of finite persistence diagrams, each of shape
        (n, 2). Diagonal points have no effect on the estimate.
    :param init: Initial diagram or integer index into pdiagset. The default
        selects a random diagram from pdiagset.
    :param verbose: If true, return (Y, log) with diagnostics.
    :returns: The estimated diagram Y, or None for an empty sequence.
        The iteration uses approximate matchings and stops when the centers
        are unchanged or a move fails to decrease the cost of the grouping.
        The result depends on initialization and tie choices.

        The optional log contains the following entries.

        - ``groupings`` gives one array of pairs (i, j) per input diagram.
          Index i refers to Y and j to the original input. The diagonal is -1.
        - ``energy`` is the mean distance, retained for compatibility.
        - ``squared_energy`` is the mean squared distance (Fréchet energy).
          Both values use the returned distance upper bounds.
        - ``nb_iter`` counts iterations, including the final proposal.
        - ``converged`` is true for unchanged centers and false for a rejected move.
          Centers are compared before rounding back to the original coordinates.
    """
    if len(pdiagset) == 0:
        warnings.warn("Computing barycenter of empty diag set. Returns None.")
        return None

    data = [_diagram(d) for d in pdiagset]
    if init is None:
        init = np.random.randint(len(data))
    initial = data[init] if isinstance(init, (int, np.integer)) else _diagram(init)
    y = initial[initial[:, 1] > initial[:, 0]]
    diagrams = [d[d[:, 1] > d[:, 0]] for d in data]

    diagrams, origin, exponent = _normalize(diagrams + [y])
    y = diagrams.pop()
    points = np.concatenate(diagrams)
    previous = None
    nb_iter = 0
    while True:
        nb_iter += 1
        new, terms = _update(diagrams, points, y)
        converged = np.array_equal(new, y)
        if converged:
            break
        # Finite groupings and strict descent exclude cycles, including
        # repeated deletion and creation. Compare the signed terms together
        # so a large unchanged group cannot hide a small improvement.
        if previous is not None and math.fsum(chain(terms, -previous)) >= 0:
            break
        y, previous = new, terms

    if exponent:
        y = np.ldexp(y, exponent)
    if origin:
        y = y + origin
    # A short bar can round onto the diagonal in the original coordinates.
    y = y[y[:, 0] != y[:, 1]]
    if not verbose:
        return y
    distances, groupings = zip(*(_match(y, d) for d in data))
    # An individual square or the sum can overflow even if the mean fits.
    scale = max(distances) or 1.0
    normalized = [d / scale for d in distances]
    return y, {
        "groupings": list(groupings),
        "energy": math.fsum(normalized) / len(data) * scale,
        "squared_energy": math.fsum(d * d for d in normalized) / len(data) * scale * scale,
        "nb_iter": nb_iter,
        "converged": converged,
    }
