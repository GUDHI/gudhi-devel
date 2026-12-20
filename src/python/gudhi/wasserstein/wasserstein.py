# This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
# See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
# Author(s):       Marc Glisse
#
# Copyright (C) 2026 Inria

__license__ = "MIT"

import numpy as np
from numpy.typing import ArrayLike

from .. import _wasserstein_ext


def _diagram(points):
    values = np.asarray(points, dtype=np.float64)
    if values.shape == (0,):
        return values.reshape(0, 2)
    if values.ndim != 2 or values.shape[1] != 2:
        raise ValueError("Expected a diagram of shape (n, 2)")
    return values


def _matching_norm(X, Y, x, y, pairs, order, internal_p):
    """Differentiate the cost of the selected matching, holding its indices fixed."""
    import eagerpy as ep

    if pairs is None:
        raise ValueError("An infinite Wasserstein distance has no gradient")

    i, j = pairs.T
    both = (i >= 0) & (j >= 0)
    a, b = i[both], j[both]
    # At zero length choose the zero subgradient. In particular avoid
    # differentiating sqrt(0) and never subtract two infinite endpoints.
    different = np.any(x[a] != y[b], axis=1)
    finite = np.isfinite(x[a])
    real = different & finite.all(axis=1)
    lengths = []
    if real.any():
        lengths.append((X[a[real]] - Y[b[real]]).norms.lp(internal_p, axis=1))
    for k in (0, 1):
        essential = different & ~finite[:, 1 - k]
        if essential.any():
            lengths.append((X[a[essential]][:, k] - Y[b[essential]][:, k]).abs())
    for tensor, data, deleted in ((X, x, i[j < 0]), (Y, y, j[i < 0])):
        off = deleted[data[deleted, 0] != data[deleted, 1]]
        if len(off):
            points = tensor[off]
            lengths.append((points[:, 1] - points[:, 0]) * (2 ** (1 / internal_p - 1)))
    # Empty slices keep both inputs connected even for two empty diagrams
    # or a diagram whose points all have zero cost.
    zero = X[:0].sum().raw + Y[:0].sum().raw
    return zero + ep.concatenate(lengths).norms.lp(order).raw if lengths else zero


def wasserstein_distance(
    X: ArrayLike,
    Y: ArrayLike,
    matching: bool = False,
    order: float = 1.0,
    internal_p: float = np.inf,
    enable_autodiff: bool = False,
    keep_essential_parts: bool = True,
    *,
    delta: float = 1e-8,
    return_bounds: bool = False,
    refine: bool = False,
):
    """Compute the Wasserstein distance between two persistence diagrams.

    By default, return an upper bound within a factor of ``1 + delta``
    of the true distance. Request a matching to see which points pair
    together or go to the diagonal.

    Parameters:
        X (array-like): First diagram of shape (n, 2). Each row is a
            (birth, death) pair with birth <= death.
        Y (array-like): Second diagram of shape (m, 2). Both diagrams
            may contain diagonal points and infinite endpoints.
        matching (bool): Append an array of pairs of input row indices.
            An index of -1 represents the diagonal. The matching costs
            at most the upper bound and may cost more than the minimum.
        order (float): Finite Wasserstein exponent at least 1.
        internal_p (float): Ground norm exponent at least 1, including positive infinity.
        enable_autodiff (bool): Use EagerPy to differentiate the cost of
            the selected matching on the input tensors. The gradient holds
            the pairs fixed and uses zero for coincident points. Either
            empty diagram may be given as ``[]``. Incompatible with
            ``return_bounds=True``.
        keep_essential_parts (bool): If false, omit points with infinite
            endpoints. Matching indices still refer to the original inputs.
        delta (float): Positive relative tolerance on the distance. For
            example, ``0.01`` allows up to 1% overestimation. With ``np.inf``
            there is no relative accuracy guarantee. Use ``return_bounds=True``
            to check the accuracy achieved.
        return_bounds (bool): Return both lower and upper distance bounds.
        refine (bool): Favor a low-cost matching from the start. The
            search can continue after reaching the requested accuracy.
            The same ``delta`` applies. This can take longer and guarantees
            neither an optimal matching nor an improvement over the default.

    Returns:
        The upper bound ``U``, or ``(L, U)`` with ``return_bounds=True``.
        For finite distances, ``L <= distance <= U``. For finite ``delta``,
        ``U <= (1 + delta) * L`` as well.
        With ``matching=True``, return ``(U, pairs)`` or ``(L, U, pairs)``.
        Incompatible counts of essential intervals give infinite distance
        and ``None`` for the matching.

        With ``enable_autodiff=True``, the distance is the matching cost
        recomputed in the tensor's dtype. Rounding in that dtype can put
        the value outside the distance bounds.

    Raises:
        ValueError: If a diagram or parameter is invalid, or the distance
            is infinite and differentiation was requested.
        RuntimeError: If the solver cannot establish the requested bounds.
            For a very small tolerance, try increasing ``delta``.

    """
    if enable_autodiff:
        if return_bounds:
            raise ValueError("enable_autodiff and return_bounds are incompatible")
        import eagerpy as ep

        def as_tensor(points, other):
            # For distance(X, []), keep the empty diagram on X's device
            # with X's dtype. EagerPy cannot wrap a Python list directly.
            if isinstance(points, (list, tuple)) and not points:
                points = other[:0] if hasattr(other, "shape") else np.empty((0, 2))
            return ep.astensor(points)

        X, Y = as_tensor(X, Y), as_tensor(Y, X)
        x, y = _diagram(X.numpy()), _diagram(Y.numpy())
    else:
        x, y = _diagram(X), _diagram(Y)

    a, b = x, y
    if not keep_essential_parts:
        if not (np.all(x[:, 0] <= x[:, 1]) and np.all(y[:, 0] <= y[:, 1])):
            raise ValueError("Expected birth <= death and no NaN")
        ix, iy = (np.flatnonzero(np.isfinite(d).all(axis=1)) for d in (x, y))
        a, b = x[ix], y[iy]
    result = _wasserstein_ext._wasserstein_distance(
        a,
        b,
        order,
        internal_p,
        delta,
        matching or enable_autodiff,
        "refine" if refine else "auto",
        return_bounds,
    )
    if not keep_essential_parts and (matching or enable_autodiff):
        for ids, original in zip(result[-1].T, (ix, iy)):
            real = ids >= 0
            ids[real] = original[ids[real]]
    if enable_autodiff:
        pairs = result[-1]
        value = _matching_norm(X, Y, x, y, pairs, order, internal_p)
        return (value, pairs) if matching else value
    return result
