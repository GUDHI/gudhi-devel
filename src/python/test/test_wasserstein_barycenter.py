"""This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
Author(s):       Theo Lacombe

Copyright (C) 2019 Inria

Modification(s):
  - YYYY/MM Author: Description of the modification
"""

import numpy as np
import warnings

from gudhi.wasserstein.barycenter import lagrangian_barycenter


def test_lagrangian_barycenter():

    dg1 = np.array([[0.2, 0.5]])
    dg2 = np.array([[0.2, 0.7]])
    dg3 = np.array([[0.3, 0.6], [0.7, 0.8], [0.2, 0.3]])
    dg4 = np.array([])
    dg5 = np.array([])
    dg6 = np.array([])
    res = np.array([[0.27916667, 0.55416667], [0.7375, 0.7625], [0.2375, 0.2625]])

    dg7 = np.array(
        [
            [0.1, 0.15],
            [0.1, 0.7],
            [0.2, 0.22],
            [0.55, 0.84],
            [0.11, 0.91],
            [0.61, 0.75],
            [0.33, 0.46],
            [0.12, 0.41],
            [0.32, 0.48],
        ]
    )
    dg8 = np.array([[0.0, 4.0], [4, 8]])

    # error crit.
    eps = 1e-7

    assert (
        np.linalg.norm(
            lagrangian_barycenter(pdiagset=[dg1, dg2, dg3, dg4], init=3, verbose=False) - res
        )
        < eps
    )
    assert np.array_equal(
        lagrangian_barycenter(pdiagset=[dg4, dg5, dg6], verbose=False),
        np.empty(shape=(0, 2)),
    )
    assert np.linalg.norm(lagrangian_barycenter(pdiagset=[dg7], verbose=False) - dg7) < eps
    Y, log = lagrangian_barycenter(pdiagset=[dg4, dg8], verbose=True)
    assert np.linalg.norm(Y - np.array([[1, 3], [5, 7]])) < eps
    assert np.abs(log["energy"] - 2) < eps
    assert np.array_equal(log["groupings"][0], np.array([[0, -1], [1, -1]]))
    assert np.array_equal(log["groupings"][1], np.array([[0, 0], [1, 1]]))
    assert (
        np.linalg.norm(
            lagrangian_barycenter(
                pdiagset=[dg8, dg4],
                init=np.array([[0.2, 0.6], [0.5, 0.7]]),
                verbose=False,
            )
            - np.array([[1, 3], [5, 7]])
        )
        < eps
    )
    with warnings.catch_warnings(record=True) as w:
        assert lagrangian_barycenter(pdiagset=[]) is None
        assert issubclass(w[0].category, UserWarning)


def test_barycenter_log_and_indices():
    a = [[0.0, 0.0], [0.0, 4.0], [3.0, 3.0], [4.0, 8.0]]
    y, log = lagrangian_barycenter([a, []], init=1, verbose=True)
    assert np.array_equal(y, [[1.0, 3.0], [5.0, 7.0]])
    assert log["converged"]
    assert log["energy"] == 2.0
    assert log["squared_energy"] == 4.0
    assert set(map(tuple, log["groupings"][0])) == {(-1, 0), (0, 1), (-1, 2), (1, 3)}
    assert set(map(tuple, log["groupings"][1])) == {(0, -1), (1, -1)}


def test_barycenter_rejects_cycle(monkeypatch):
    from gudhi.wasserstein import barycenter

    # Delete one center and create two, then merge them and repeat.
    calls = 0

    def cycle(y, d):
        nonlocal calls
        calls += 1
        assert calls <= 8
        pairs = [[0, -1], [-1, 0]] if len(y) == 1 else [[0, 0], [1, -1]]
        return 0.0, np.array(pairs)

    monkeypatch.setattr(barycenter, "_match", cycle)
    y, log = lagrangian_barycenter([[[0.0, 2.0]], [[0.25, 2.25]]], init=0, verbose=True)
    assert np.array_equal(y, [[0.125, 2.125]])
    assert not log["converged"]
    assert log["nb_iter"] == 3


def test_barycenter_scales_and_duplicates():
    import pytest

    point = np.array([[0.1, 0.2]])
    y, log = lagrangian_barycenter([point] * 3, init=0, verbose=True)
    assert np.array_equal(y, point)
    assert log["energy"] == log["squared_energy"] == 0

    # One squared distance overflows, but the mean is 3 * h^2 / 32.
    h = 2.0**513
    _, log = lagrangian_barycenter([[[0.0, h]], [], [], []], init=1, verbose=True)
    assert log["squared_energy"] == pytest.approx(3 * 2.0**1021)

    for scale in (2.0**-700, 1.0, 2.0**700):
        a = np.array([[0.0, 4.0], [0.0, 4.0]]) * scale
        y = lagrangian_barycenter([a, []], init=0)
        assert np.array_equal(y / scale, [[1.0, 3.0], [1.0, 3.0]])
    for bad in ([[0.0, np.inf]], [[2.0, 1.0]], [[np.nan, 0.0]], [0.0, 2.0]):
        with pytest.raises(ValueError):
            lagrangian_barycenter([bad])


def test_barycenter_mixed_scales():
    # One large contribution must not conceal improvements in small groups.
    data = [d for seed in (6, 7) for d in np.sort(np.random.default_rng(seed).random((2, 100, 2)))]
    large = [np.vstack([d, [(10 + i) * 1.0e10, (100 + i) * 1.0e10]]) for i, d in enumerate(data)]
    small = lagrangian_barycenter(data, init=0)
    y, log = lagrangian_barycenter(large, init=0, verbose=True)
    assert log["converged"]
    assert np.array_equal(y[y[:, 0] > 1.0e5], [[11.5e10, 101.5e10]])

    def ordered(d):
        return d[np.lexsort(d.T)]

    assert np.array_equal(ordered(y[y[:, 0] < 1.0e5]), ordered(small))


def test_barycenter_large_offset():
    # Each bar forms its own group. Rounding the first center to the
    # diagonal during iteration would repeatedly remove and recreate it.
    offset = 2.0**51
    for sign in (-1, 1):

        def translated(a, b):
            return np.sort(sign * (offset + np.array([[a, b]])))

        data = [translated(0, 1), translated(0, 4), []]
        y, log = lagrangian_barycenter(data, init=0, verbose=True)
        assert log["converged"]
        assert np.array_equal(y, translated(1.5, 2.5))
        assert set(map(tuple, log["groupings"][0])) == {(0, -1), (-1, 0)}
