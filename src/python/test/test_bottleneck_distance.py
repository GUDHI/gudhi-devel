""" This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
    Author(s):       Vincent Rouvreau

    Copyright (C) 2016 Inria

    Modification(s):
      - YYYY/MM Author: Description of the modification
"""


import pytest

import gudhi
import gudhi.hera


def test_basic_bottleneck():
    import numpy as np

    diag1 = np.array([[2.7, 3.7], [9.6, 14.0], [34.2, 34.974], [3.0, float("Inf")]])
    diag2 = np.array([[2.8, 4.45], [9.5, 14.1], [3.2, float("Inf")]])

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

    # Translating both diagrams along the diagonal should not affect the distance,
    # checks that negative numbers are not an issue
    diag1 = diag1 - 100
    diag2 = diag2 - 100

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

def test_basic_list_list_bottleneck():
    diag1 = [[2.7, 3.7], [9.6, 14.0], [34.2, 34.974], [3.0, float("Inf")]]
    diag2 = [[2.8, 4.45], [9.5, 14.1], [3.2, float("Inf")]]

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

def test_basic_list_tuple_bottleneck():
    diag1 = [(2.7, 3.7), (9.6, 14.0), (34.2, 34.974), (3.0, float("Inf"))]
    diag2 = [(2.8, 4.45), (9.5, 14.1), (3.2, float("Inf"))]

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

def test_basic_tuple_tuple_bottleneck():
    diag1 = ((2.7, 3.7), (9.6, 14.0), (34.2, 34.974), (3.0, float("Inf")))
    diag2 = ((2.8, 4.45), (9.5, 14.1), (3.2, float("Inf")))

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

def test_basic_tuple_list_bottleneck():
    diag1 = ([2.7, 3.7], [9.6, 14.0], [34.2, 34.974], [3.0, float("Inf")])
    diag2 = ([2.8, 4.45], [9.5, 14.1], [3.2, float("Inf")])

    assert gudhi.bottleneck_distance(diag1, diag2) == 0.75
    assert gudhi.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, abs=0.1)
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0) == 0.75
    assert gudhi.hera.bottleneck_distance(diag1, diag2, 0.1) == pytest.approx(0.75, rel=0.1)

def test_invalid_format_bottleneck():
    diag1 = [[], [], [], []]
    diag2 = []  #this one should be valid, as it can be an empty list of pairs

    with pytest.raises(TypeError):
        gudhi.bottleneck_distance(diag1, diag1)

    with pytest.raises(TypeError):
        gudhi.hera.bottleneck_distance(diag1, diag1, 0)

    assert gudhi.bottleneck_distance(diag2, diag2) == 0
    assert gudhi.hera.bottleneck_distance(diag2, diag2) == 0

    diag1 = [[2.7], [9.6, 14.0], [34.2, 34.974], [3.0, float("Inf")]]
    diag2 = [[2.8, 4.45], [9.5, 14.1, 5.7], [3.2, float("Inf")]]

    with pytest.raises(ValueError):
        gudhi.bottleneck_distance(diag1, diag1)

    with pytest.raises(ValueError):
        gudhi.hera.bottleneck_distance(diag1, diag1, 0)

    with pytest.raises(ValueError):
        gudhi.bottleneck_distance(diag2, diag2)

    with pytest.raises(ValueError):
        gudhi.hera.bottleneck_distance(diag2, diag2, 0)

    import numpy as np

    diag1 = np.array([[2.7], [9.6], [34.2], [3.0]])
    diag2 = np.array([[2.8, 4.45, 5.7], [9.5, 14.1, 5.7], [3.2, float("Inf"), 5.7]])

    with pytest.raises(TypeError):
        gudhi.bottleneck_distance(diag1, diag1)

    with pytest.raises(TypeError):
        gudhi.hera.bottleneck_distance(diag1, diag1, 0)

    with pytest.raises(TypeError):
        gudhi.bottleneck_distance(diag2, diag2)

    with pytest.raises(TypeError):
        gudhi.hera.bottleneck_distance(diag2, diag2, 0)


def test_native_bottleneck_rounding():
    # The rounded difference fits in the closed ball even though
    # 1 - (1 - 0.3) is greater than 0.3. Force a split in the search tree.
    a = [(1., 101. * i) for i in range(1, 12)]
    b = [(0.3, y) for _, y in a]
    for e in (0, None):
        assert gudhi.bottleneck_distance(a, b, e) == gudhi.bottleneck_distance(b, a, e) == 0.7


def test_native_bottleneck_tolerances():
    import math
    import sys

    distance = gudhi.bottleneck_distance
    a = [(0., 13.), (100., 116.)]
    b = [(6., 7.), (100., 116.)]
    assert distance(a, b, delta=0) == distance(a, b, 0) == 6.
    for e, delta in [(None, 0.01), (0., 0.1), (1., 0.01), (1., None)]:
        for x, y in [(a, b), (b, a)]:
            answer = distance(x, y, e, delta=delta)
            assert abs(answer - 6.) <= (e or 0.) + (delta or 0.) * min(answer, 6.) + 1e-14

    assert distance(a, a[::-1], delta=0.1) == 0.
    assert distance(a, [(2., math.inf)], delta=0.1) == math.inf
    tiny = [(0., sys.float_info.min)]
    assert distance(tiny, []) == 0.
    for delta in (0., 0.01):
        assert distance(tiny, [], delta=delta) == sys.float_info.min / 2

    with pytest.raises(TypeError):
        distance(a, b, 0., 0.01)
    for invalid in (-0.01, math.nan, math.inf):
        with pytest.raises(ValueError):
            distance(a, b, delta=invalid)
        with pytest.raises(ValueError):
            distance(a, b, e=invalid)


def test_native_bottleneck_pair():
    import math
    import sys

    import numpy as np

    distance = gudhi.bottleneck_distance
    a = np.array([[0., 10.], [1., 1.]])[::-1]
    b = [(5., 6.), (2., 2.), (1., 10.)]
    assert distance(a, b, return_pair=True) == (1., (1, 2))
    assert distance(a.astype(np.float32), np.asarray(b, dtype=">f8"), return_pair=True) == (1., (1, 2))
    assert distance(b, a, 0, delta=0, return_pair=True) == (1., (2, 1))
    assert distance(a, [], return_pair=True) == (5., (1, -1))
    assert distance([], a, return_pair=True) == (5., (-1, 1))
    assert distance([], [], return_pair=True) == (0., None)
    assert distance(a, a, return_pair=True) == (0., None)
    assert distance(a, [(2., math.inf)], return_pair=True) == (math.inf, None)
    assert distance([(0., sys.float_info.min)], [], return_pair=True) == (sys.float_info.min / 2, (0, -1))

    # Tied edges may give different answers in the two directions.
    d, pair = distance([(0., 2.)], [(1., 3.)], return_pair=True)
    assert d == 1.
    assert pair in [(0, 0), (0, -1), (-1, 0)]
    for kwargs in ({"e": 0.1}, {"delta": 0.1}, {"e": 0., "delta": 0.1}, {"e": sys.float_info.min}):
        with pytest.raises(ValueError):
            distance(a, b, return_pair=True, **kwargs)
