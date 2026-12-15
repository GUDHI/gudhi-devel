""" This file is part of the Gudhi Library - https://gudhi.inria.fr/ - which is released under MIT.
    See file LICENSE or go to https://gudhi.inria.fr/licensing/ for full license details.
    Author(s):       Marc Glisse, Martin Royer, Manuel Soriano Trigueros, Wojtek Reise, Vincent Rouvreau

    Copyright (C) 2019 Inria, Copyright (C) 2022 Institute of Science and Technology Austria

    Modification(s):
      - 2026/10 Cherith1222: Test PersistenceImage weight coordinates
      - 2025/09 Vincent Rouvreau: test_bottleneck_distance_exceptions and complete metrics_dict tests
      - 2024/08 Vincent Rouvreau: Test PersistenceLengths
      - 2022/11 Wojtek Reise: Test Kernels
      - 2022/06 Wojtek Reise: Test Landscape and Silhouette
      - 2022/02 Manuel Soriano Trigueros: Test Entropy
      - 2020/07 Martin Royer: Test Atol
      - YYYY/MM Author: Description of the modification
"""

import os
import sys
import matplotlib.pyplot as plt
import numpy as np
import pytest
import random

from sklearn.cluster import KMeans

# Vectorization
from gudhi.representations import (
    Landscape,
    Silhouette,
    BettiCurve,
    ComplexPolynomial,
    TopologicalVector,
    PersistenceImage,
    Entropy,
    PersistenceLengths,
)

# Preprocessing
from gudhi.representations import (
    BirthPersistenceTransform,
    Clamping,
    DiagramScaler,
    Padding,
    ProminentPoints,
    DiagramSelector,
    DimensionSelector,
)

# Kernel
from gudhi.representations import (
    PersistenceWeightedGaussianKernel,
    PersistenceScaleSpaceKernel,
    SlicedWassersteinDistance,
    SlicedWassersteinKernel,
    PersistenceFisherKernel,
    WassersteinDistance,
)


from gudhi.representations.vector_methods import Atol
from gudhi.representations.metrics import *
from gudhi.representations.kernel_methods import *


def test_representations_examples():
    # Disable graphics for testing purposes
    plt.show = lambda: None
    here = os.path.dirname(os.path.realpath(__file__))
    sys.path.append(here + "/../example")
    import diagram_vectorizations_distances_kernels

    return None


def _n_diags(n):
    l = []
    for _ in range(n):
        a = np.random.rand(50, 2)
        a[:, 1] += a[:, 0]  # So that y >= x
        l.append(a)
    return l


metrics_dict = {  # (class, metric_kwargs, tolerance_pytest_approx)
    "bottleneck": (
        BottleneckDistance(e=0.00001),
        dict(e=0.00001),
        dict(abs=1e-5)),
    "gudhi_bottleneck": (
        BottleneckDistance(mode='gudhi', e=0.00001),
        dict(e=0.00001),
        dict(abs=1e-5)),
    "hera_bottleneck": (
        BottleneckDistance(mode='hera', delta=0.00001), 
        dict(delta=0.00001), 
        dict(abs=1e-5),
    ),
    "wasserstein": (
        WassersteinDistance(order=2, internal_p=2, n_jobs=4),
        dict(order=2, internal_p=2, n_jobs=4),
        dict(rel=1e-3),
    ),
    "hera_wasserstein": (
        WassersteinDistance(order=2, internal_p=2, mode="hera", n_jobs=4),
        dict(order=2, internal_p=2, n_jobs=4),
        dict(rel=1e-3),
    ),
    "pot_wasserstein": (
        WassersteinDistance(order=2, internal_p=2, mode="pot", n_jobs=4),
        dict(order=2, internal_p=2, n_jobs=4),
        dict(rel=1e-3),
    ),
    "sliced_wasserstein": (
        SlicedWassersteinDistance(num_directions=100, n_jobs=4),
        dict(num_directions=100),
        dict(rel=1e-3),
    ),
    "persistence_fisher": (
        PersistenceFisherDistance(bandwidth=1.0, n_jobs=4),
        dict(bandwidth=1.0, n_jobs=4),
        dict(abs=1e-5),
    ),
}


def test_distance_transform_consistency():
    l1 = _n_diags(9)
    l1b = l1.copy()
    for metricName, (metricClass, metricParams, tolerance) in metrics_dict.items():
        print(f"{metricName=} {metricParams=} {tolerance=}")
        d1 = pairwise_persistence_diagram_distances(l1, metric=metricName, **metricParams)
        d2 = metricClass.fit_transform(l1)
        print("d1 vs d2")
        assert d1 == pytest.approx(d2)
        d3 = pairwise_persistence_diagram_distances(l1, l1b, metric=metricName, **metricParams)
        print("d3 vs d2")
        assert d3 == pytest.approx(d2, **tolerance)  # Because of 0 entries (on the diagonal)
        d4 = metricClass.fit(l1).transform(l1b)
        print("d4 vs d2")
        assert d4 == pytest.approx(d2, **tolerance)


kernel_dict = {
    "sliced_wasserstein": (
        SlicedWassersteinKernel(num_directions=10, bandwidth=4.0, n_jobs=4),
        dict(num_directions=10),
        dict(rel=1e-3),
    ),
    "persistence_fisher": (
        PersistenceFisherKernel(bandwidth_fisher=3.0, bandwidth=1.0),
        dict(bandwidth=3.0),  # corresponds to bandwidth_fisher in the kernel class
        dict(rel=1e-3),
    ),
    "persistence_weighted_gaussian": (
        PersistenceWeightedGaussianKernel(bandwidth=4.0, weight=lambda x: x[1] - x[0]),
        dict(bandwidth=4.0, weight=lambda x: x[1] - x[0]),
        dict(rel=1e-3),
    ),
    "persistence_scale_space": (
        PersistenceScaleSpaceKernel(bandwidth=4.0),
        dict(bandwidth=4.0),
        dict(rel=1e-3),
    ),
}


def test_kernel_from_distance():
    l1, l2 = _n_diags(9), _n_diags(11)
    for kernelName in ["sliced_wasserstein", "persistence_fisher"]:
        kernelClass, kernelParams, tolerance = kernel_dict[kernelName]
        f1 = kernelClass.fit_transform(l1)
        d1 = pairwise_persistence_diagram_distances(l1, metric=kernelName, **kernelParams)
        assert np.exp(-d1 / kernelClass.bandwidth == pytest.approx(f1, **tolerance))


def test_kernel_distance_consistency():
    l1, l2 = _n_diags(9), _n_diags(11)
    for kernelName, (kernelClass, kernelParams, tolerance) in kernel_dict.items():
        _ = kernelClass.fit(l1)
        f2 = kernelClass.transform(l2)
        f12 = np.array([[kernelClass(l1_, l2_) for l1_ in l1] for l2_ in l2])
        assert f12 == pytest.approx(f2, **tolerance)


def test_sliced_wasserstein_distance_value():
    diag1 = np.array([[0.0, 1.0], [0.0, 2.0]])
    diag2 = np.array([[1.0, 0.0]])
    SWD = SlicedWassersteinDistance(num_directions=2)
    distance = SWD(diag1, diag2)
    assert distance == pytest.approx(2.0, abs=1e-8)


# Test sorted values as points order can be inverted, and sorted test is not documentation-friendly
# Note the test below must be up to date with the Atol class documentation
def test_atol_doc():
    a = np.array([[1, 2, 4], [1, 4, 0], [1, 0, 4]])
    b = np.array([[4, 2, 0], [4, 4, 0], [4, 0, 2]])
    c = np.array([[3, 2, -1], [1, 2, -1]])

    atol_vectoriser = Atol(quantiser=KMeans(n_clusters=2, random_state=202006, n_init=10))
    # Atol will do
    # X = np.concatenate([a,b,c])
    # kmeans = KMeans(n_clusters=2, random_state=202006, n_init=10).fit(X)
    # kmeans.labels_ will be : array([1, 0, 1, 0, 0, 1, 0, 0])
    first_cluster = np.asarray([a[0], a[2], b[2]])
    second_cluster = np.asarray([a[1], b[0], b[1], c[0], c[1]])

    # Check the center of the first_cluster and second_cluster are in Atol centers
    centers = atol_vectoriser.fit(X=[a, b, c]).centers
    np.isclose(centers, first_cluster.mean(axis=0)).all(1).any()
    np.isclose(centers, second_cluster.mean(axis=0)).all(1).any()

    vectorization = atol_vectoriser.transform(X=[a, b, c])
    assert np.allclose(vectorization[0], atol_vectoriser(a))
    assert np.allclose(vectorization[1], atol_vectoriser(b))
    assert np.allclose(vectorization[2], atol_vectoriser(c))


def test_dummy_atol():
    a = np.array([[1, 2, 4], [1, 4, 0], [1, 0, 4]])
    b = np.array([[4, 2, 0], [4, 4, 0], [4, 0, 2]])
    c = np.array([[3, 2, -1], [1, 2, -1]])

    for weighting_method in ["cloud", "iidproba"]:
        for contrast in ["gaussian", "laplacian", "indicator"]:
            atol_vectoriser = Atol(
                quantiser=KMeans(n_clusters=1, random_state=202006, n_init=10),
                weighting_method=weighting_method,
                contrast=contrast,
            )
            atol_vectoriser.fit([a, b, c])
            atol_vectoriser(a)
            atol_vectoriser.transform(X=[a, b, c])


from gudhi.representations.vector_methods import BettiCurve


def test_infinity():
    a = np.array([[1.0, 8.0], [2.0, np.inf], [3.0, 4.0]])
    c = BettiCurve(20, [0.0, 10.0])(a)
    assert c[1] == 0
    assert c[7] == 3
    assert c[9] == 2


def test_preprocessing_empty_diagrams():
    empty_diag = np.empty(shape=[0, 2])
    assert not np.any(BirthPersistenceTransform()(empty_diag))
    assert not np.any(Clamping().fit_transform(empty_diag))
    assert not np.any(DiagramScaler()(empty_diag))
    assert not np.any(Padding()(empty_diag))
    assert not np.any(ProminentPoints()(empty_diag))
    assert not np.any(DiagramSelector()(empty_diag))


def pow(n):
    return lambda x: np.power(x[1] - x[0], n)


def test_vectorization_empty_diagrams():
    empty_diag = np.empty(shape=[0, 2])
    random_resolution = random.randint(50, 100) * 10  # between 500 and 1000
    print("resolution = ", random_resolution)
    lsc = Landscape(resolution=random_resolution)(empty_diag)
    assert not np.any(lsc)
    assert lsc.shape[0] % random_resolution == 0
    slt = Silhouette(resolution=random_resolution, weight=pow(2))(empty_diag)
    assert not np.any(slt)
    assert slt.shape[0] == random_resolution
    btc = BettiCurve(resolution=random_resolution)(empty_diag)
    assert not np.any(btc)
    assert btc.shape[0] == random_resolution
    cpp = ComplexPolynomial(threshold=random_resolution, polynomial_type="T")(empty_diag)
    assert not np.any(cpp)
    assert cpp.shape[0] == random_resolution
    tpv = TopologicalVector(threshold=random_resolution)(empty_diag)
    assert tpv.shape[0] == random_resolution
    assert not np.any(tpv)
    prmg = PersistenceImage(resolution=[random_resolution, random_resolution])(empty_diag)
    assert not np.any(prmg)
    assert prmg.shape[0] == random_resolution * random_resolution
    sce = Entropy(mode="scalar", resolution=random_resolution)(empty_diag)
    assert not np.any(sce)
    assert sce.shape[0] == 1
    scv = Entropy(mode="vector", normalized=False, resolution=random_resolution)(empty_diag)
    assert not np.any(scv)
    assert scv.shape[0] == random_resolution


def test_entropy_miscalculation():
    diag_ex = np.array([[0.0, 1.0], [0.0, 1.0], [0.0, 2.0]])

    def pe(pd):
        l = pd[:, 1] - pd[:, 0]
        l = l / sum(l)
        return -np.dot(l, np.log(l))

    sce = Entropy(mode="scalar")
    assert [[pe(diag_ex)]] == sce.fit_transform([diag_ex])
    sce = Entropy(mode="vector", resolution=4, normalized=False, keep_endpoints=True)
    pef = [
        -1 / 4 * np.log(1 / 4) - 1 / 4 * np.log(1 / 4) - 1 / 2 * np.log(1 / 2),
        -1 / 4 * np.log(1 / 4) - 1 / 4 * np.log(1 / 4) - 1 / 2 * np.log(1 / 2),
        -1 / 2 * np.log(1 / 2),
        0.0,
    ]
    assert all(([pef] == sce.fit_transform([diag_ex]))[0])
    sce = Entropy(mode="vector", resolution=4, normalized=True)
    pefN = (sce.fit_transform([diag_ex]))[0]
    area = np.linalg.norm(pefN, ord=1)
    assert area == pytest.approx(1)


def test_bottleneck_distance_deprecated_argument():
    empty_diag = np.empty(shape=[0, 2])
    with pytest.warns(DeprecationWarning):
        bdist = BottleneckDistance(epsilon=.001)
        assert bdist.epsilon == .001
        assert bdist.e is None
        assert bdist(empty_diag, empty_diag) == 0.0

def test_kernel_empty_diagrams():
    empty_diag = np.empty(shape=[0, 2])
    assert SlicedWassersteinDistance(num_directions=100)(empty_diag, empty_diag) == 0.0
    assert SlicedWassersteinKernel(num_directions=100, bandwidth=1.0)(empty_diag, empty_diag) == 1.0
    assert WassersteinDistance(mode="hera", delta=0.0001)(empty_diag, empty_diag) == 0.0
    assert WassersteinDistance(mode="pot")(empty_diag, empty_diag) == 0.0
    assert BottleneckDistance(e=0.001)(empty_diag, empty_diag) == 0.0
    assert BottleneckDistance()(empty_diag, empty_diag) == 0.0


#    PersistenceWeightedGaussianKernel(bandwidth=1., kernel_approx=None, weight=arctan(1.,1.))(empty_diag, empty_diag)
#    PersistenceWeightedGaussianKernel(kernel_approx=RBFSampler(gamma=1./2, n_components=100000).fit(np.ones([1,2])), weight=arctan(1.,1.))(empty_diag, empty_diag)
#    PersistenceScaleSpaceKernel(bandwidth=1.)(empty_diag, empty_diag)
#    PersistenceScaleSpaceKernel(kernel_approx=RBFSampler(gamma=1./2, n_components=100000).fit(np.ones([1,2])))(empty_diag, empty_diag)
#    PersistenceFisherKernel(bandwidth_fisher=1., bandwidth=1.)(empty_diag, empty_diag)
#    PersistenceFisherKernel(bandwidth_fisher=1., bandwidth=1., kernel_approx=RBFSampler(gamma=1./2, n_components=100000).fit(np.ones([1,2])))(empty_diag, empty_diag)


@pytest.mark.parametrize("kernel_class", [PersistenceWeightedGaussianKernel, PersistenceScaleSpaceKernel])
@pytest.mark.parametrize("approximate", [False, True])
def test_gaussian_kernels_with_empty_diagrams(kernel_class, approximate):
    from sklearn.kernel_approximation import RBFSampler

    empty = np.empty((0, 2))
    nonempty = np.array([[0.0, 1.0]])
    kernel_approx = RBFSampler(n_components=16, random_state=0).fit(nonempty) if approximate else None
    kernel = kernel_class(kernel_approx=kernel_approx)

    nonempty_value = kernel(nonempty, nonempty)
    assert nonempty_value > 0.0
    assert kernel(empty, empty) == 0.0
    assert kernel(empty, nonempty) == 0.0
    assert kernel(nonempty, empty) == 0.0

    matrix = kernel.fit([nonempty, empty, nonempty]).transform([empty, nonempty])
    np.testing.assert_allclose(matrix, [[0.0, 0.0, 0.0], [nonempty_value, 0.0, nonempty_value]])


def test_silhouette_permutation_invariance():
    dgm = _n_diags(1)[0]
    dgm_permuted = dgm[np.random.permutation(dgm.shape[0]).astype(int)]
    random_resolution = random.randint(50, 100) * 10
    slt = Silhouette(resolution=random_resolution, weight=pow(2))

    assert np.all(np.isclose(slt(dgm), slt(dgm_permuted)))


def test_silhouette_multiplication_invariance():
    dgm = _n_diags(1)[0]
    n_repetitions = np.random.randint(2, high=10)
    dgm_augmented = np.repeat(dgm, repeats=n_repetitions, axis=0)

    random_resolution = random.randint(50, 100) * 10
    slt = Silhouette(resolution=random_resolution, weight=pow(2))
    assert np.all(np.isclose(slt(dgm), slt(dgm_augmented)))


def test_silhouette_numeric():
    dgm = np.array([[2.0, 3.0], [5.0, 6.0]])
    slt = Silhouette(resolution=9, weight=pow(1), sample_range=[2.0, 6.0])
    # slt.fit([dgm])
    # x_values = array([2., 2.5, 3., 3.5, 4., 4.5, 5., 5.5, 6.])

    expected_silhouette = np.array([0.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5, 0.0]) / np.sqrt(2)
    output_silhouette = slt(dgm)
    assert np.all(np.isclose(output_silhouette, expected_silhouette))


def test_landscape_small_persistence_invariance():
    dgm = np.array([[2.0, 6.0], [2.0, 5.0], [3.0, 7.0]])
    small_persistence_pts = np.random.rand(10, 2)
    small_persistence_pts[:, 1] += small_persistence_pts[:, 0]
    small_persistence_pts += np.min(dgm)
    dgm_augmented = np.concatenate([dgm, small_persistence_pts], axis=0)

    lds = Landscape(num_landscapes=2, resolution=5)
    lds_dgm, lds_dgm_augmented = lds(dgm), lds(dgm_augmented)

    assert np.all(np.isclose(lds_dgm, lds_dgm_augmented))


def test_landscape_numeric():
    dgm = np.array([[2.0, 6.0], [3.0, 5.0]])
    lds_ref = np.array(
        [
            0.0,
            0.5,
            1.0,
            1.5,
            2.0,
            1.5,
            1.0,
            0.5,
            0.0,  # tent of [2, 6]
            0.0,
            0.0,
            0.0,
            0.5,
            1.0,
            0.5,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        ]
    )
    lds_ref *= np.sqrt(2)
    lds = Landscape(num_landscapes=4, resolution=9, sample_range=[2.0, 6.0])
    lds_dgm = lds(dgm)
    assert np.all(np.isclose(lds_dgm, lds_ref))


def test_landscape_nan_range():
    dgm = np.array([[2.0, 6.0], [3.0, 5.0]])
    lds = Landscape(num_landscapes=2, resolution=9, sample_range=[np.nan, 6.0])
    lds_dgm = lds.fit([dgm])
    assert lds.sample_range_fixed_[0] == 2 and lds.sample_range_fixed_[1] == 6
    assert lds.new_resolution_ == 10


def test_endpoints():
    diags = [np.array([[2.0, 3.0]])]
    for vec in [Landscape(), Silhouette(), BettiCurve(), Entropy(mode="vector")]:
        vec.fit(diags)
        assert vec.grid_[0] > 2 and vec.grid_[-1] < 3
    for vec in [
        Landscape(keep_endpoints=True),
        Silhouette(keep_endpoints=True),
        BettiCurve(keep_endpoints=True),
        Entropy(mode="vector", keep_endpoints=True),
    ]:
        vec.fit(diags)
        assert vec.grid_[0] == 2 and vec.grid_[-1] == 3
    vec = BettiCurve(resolution=None)
    vec.fit(diags)
    assert np.equal(vec.grid_, [-np.inf, 2.0, 3.0]).all()


def test_get_params():
    for vec in [Landscape(), Silhouette(), BettiCurve(), Entropy(mode="vector")]:
        vec.get_params()


def test_persistence_lengths():
    diag = np.array([[3.0, 5.0], [0, np.inf], [4.0, 4.0], [2.0, 6.0]])
    for nl in range(1, 6):
        pl = PersistenceLengths(num_lengths=nl)(diag)
        # test the result is sorted
        assert np.all(sorted(pl, reverse=True) == pl)
        if len(pl) > 0:
            assert np.isinf(pl[0])
        for idx in range(len(pl)):
            if idx >= len(diag):
                # test it is filled with zeros when going further the input
                assert pl[idx] == 0.0
    with pytest.raises(ValueError):
        pl = PersistenceLengths(num_lengths=0)(diag)


def test_base_estimator():
    # For GridSearchCV cf. https://scikit-learn.org/stable/modules/generated/sklearn.base.BaseEstimator.html
    for estimator in [
        # kernel_methods
        SlicedWassersteinKernel,
        PersistenceWeightedGaussianKernel,
        PersistenceScaleSpaceKernel,
        PersistenceFisherKernel,
        # metrics
        SlicedWassersteinDistance,
        BottleneckDistance,
        PersistenceFisherDistance,
        WassersteinDistance,
        # preprocessing
        Clamping,
        BirthPersistenceTransform,
        DiagramScaler,
        Padding,
        ProminentPoints,
        DiagramSelector,
        DimensionSelector,
        # vector_methods
        PersistenceImage,
        Landscape,
        Silhouette,
        BettiCurve,
        Entropy,
        TopologicalVector,
        ComplexPolynomial,
        Atol,
        PersistenceLengths,
        ]:
        estimator().get_params()


def test_persistence_image_weight_receives_birth_persistence():
    diagram = np.array([[1.0, 4.0]])
    seen = []

    def weight(point):
        seen.append(np.array(point, dtype=float, copy=True))
        return 1.0

    PersistenceImage(
        bandwidth=1.0,
        weight=weight,
        resolution=[2, 2],
        im_range=[0.0, 2.0, 0.0, 4.0],
    ).fit_transform([diagram])

    assert len(seen) == 1
    np.testing.assert_allclose(seen[0], [1.0, 3.0])


def test_bottleneck_distance_exceptions():
    empty_diag = np.empty(shape=[0, 2])
    with pytest.raises(ValueError):
        # Test exception for fit method
        bdist = BottleneckDistance(mode="hera", e=0.001)
        _ = bdist.fit_transform(empty_diag, empty_diag)
    with pytest.raises(ValueError):
        # Test exception for __call__ method
        _ = BottleneckDistance(mode="hera", e=0.001)(empty_diag, empty_diag)
    with pytest.raises(ValueError):
        # Test exception for fit method
        bdist = BottleneckDistance(mode="gudhi", delta=0.001)
        _ = bdist.fit_transform(empty_diag, empty_diag)
    with pytest.raises(ValueError):
        bdist = BottleneckDistance(mode="gudhi", delta=0.001)
        _ = bdist(empty_diag, empty_diag)
    with pytest.raises(ValueError):
        # Test exception for fit method
        bdist = BottleneckDistance(mode="some_weird_value")
        _ = bdist.fit_transform(empty_diag, empty_diag)
    with pytest.raises(ValueError):
        bdist = BottleneckDistance(mode="some_weird_value")
        _ = bdist(empty_diag, empty_diag)


def test_herabottleneck_distance_call():
    l1 = _n_diags(9)
    l1b = l1.copy()

    bd = BottleneckDistance(mode="hera", delta=0.001)
    d1 = [bd(l1_value, l1b_value) for l1_value, l1b_value in zip(l1, l1b)]
    np.allclose(d1, 0.0, atol=1.0e-5)


def test_pairwise_persistence_diagram_distances_custom_function():
    l1 = _n_diags(9)
    l1b = l1.copy()

    # Dummy function that returns sum(Y-X)
    def minus(X, Y, **kwargs):
        return np.sum(np.array(Y) - np.array(X))

    d2 = pairwise_persistence_diagram_distances(l1, l1b, metric=minus)
