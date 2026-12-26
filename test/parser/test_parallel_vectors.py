import numpy as np

from cclib.parser.utils import _get_rmat_from_vecs


def test_parallel_vectors():
    a = np.array([1., 2., 3.])
    for b in (a, -a):
        rotation = _get_rmat_from_vecs(a, b)
        np.testing.assert_allclose(rotation @ a, b, atol=1e-12)
        np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.linalg.det(rotation), 1)
