# Copyright (c) 2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Check density matrices against explicit sums of occupied orbitals."""

from types import SimpleNamespace

from cclib.method.density import Density

import numpy


def test_density_occupied_orbitals():
    coefficients = numpy.arange(12, dtype=float).reshape(3, 4) / 10
    for homos in ([1], [1, 0], [1, -1]):
        orbitals = [coefficients, coefficients[::-1]][: len(homos)]
        data = SimpleNamespace(nbasis=4, mocoeffs=orbitals, homos=homos)
        method = Density(data)
        assert method.calculate()
        expected = numpy.zeros((len(homos), 4, 4))
        for spin, homo in enumerate(homos):
            for row in orbitals[spin][: homo + 1]:
                expected[spin] += numpy.outer(row, row)
        if len(homos) == 1:
            expected *= 2
        numpy.testing.assert_allclose(method.density, expected)
