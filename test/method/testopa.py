# Copyright (c) 2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Test the OPA method in cclib"""

import logging
import sys

from cclib.method import OPA
from cclib.parser import ADF

import numpy


sys.path.insert(1, "..")

from ..test_data import getdatafile


class OPATest:
    def test_opa_fonames(self) -> None:
        """Fragments should come from fonames when there are no aonames."""

        data, logfile = getdatafile(ADF, "basicADF2007.01", ["dvb_sp.adfout"])
        assert not hasattr(data, "aonames")

        opa = OPA(data)
        opa.logger.setLevel(logging.ERROR)
        opa.calculate()

        fragments = [name.split("_")[0] for name in data.fonames]
        unique = list(dict.fromkeys(fragments))
        a, b = ([i for i, f in enumerate(fragments) if f == unique[k]] for k in (0, 1))

        coeffs = data.mocoeffs[0]
        expected = 2 * numpy.einsum(
            "ia,ib,ab->i", coeffs[:, a], coeffs[:, b], data.fooverlaps[numpy.ix_(a, b)]
        )

        nfrag = len(unique)
        assert opa.results[0].shape == (len(coeffs), nfrag, nfrag)
        numpy.testing.assert_allclose(opa.results[0][:, 0, 1], expected)
        numpy.testing.assert_allclose(opa.results[0][:, 1, 0], expected)
