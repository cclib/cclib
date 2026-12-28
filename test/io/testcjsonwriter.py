# Copyright (c) 2025-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Unit tests for the CJSON writer."""

import json
import os
from math import sqrt

import cclib


__filedir__ = os.path.dirname(__file__)
__filepath__ = os.path.realpath(__filedir__)
__datadir__ = os.path.join(__filepath__, "..", "..")


class CJSONWriterTest:
    """Unit tests for the CJSON writer."""

    def test_init(self) -> None:
        """Does the class initialize correctly?"""
        fpath = os.path.join(__datadir__, "data/ADF/basicADF2007.01/dvb_gopt.adfout")
        data = cclib.io.ccread(fpath)
        cjson = cclib.io.cjsonwriter.CJSON(data)

        # The object should keep the ccData instance passed to its constructor.
        assert cjson.ccdata == data

    def test_cjson_generation(self) -> None:
        """Does the CJSON format get generated properly?"""
        fpath = os.path.join(__datadir__, "data/ADF/basicADF2007.01/NH3.adfout")
        data = cclib.io.ccread(fpath)

        cjson = cclib.io.cjsonwriter.CJSON(data).generate_repr()

        # The data available in the cjson and ccdata objects should be equal.
        json_data = json.loads(cjson)
        number_of_atoms = json_data["properties"]["number of atoms"]
        assert number_of_atoms == data.natom

        dipole_moment = json_data["properties"]["total dipole moment"]
        assert round(abs(dipole_moment - sqrt(sum(data.moments[1] ** 2))), 7) == 0

        # Ensure the bond connectivity index starts from 0
        bonds = json_data.get("bonds", None)
        assert bonds is not None
        indices = bonds["connections"]["index"]
        assert min(indices) == 0
        assert max(indices) < number_of_atoms

    def test_zero_dipole_moment(self) -> None:
        """Does the CJSON writer handle zero dipole moment correctly?"""
        fpath = os.path.join(__datadir__, "data/GAMESS/basicGAMESS-US2017/C_bigbasis.out")
        data = cclib.io.ccopen(fpath).parse()

        cjson = cclib.io.cjsonwriter.CJSON(data).generate_repr()

        json_data = json.loads(cjson)
        assert round(abs(json_data["properties"]["total dipole moment"]), 7) == 0

    def test_missing_dipole_moment(self) -> None:
        """Does the CJSON writer handle missing properties correctly?"""
        fpath = os.path.join(__datadir__, "data/GAMESS/basicGAMESS-US2017/C_bigbasis.out")
        data = cclib.io.ccopen(fpath).parse()
        del data.moments

        cjson = cclib.io.cjsonwriter.CJSON(data).generate_repr()

        json_data = json.loads(cjson)
        assert "total dipole moment" not in json_data["properties"]

    def test_cjson_indices(self) -> None:
        """Does the CJSON writer honor the indices argument?"""
        import numpy
        import pytest

        data = cclib.parser.data.ccData(
            {
                "natom": 1,
                "atomnos": numpy.array([1]),
                "atomcoords": numpy.array(
                    [
                        [[0.0, 0.0, 0.0]],
                        [[1.0, 0.0, 0.0]],
                        [[2.0, 0.0, 0.0]],
                    ]
                ),
            }
        )
        cjson_default = json.loads(cclib.io.cjsonwriter.CJSON(data).generate_repr())
        assert cjson_default["atoms"]["coords"]["3d"] == [2.0, 0.0, 0.0]

        cjson_selected = json.loads(
            cclib.io.cjsonwriter.CJSON(data, indices=[1]).generate_repr()
        )
        assert cjson_selected["atoms"]["coords"]["3d"] == [1.0, 0.0, 0.0]

        with pytest.raises(ValueError, match="single geometry index"):
            cclib.io.cjsonwriter.CJSON(data, indices=[0, 1]).generate_repr()
