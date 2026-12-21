# Copyright (c) 2025-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Unit tests for the CJSON writer."""

import json
import os
from math import sqrt

import cclib
from cclib.parser.data import ccData

import numpy as np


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

    def test_missing_scfenergies(self) -> None:
        """Does the CJSON writer handle missing scfenergies without raising?"""
        data = ccData(
            {
                "natom": 2,
                "atomnos": np.array([1, 1]),
                "atomcoords": np.array([[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]]),
                "moenergies": [np.array([-15.0, 5.0])],
                "homos": np.array([0]),
            }
        )

        cjson_dict = cclib.io.cjsonwriter.CJSON(data).as_dict()
        energy = cjson_dict["properties"]["energy"]
        assert energy["alpha"]["homo"] == -15.0
        assert energy["alpha"]["gap"] == 20.0
        assert energy["beta"]["homo"] == -15.0
        assert energy["beta"]["gap"] == 20.0
        assert "total" not in energy

    def test_no_virtual_orbitals(self) -> None:
        """Does the CJSON writer handle missing virtual orbitals without raising?"""
        data = ccData(
            {
                "natom": 1,
                "atomnos": np.array([2]),
                "atomcoords": np.array([[[0.0, 0.0, 0.0]]]),
                "moenergies": [np.array([-24.0])],
                "homos": np.array([0]),
                "scfenergies": np.array([-77.0]),
            }
        )

        cjson_dict = cclib.io.cjsonwriter.CJSON(data).as_dict()
        energy = cjson_dict["properties"]["energy"]
        assert energy["alpha"]["homo"] == -24.0
        assert "gap" not in energy["alpha"]
        assert energy["beta"]["homo"] == -24.0
        assert "gap" not in energy["beta"]
        assert energy["total"] == -77.0

    def test_empty_scfenergies(self) -> None:
        """Does the CJSON writer handle empty scfenergies without raising?"""
        data = ccData(
            {
                "natom": 2,
                "atomnos": np.array([1, 1]),
                "atomcoords": np.array([[[0.0, 0.0, 0.0], [0.0, 0.0, 0.74]]]),
                "moenergies": [np.array([-15.0, 5.0])],
                "homos": np.array([0]),
                "scfenergies": np.array([]),
            }
        )

        cjson_dict = cclib.io.cjsonwriter.CJSON(data).as_dict()
        energy = cjson_dict["properties"]["energy"]
        assert energy["alpha"]["gap"] == 20.0
        assert "total" not in energy
