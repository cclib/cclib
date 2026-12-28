# Copyright (c) 2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

"""Unit tests for CML writer."""

import xml.etree.ElementTree as ET

import numpy
import pytest

import cclib


class CMLWriterTest:
    def test_cml_indices(self) -> None:
        """Does the CML writer honor the indices argument?"""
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
        ns = {"cml": "http://www.xml-cml.org/schema"}

        root_default = ET.fromstring(cclib.io.cmlwriter.CML(data).generate_repr())
        atom_default = root_default.find(".//cml:atom", ns)
        assert atom_default is not None
        assert float(atom_default.attrib["x3"]) == 2.0

        root_selected = ET.fromstring(
            cclib.io.cmlwriter.CML(data, indices=[1]).generate_repr()
        )
        atom_selected = root_selected.find(".//cml:atom", ns)
        assert atom_selected is not None
        assert float(atom_selected.attrib["x3"]) == 1.0

        with pytest.raises(ValueError, match="single geometry index"):
            cclib.io.cmlwriter.CML(data, indices=[0, 1]).generate_repr()
