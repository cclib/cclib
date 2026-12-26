# Copyright (c) 2025-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.
"""Unit tests for the NWChem parser."""

import os
import tempfile

import cclib

__filedir__ = os.path.dirname(__file__)
__datadir__ = os.path.join(__filedir__, "..", "..")


def test_basis_summary_multiword_description() -> None:
    """A basis description with a space, such as "user specified", must parse."""
    path = os.path.join(__datadir__, "data/NWChem/basicNWChem7.0/dvb_sp_hf.out")
    with open(path) as handle:
        text = handle.read()
    old_row = " H                           sto-3g                  1        1   1s"
    new_row = " H                           user specified          1        1   1s"
    assert old_row in text
    text = text.replace(old_row, new_row)

    with tempfile.NamedTemporaryFile("w", suffix=".out", delete=False) as handle:
        handle.write(text)
        tmp_path = handle.name
    try:
        data = cclib.io.ccread(tmp_path)
        assert data is not None
        assert data.metadata["basis_set"] == "user specified"
        assert len(data.atombasis) == len(data.atomnos)
        assert data.atombasis[0] == list(range(0, 5))
    finally:
        os.unlink(tmp_path)
