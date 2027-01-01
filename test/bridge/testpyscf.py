# Copyright (c) 2025-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.

from cclib.bridge import cclib2pyscf
from cclib.parser.utils import convertor, find_package
from test.test_data import getdatafile

import numpy as np


class PyscfTest:
    @classmethod
    def setup_class(cls) -> None:
        if not find_package("pyscf"):
            raise ImportError("Must install pyscf to run this test")
        cls.data, cls.logfile = getdatafile("Gaussian", "basicGaussian16", ["dvb_sp.out"])
        cls.udata, cls.ulogfile = getdatafile("Gaussian", "basicGaussian16", ["dvb_un_sp.log"])

    def test_makepyscf(self) -> None:
        from pyscf import dft

        refen = self.data.scfenergies[-1]
        pyscfmol = cclib2pyscf.makepyscf(self.data)
        pyscfmol.cart = True
        pyscfmol.verbose = 0
        pyscfmol.build()

        mhf = dft.RKS(pyscfmol)
        mhf.xc = "b3lyp"
        en = mhf.kernel()
        assert abs(convertor(en, "hartree", "eV") - refen) < convertor(5.0e-5, "hartree", "eV")
        # check that default basis is returned if basis is not present.
        del self.data.gbasis
        pyscfmol2 = cclib2pyscf.makepyscf(self.data)
        assert pyscfmol2.basis == "sto-3g"

    def test_makepyscf_mos(self) -> None:
        pyscfmol = cclib2pyscf.makepyscf(self.data)
        mo_coeff, mo_occ, mo_syms, mo_energies = cclib2pyscf.makepyscf_mos(self.data, pyscfmol)
        # assert np.allclose(mo_energies, convertor(np.array(self.data.moenergies), "eV", "hartree"))
        assert np.allclose(mo_energies, np.array(self.data.moenergies))
        # check first MO coefficient
        assert np.allclose(mo_coeff[0][0], self.data.mocoeffs[0][0][0])
        # check a random middle MO coefficient
        assert np.allclose(mo_coeff[0][10], self.data.mocoeffs[0][10][0])
        # test unrestricted code.
        pyscfmol = cclib2pyscf.makepyscf(self.udata)
        mo_coeff, mo_occ, mo_syms, mo_energies = cclib2pyscf.makepyscf_mos(self.udata, pyscfmol)
        # assert np.allclose(mo_energies, convertor(np.array(self.udata.moenergies), "eV", "hartree"))
        assert np.allclose(mo_energies, np.array(self.udata.moenergies))
        # check first MO coefficient
        assert np.allclose(mo_coeff[0][0][0], self.udata.mocoeffs[0][0][0])
        # check a random middle MO coefficient
        assert np.allclose(mo_coeff[0][0][10], self.udata.mocoeffs[0][10][0])


class PyscfBasisMetadataTest:
    """Unit tests for PySCF basis-set metadata extraction (no PySCF install needed)."""

    def test_extract_basis_set(self) -> None:
        custom_h = [[0, [3.425250914, 0.1543289673], [0.6239137298, 0.5353281423]]]
        custom_c = [[0, [71.61683735, 0.1543289673]]]

        assert cclib2pyscf._extract_basis_set("sto-3g") == "sto-3g"
        assert cclib2pyscf._extract_basis_set({"H": "sto-3g", "C": "6-31g"}) == "6-31g, sto-3g"
        assert cclib2pyscf._extract_basis_set({"H": "sto-3g", "C": custom_c}) == "sto-3g"
        assert cclib2pyscf._extract_basis_set({"H": custom_h, "C": custom_c}) is None
        assert cclib2pyscf._extract_basis_set(custom_h) is None
