# Copyright (c) 2025-2026, the cclib development team
#
# This file is part of cclib (http://cclib.github.io) and is distributed under
# the terms of the BSD 3-Clause License.
from typing import Any

from pyscf import gto


def calculate() -> dict[str, list[Any]]:
    # This is DVB.
    mol = gto.M(
        atom="""
    O         -0.00000       -0.11916        0.00000
    H         -0.79065        0.47664       -0.00000
    H          0.79065        0.47664       -0.00000
    """,
        basis="STO-3G",
        symmetry=True,
    )

    scf_steps = []

    def store_intermediate(_locals):
        scf_steps.append(
            {
                "e_tot": _locals["e_tot"],
                "norm_gorb": _locals["norm_gorb"],
                "conv_tol": _locals["conv_tol"],
                "conv_tol_grad": _locals["conv_tol_grad"],
            }
        )

    method = mol.RHF()
    method.callback = store_intermediate
    method.kernel()

    method = method.CCSD()
    method.kernel()

    # Now excited states.
    eoms = method.EOMEESinglet()
    eoms.kernel(nroots=5)
    assert all(eoms.converged)

    eomt = method.EOMEETriplet()
    eomt.kernel(nroots=5)
    assert all(eomt.converged)

    return {"methods": [eoms, eomt], "scf_steps": [scf_steps]}


if __name__ == "__main__":
    methods = calculate()
