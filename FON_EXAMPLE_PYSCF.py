# Imports
import os
import sys
import numpy as np

import basis_set_exchange as bse
from pyscf import gto, dft, ao2mo
from pyscf.dft import libxc, numint

def get_basis(atoms, basis):
    """
    Helper function to get a specific basis set from the Basis Set Exchange website
    """
    dict_basis = {}
    for atom in atoms:
        dict_basis[atom] = gto.basis.parse(bse.get_basis(basis, elements=atom, fmt="nwchem"))

    return dict_basis


def run_uks(mol, xc, dm0=None):
    """
    Helper function to perform integer electron unrestricted DFT calculation
    """
    mf = dft.UKS(mol)
    mf.xc = xc
    mf.verbose = 0
    mf.max_cycle = 200

    # Run SCF with optional initial density
    mf.kernel(dm0=dm0)

    # Get 1-RDM
    D = mf.make_rdm1()
    return mol, mf, D

def run_uks_occup(mf, get_occ):
    """
    Function to perform fractional occupation based on a given mf object (inherit parameters from the integer electron calculation)
    """
    mf_fon_new = mf.copy()
    mf_fon_new.get_occ = get_occ # Specify the fractional electron occupation by the <get_occ> function

    mf_fon_new.kernel()

    D = mf_fon_new.make_rdm1()

    return None, mf_fon_new, D


def energy_components(mf, D):
    """
    Calculate different energy components given a density matrix and the appropriate mf object (overlap matrix and 1-e and 2-e integrals)
    """
    h1 = mf.get_hcore()
    T = mf.mol.intor('int1e_kin')
    V = mf.mol.intor('int1e_nuc')
    Da, Db = D

    # ---- One-electron (T + Vext) ----
    E1 = (
        np.einsum("ij,ij->", Da, h1)
        + np.einsum("ij,ij->", Db, h1)
    )

    Ek = (
        np.einsum("ij,ij->", Da, T)
        + np.einsum("ij,ij->", Db, T)
    )

    Eex = (
        np.einsum("ij,ij->", Da, V)
        + np.einsum("ij,ij->", Db, V)
    )

    E_1_error = abs(E1 - (Ek + Eex))
    if E_1_error > 1e-9:
        print(f"WARNING: E1 - (Ek + Eex) = {E1 - (Ek + Eex)}")


    # ---- Coulomb ----
    J, _ = mf.get_jk(dm=D)
    Jtot = J[0] + J[1]

    EJ = 0.5 * (
        np.einsum("ij,ij->", Da, Jtot)
        + np.einsum("ij,ij->", Db, Jtot)
    )

    # ---- Total electronic energy ----
    Etot = mf.energy_elec(dm=D)[0]

    # ---- XC ----
    EXC = Etot - E1 - EJ


    return E1, Ek, Eex, EJ, EXC, Etot

def main():
    GEOMETRY = ["Li 0 0 0"]
    XC = "HF"
    CHARGE = 0
    SPIN = 1

    atoms = ["Li"]
    basis_name = "aug-pcseg-4"
    BASIS = get_basis(atoms, basis_name)

    mol = gto.M(
        atom = GEOMETRY,
        basis = BASIS,
        charge = CHARGE,
        spin = SPIN
    )

    norbs = mol.nao

    mol, mf, D = run_uks(mol, XC)

    # Start fractional occupation calculation

    # Choose occupation
    occup_alpha = [1.0, 1.0, 0.5] + [0]*(norbs-3)
    occup_beta  = [0.5, 0.0, 0.0] + [0]*(norbs-3)

    occup_alpha = np.array(occup_alpha)
    occup_beta = np.array(occup_beta)

    mf_FON = dft.UKS(mol)
    mf_FON.xc = XC
    mf_FON.verbose = 0

    print(f"occ A:\n {occup_alpha}")
    print(f"occ B:\n {occup_beta}")

    N_alpha = occup_alpha.sum()
    N_beta = occup_beta.sum()
    Z = mol.charge + mol.nelectron
    charge = Z - (N_alpha + N_beta)
    spin = (N_alpha - N_beta) / 2

    def get_occ_FON(*args):
        return occup_alpha, occup_beta

    _, mf_fon_new, D_FON = run_uks_occup(mf_FON, get_occ_FON)

    E_1e_FON, E_k_FON, E_ext_FON, E_J_FON, E_XC_FON, E_tot_FON = energy_components(mf_fon_new, D_FON)

    conv_FON = mf_fon_new.converged

    results = {
        "Charge": charge,
        "Spin": spin,
        "Energy (FON)": E_tot_FON,
        "One-electron (FON)": E_1e_FON,
        "Kinetic (FON)": E_k_FON,
        "Vex (FON)": E_ext_FON,
        "Hartree (FON)": E_J_FON,
        "E_XC (FON)": E_XC_FON,
        "NAlpha (FON)": N_alpha,
        "NBeta (FON)": N_beta,
        "Converged": conv_FON
    }

    print("\n" + "=" * 45)
    print("          FON CALCULATION RESULTS")
    print("=" * 45)

    for key, value in results.items():
        if isinstance(value, (float, np.floating)):
            print(f"{key:<25}: {value:>15.8f}")
        else:
            print(f"{key:<25}: {value}")

    print("=" * 45 + "\n")

if __name__ == "__main__":
    main()
