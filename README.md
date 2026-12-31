# Fractional Occupation Calculations (SCF)
Self-consistent field (SCF) calculations with fractional orbital occupations are supported by several quantum chemistry software packages, including NWChem and PySCF. Our implementation of fractional occupation calculations will be included in a future release of Q-Chem.

Instructions for performing fractional occupation calculations using the open-source NWChem software are available in the NWChem documentation. [link](https://nwchemgit.github.io/Density-Functional-Theory-for-Molecules.html#fon-calculations-with-fractional-numbers-of-electrons). 

To illustrate the computational procedure, we provide an example of a Hartree–Fock (HF) calculation for the nondegenerate spin-migration ensemble of the Li atom, in which half an electron is transferred from the 1s $\beta$ orbital to the 2p $\alpha$ orbital.

The corresponding Q-Chem input and output files are provided in FON_EXAMPLE_QCHEM.in and FON_EXAMPLE_QCHEM.out, respectively. To facilitate independent reproduction using open-source software, a minimal PySCF script for the same calculation and its corresponding output are provided in FON_EXAMPLE_PYSCF.py and FON_EXAMPLE_PYSCF.out, respectively.

# Linear Interpolation (LI) construction
The procedure for constructing linearly interpolated (LI) densities is implemented in the Python script LI_CONSTRUCTION.py. The script takes as input three types of Q-Chem binary scratch files:
1. Coefficient matrix (C) - named '53.0'
2. Density matrix (P) - named '54.0'
3. Overlap matrix (S) - named '320.0'.

The script also requires the ensemble weight $\omega$.

The script generates two output files: output_file_coef, containing the coefficient matrix, and output_file_density, containing the linearly interpolated density matrix. The coefficient matrix file is used as input for the subsequent energy evaluation in Q-Chem.

An example Q-Chem input file that reads the generated coefficient matrix is provided in LI_EXAMPLE_QCHEM.in. The orbitals are read directly from the generated coefficient matrix, and the total energy and its individual components are evaluated without further orbital optimization. The charge and multiplicity specifications follow the conventions described in the Supporting Information of the manuscript. [paper](LINK WHEN ACCEPTED).

$ Example workflow for a given ensemble weight $\omega$
1. Perform the calculation for the first ensemble endpoint and obtain the corresponding coefficient matrix (C_1), density matrix (P_1), and overlap matrix (S).
2. Perform the calculation for the second ensemble endpoint and obtain the corresponding coefficient matrix (C_2) and density matrix (P_2). Both endpoint calculations must use the same molecular geometry and basis set,         ensuring that the overlap matrix is identical.
3. Generate the LI coefficient and density matrices by running:
    ```bash
    $ python LI_CONSTRUCTION.py C_1 C_2 P_1 P_2 S omega
    ```
    Copy the generated coefficient matrix to the Q-Chem scratch directory under the filename 53.0:
   ```bash
   $ cp output_file_coef SCR_DIRECTORY/53.0
    ```
5. Perform the non-self-consistent LI energy evaluation using the generated coefficient matrix by running:
    ```bash
    $ qchem -save "LI_EXAMPLE_QCHEM.in" "LI_EXAMPLE_QCHEM.out" SCR_DIRECTORY
    ```
An example calculation for ω = 0.5 is provided in LI_EXAMPLE_QCHEM.out. The corresponding endpoint files are provided as EP_1.* and EP_2.*. The second endpoint calculation uses the orbitals from the first endpoint calculation as an initial guess.

# DC-DFT Calculations
Density-corrected DFT (DC-DFT) calculations use the same Q-Chem input file as the LI energy evaluation (LI_EXAMPLE_QCHEM.in), but with a coefficient matrix constructed from the fractional-occupation HF calculation.

The coefficient matrix is generated using the provided Python script DC_DFT_CONSTRUCTION.py, which takes as input the HF coefficient matrix (C_FON_HF), the HF density matrix (P_FON_HF), and the overlap matrix (S):
```bash
$ python DC_DFT_CONSTRUCTION.py C_FON_HF P_FON_HF S
$ cp output_file_coef SCR_DIRECTORY/53.0
```
As in the LI procedure, the orbitals are read directly from the generated coefficient matrix, and the total energy and its individual components are evaluated non-self-consistently, without further orbital optimization.
The Python script DC_DFT_CONSTRUCTION.py is also provided.


# Endpoint Energy Values
The energy values at the ensemble endpoints for all systems investigated in the manuscript are provided in the Energy_Values directory.
