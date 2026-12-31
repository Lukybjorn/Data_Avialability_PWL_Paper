# Fractional Occupation Calculations (SCF)
Fractional occupation calculations are standard procedures in many quantum calculations softwares, such as NWCHEM or PySCF. Our implementation of fractional occupation will be part of a future version of Q-Chem.

An instruction on how to preform fractional occupation with the open-source NWCHEM software can be seen in the following [link](https://nwchemgit.github.io/Density-Functional-Theory-for-Molecules.html#fon-calculations-with-fractional-numbers-of-electrons). And a minimal example script with PySCF is shown in FON_EXAMPLE_PYSCF.py with the output in FON_EXAMPLE_PYSCF.out.

An example input and output of the Q-Chem is given in FON_EXAMPLE_QCHEM.in and FON_EXAMPLE_QCHEM.out For the Li nondegenerate case in HF where half an electron transitioned from 1s $\beta$ to 2P $\alpha$,  And example script with PySCF is shown in FON_EXAMPLE_PYSCF.py with the output in FON_EXAMPLE_PYSCF.out. for the same example 

# Linear Interpolation (LI) construction
The LI construction script is given in LI_CONSTRUCTION.py script. The script takes as an input 3 types of Q-CHEM scratch binary files:
1. Coefficient matrix (C) - named '53.0'
2. Sensity matrix (P) - named '54.0'
3. Overlap matrix (S) - named '340.0'.
In addition, it takes an omega value for the ensemble weight.

The script writes 2 different files: "output_file_coef" and "output_file_density". The "output_file_coef" is the input Q-Chem needs to perform the calculation.

An example input file which reads the coefficient file is given in LI_EXAMPLE_QCHEM.in, which follows the charge-multiplicity distinctions noted in the SI of the [paper](LINK WHEN ACCEPTED).

An example usage for a specific $\omega$
1. Calculate the first edge point and obtain C_1, P_1 and S
2. Calculate the second edge point and obtain C_2 and P_2 (The overlap matrix is identical because the geometry must be identical)
3. Generate "output_file_coef" and "output_file_density" by running the script and save them in SCR_DIRECTORY; the coefficient matrix file must have the name 53.0 for the following Q-chem read.
    ```bash
    $ python LI_CONSTRUCTION.py C_1 C_2 P_1 P_2 S omega
    $ cp output_file_coef SCR_DIRECTORY/53.0
    ```
4. Perform the LI calculation in qchem by running:
    ```bash
    $ qchem -save "LI_EXAMPLE_QCHEM.in" "LI_EXAMPLE_QCHEM.out" SCR_DIRECTORY
    ```
An example output is shown in LI_EXAMPLE_QCHEM.out for omega=0.5 with the two edge-points in EP_1.* and EP_2.* (EP_2 reads EP_1 output as an initial guess).

# DC-DFT Calculations
DC-DFT calculations use the same input file as the LI construction, where the input coefficient matrix is achieved by:
```bash
$ python DC_DFT_CONSTRUCTION.py C_FON_HF P_FON_HF S
$ cp output_file_coef SCR_DIRECTORY/53.0
```
DC_DFT_CONSTRUCTION.py is also given.


# Energy values of the end-points of all relevant calculations
For all the system presented in the manuscript we supply energy values for the end-points in the directory "Energy_Values".
