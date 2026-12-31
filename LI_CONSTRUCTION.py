import struct           
import sys              
import argparse         
import math             
import numpy as np      
from pathlib import Path

# Mapping readable type names to struct format characters
type_formats = {                                         
     'float': ('f', 4),                                   
     'double': ('d', 8),                                  
     'int': ('i', 4),                                     
     'uint': ('I', 4),                                    
     'short': ('h', 2),                                   
     'ushort': ('H', 2),                                  
     'long': ('q', 8),                                    
     'ulong': ('Q', 8),                                   
     'char': ('b', 1),                                    
     'uchar': ('B', 1),                                   
 }                                                        

def read_binary_file(filename, dtype='double', endian='<'):                                       
    if dtype not in type_formats:                                                                 
        print(f"Unsupported data type '{dtype}'. Supported types: {list(type_formats.keys())}")   
        return                                                                                    
                                                                                                  
    fmt_char, size = type_formats[dtype]                                                          
    fmt = endian + fmt_char                                                                       
                                                                                                  
    with open(filename, 'rb') as f:                                                               
        data = f.read()                                                                           
                                                                                                  
    values = []                                                                                   
    for i in range(0, len(data), size):                                                           
        chunk = data[i:i+size]                                                                    
        if len(chunk) < size:                                                                     
            print(f"Warning: Incomplete chunk at end of file (size {len(chunk)}). Skipping.")     
            continue                                                                              
        val = struct.unpack(fmt, chunk)[0]                                                        
        values.append(val)                                                                        
    return values

def write_binary_file(filename, values, dtype='double', endian='<'):
    if dtype not in type_formats:
        print(f"Unsupported data type '{dtype}'. Supported types: {list(type_formats.keys())}")
        return

    fmt_char, size = type_formats[dtype]
    fmt = endian + fmt_char

    with open(filename, 'wb') as f:
        for val in values:
            try:
                f.write(struct.pack(fmt, val))
            except struct.error as e:
                print(f"Error packing value '{val}': {e}")
                                                                                                  
def extract_data(values, ftype):
    if ftype == "coef":
        # Infer matrix size                                                                        
        m = (-2 + math.sqrt((4 + 8 * len(values)))) / 4                                            
        n = int(m)                                                                                 
        if abs(n - m) > 0:                                                                         
            raise ValueError(f"Size of the input in {filename} is irregular — cannot determine n.")
                                                                                                   
        # Create matrices                                                                          
        Alpha_eigen = np.zeros(n, dtype=np.float128)                                                                  
        Beta_eigen = np.zeros(n, dtype=np.float128)                                                                   
        Alpha_coef = np.zeros((n, n), dtype=np.float128)                                                              
        Beta_coef = np.zeros((n, n), dtype=np.float128)                                                               
                                                                                                   
        for i, val in enumerate(values):                                                           
            if i < n**2:                                                                           
                row = i // n                                                                       
                col = i % n                                                                        
                Alpha_coef[col][row] = val                                                         
            elif i < 2*n**2:                                                                       
                idx = i - n**2                                                                     
                row = idx // n                                                                     
                col = idx % n                                                                      
                Beta_coef[col][row] = val                                                          
            elif i < 2*n**2 + n:                                                                   
                Alpha_eigen[i - 2*n**2] = val                                                      
            elif i < 2*n**2 + 2*n:                                                                 
                Beta_eigen[i - (2*n**2 + n)] = val                                                 
        return {"Alpha_eigen": Alpha_eigen, "Beta_eigen": Beta_eigen, "Alpha_coef": Alpha_coef, "Beta_coef": Beta_coef}
    elif ftype == "overlap":
        n = int(math.sqrt(len(values)))                                                               
        overlap = np.zeros((n,n))                                                                     
        for i, val in enumerate(values):                                                              
#            print(f"{i:04}: {val}")                                                                  
            row = i // n                                                                              
            col = i % n                                                                               
            overlap[row][col] = val                                                                   
        return overlap
    elif ftype == "density":
        # Infer matrix size                                                                        
        m =  math.sqrt(0.5 * len(values))                                                          
        n = int(m)                                                                                 
        if abs(n - m) > 0:                                                                         
            raise ValueError(f"Size of the input in {filename} is irregular — cannot determine n.")
        # Create matrices                                                                          
        Alpha_density = np.zeros((n, n))                                                           
        Beta_density = np.zeros((n, n))                                                            
                                                                                                   
        for i, val in enumerate(values):                                                           
            if i < n**2:                                                                           
                row = i // n                                                                       
                col = i % n                                                                        
                Alpha_density[row][col] = val                                                      
            elif i < 2*n**2:                                                                       
                idx = i - n**2                                                                     
                row = idx // n                                                                     
                col = idx % n                                                                      
                Beta_density[row][col] = val                                                       
        return {"Alpha_density": Alpha_density, "Beta_density": Beta_density}

def insert_data(data, ftype="coef"):
    values = []

    if ftype == "coef":
        Alpha_coef = data["Alpha_coef"]
        Beta_coef = data["Beta_coef"]
        Alpha_eigen = data["Alpha_eigen"]
        Beta_eigen = data["Beta_eigen"]
        n = Alpha_coef.shape[0]

        # Store Alpha_coef column-major
        for col in range(n):
            for row in range(n):
                values.append(Alpha_coef[row][col])

        # Store Beta_coef column-major
        for col in range(n):
            for row in range(n):
                values.append(Beta_coef[row][col])

        # Store Alpha_eigen
        values.extend(Alpha_eigen.tolist())

        # Store Beta_eigen
        values.extend(Beta_eigen.tolist())

    elif ftype == "overlap":
        overlap = data
        n = overlap.shape[0]

        # Row-major order
        for row in range(n):
            for col in range(n):
                values.append(overlap[row][col])

    elif ftype == "density":
        Alpha_density = data["Alpha_density"]
        Beta_density = data["Beta_density"]
        n = Alpha_density.shape[0]

        # Row-major order
        for row in range(n):
            for col in range(n):
                values.append(Alpha_density[row][col])

        for row in range(n):
            for col in range(n):
                values.append(Beta_density[row][col])

    else:
        raise ValueError(f"Unknown ftype: {ftype}")

    return values

def matPrint(matrix, massage="M"):
    print(massage)
    print(matrix)
    

def tracePrint(matrix_1, matrix_2, nameMat_1="M", nameMat_2="S"):
    print(f"tr({nameMat_1} {nameMat_2}) = {round(np.trace(matrix_1 @ matrix_2), 9)}")
    print()

def eigh_order(A):
    eigvals, eigvecs = np.linalg.eigh(A)

    # Sort eigenvalues in descending order and sort eigenvectors accordingly
    idx = np.argsort(eigvals)[::-1]  # Indices for sorting in descending order
    eigvals_desc = eigvals[idx]
    eigvecs_desc = eigvecs[:, idx]
    return eigvals_desc, eigvecs_desc

if __name__ == "__main__":
    
    alpha = "\u03B1"
    beta = "\u03B2"
    rho = "\u03C1"
    omega_str = "\u03C9"
    lambda_str = "\u03BB"
    subscript_digits = str.maketrans("0123456789", "₀₁₂₃₄₅₆₇₈₉")
    one = str(1).translate(subscript_digits)
    two = str(2).translate(subscript_digits)
    
    # For cleaner output
    np.set_printoptions(precision=9, suppress=False, linewidth=1_000_000, threshold=np.inf, formatter={'float_kind': '{: .9e}'.format})

    # Get files
    parser = argparse.ArgumentParser(description="Read Density matrix (P) (54.0 files) from 2 QCHEM calculations, Overlap matrix (S) (320.0 file) and create new coeffitiant matrix (C) (53.0 file) from them.")
    parser.add_argument("C_1_file", type=str, help="Path to first edge coefficient matrix file.") 
    parser.add_argument("C_2_file", type=str, help="Path to second edge coefficient matrix file.")
    parser.add_argument("P_1_file", type=str, help="Path to first edge density matrix file.")
    parser.add_argument("P_2_file", type=str, help="Path to second edge density matrix file.")
    parser.add_argument("S_file", type=str, help="Path to overlap matrix file.")
    parser.add_argument("omega", type=float, help="Coefficient for first edge.")

    args = parser.parse_args()

    omega = args.omega

    C_1_file = args.C_1_file
    C_2_file = args.C_2_file

    P_1_file = args.P_1_file
    P_2_file = args.P_2_file

    S_file = args.S_file


    # Extract the overlap matrix
    S = extract_data(read_binary_file(S_file, "double"), "overlap")

    # Extract the orbital energies from coefficient files
    C_1 = extract_data(read_binary_file(C_1_file, "double"), "coef")
    C_2 = extract_data(read_binary_file(C_2_file, "double"), "coef")

    eigenvalues_1_A = C_1["Alpha_eigen"]
    eigenvalues_1_B = C_1["Beta_eigen"]
    eigenvalues_2_A = C_2["Alpha_eigen"]
    eigenvalues_2_B = C_2["Beta_eigen"]

    # combine the orbital energies in order to insert into the coefficient binary file
    energies_A = omega * eigenvalues_1_A + (1 - omega) * eigenvalues_2_A
    energies_B = omega * eigenvalues_1_B + (1 - omega) * eigenvalues_2_B


    # Extract density matrix from density matrix files
    P_1 = extract_data(read_binary_file(P_1_file, "double"), "density")
    P_2 = extract_data(read_binary_file(P_2_file, "double"), "density")

    P_1_A = P_1["Alpha_density"]
    P_1_B = P_1["Beta_density"]
    P_2_A = P_2["Alpha_density"]
    P_2_B = P_2["Beta_density"]


    # Build linear combination of the density
    P_A = omega * P_1_A + (1 - omega) * P_2_A
    P_B = omega * P_1_B + (1 - omega) * P_2_B

    # diagonalize the density matrix
    eigenvalue_A, eigenvector_A = eigh_order(P_A)
    eigenvalue_B, eigenvector_B = eigh_order(P_B)


    # Create new coef matrix for qchem calculation
    C_A = eigenvector_A @ np.diag(abs(eigenvalue_A))**0.5
    C_B = eigenvector_B @ np.diag(abs(eigenvalue_B))**0.5
    print("eigenvector_A")
    print(eigenvector_A)
    print("eigenvalues A")
    print(abs(eigenvalue_A)**0.5)
    print("eigenvector_B")
    print(eigenvector_B)
    print("eigenvalues B")
    print(abs(eigenvalue_B)**0.5)

    # Calculates the density matrix from the calculated coef matrix
    P_A_calculated = C_A @ C_A.T
    P_B_calculated = C_B @ C_B.T

    # Print density matrix from linear combination of density matrices
    print(f"{rho}{omega_str}({alpha}) = {omega_str}{rho}{one}({alpha}) + (1 - {omega_str}){rho}{two}({alpha})")
    matPrint(P_A, f"{rho}{omega_str}({alpha})")
    tracePrint(P_A, S, f"{rho}{omega_str}({alpha})", "S")

    print(f"{rho}{omega_str}({beta}) = {omega_str}{rho}{one}({beta}) + (1 - {omega_str}){rho}{two}({beta})")
    matPrint(P_B, f"{rho}{omega_str}({beta})")
    tracePrint(P_B, S, f"{rho}{omega_str}({beta})", "S")

    # Print density matrix from calculated coefficient matrix
    print(f"{rho}'({alpha}) = C{alpha}C{alpha}.T")
    matPrint(P_A_calculated, f"{rho}'({alpha})")
    tracePrint(P_A_calculated, S, f"{rho}'({alpha})", "S")

    print(f"{rho}'({beta}) = C{beta}C{beta}.T")
    matPrint(P_B_calculated, f"{rho}'({beta})")
    tracePrint(P_B_calculated, S, f"{rho}'({beta})", "S")

    # Print calculated coef matrix for qchem calculation
    matPrint(C_A, f"C{alpha}")
    matPrint(C_B, f"C{beta}")


    # Write coef matrix to coef matrix file
    values = insert_data({"Alpha_coef": C_A, "Beta_coef": C_B, "Alpha_eigen": energies_A, "Beta_eigen": energies_B}, "coef")
    write_binary_file("output_file_coef", values)

    # Write density matrix to density matrix file
    density_values = insert_data({"Alpha_density": P_A, "Beta_density": P_B}, "density")
    write_binary_file("output_file_density", density_values)
