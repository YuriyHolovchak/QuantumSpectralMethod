# Quantum Spectral Method – Numerical Solution of a Quantum Well

## Overview

This project implements a numerical method in C++ for determining the energy eigenvalues and corresponding wavefunctions of an electron confined in a one-dimensional quantum well.

The simulation constructs a Hamiltonian matrix using a sine-function basis, evaluates the potential-energy matrix elements through numerical integration using **Boole's rule**, and solves the resulting eigenvalue problem using the **LAPACK DSYEV routine**.

The model considers a modified V-shaped potential centered at a specified position within an extended spatial domain. By calculating the eigenvalues and eigenvectors of the Hamiltonian, the program determines the energy levels and reconstructs the corresponding wavefunctions.

The project combines concepts from quantum mechanics, linear algebra, numerical integration, spectral methods, and scientific computing.

## 1. Physical Model

The system describes an electron confined in a one-dimensional spatial domain subject to a position-dependent potential.

The time-independent Schrödinger equation is represented by the Hamiltonian operator:

```text
H = -(hbar^2 / (2 * m_e)) * d^2/dx^2 + V(x)
```

The corresponding eigenvalue equation is:

```text
H * psi_n(x) = E_n * psi_n(x)
```

where:

- hbar is the reduced Planck constant.
- m_e is the electron mass.
- V(x) is the potential-energy function.
- psi_n(x) is the wavefunction associated with energy level E_n.
- E_n is the corresponding energy eigenvalue.

### 1.1 Physical Constants

The implementation uses the following constants:

| Parameter | Value | Description |
|---|---:|---|
| hbar | 1.054571817 × 10^-34 J s | Reduced Planck constant |
| m_e | 9.1093837015 × 10^-31 kg | Electron mass |
| L | 1.0 × 10^-9 m | Characteristic length scale |

The spatial domain is extended beyond the characteristic length:

- Left boundary: x_min = -2L
- Right boundary: x_max = 4L
- Domain width: D = 6L

The coordinate system therefore covers a region from -2 nm to 4 nm.

### 1.2 Potential Energy Function

The simulation uses a modified V-shaped potential centered at x = L:

```text
V(x) = 1.0 × 10^-8 * abs(x - L)
```

The coefficient is interpreted in J/m when x is measured in meters.

The potential reaches its minimum at x = L and increases linearly with distance from this point.

The potential describes a confining system in which the electron experiences an increasing potential energy as it moves away from the center.

## 2. Spectral Method and Basis Functions

Instead of directly discretizing the Schrödinger differential equation using finite differences, the implementation constructs a Hamiltonian matrix using a set of sine basis functions.

The basis functions are defined as:

```text
phi_i(x) = sin(i * pi * (x - x_min) / D)
```

where i is the basis-function index and D is the spatial domain width.

These functions vanish at both boundaries:

```text
phi_i(x_min) = 0
phi_i(x_max) = 0
```

This corresponds to zero-valued wavefunctions at the endpoints of the finite computational domain.

The implementation uses a matrix dimension of 250.

The indices range from 0 to 249. The index-zero basis function is identically zero, so the actual nonzero basis functions correspond to indices 1 through 249.

### 2.1 Hamiltonian Matrix

The Hamiltonian matrix represents the quantum-mechanical energy operator in the selected basis.

Its elements are constructed from kinetic and potential energy contributions:

```text
H_ij = T_ij + V_ij
```

The kinetic-energy matrix is initialized as a diagonal matrix:

```text
T_ij = delta_ij * hbar^2 * i^2 * pi^2 / (8 * m_e * L^2)
```

where delta_ij is the Kronecker delta.

The diagonal terms represent the kinetic-energy contribution associated with each basis index.

The potential-energy matrix elements are calculated through integration:

```text
V_ij = (1 / D) * integral(phi_i(x) * V(x) * phi_j(x), x_min, x_max)
```

The code evaluates this integral numerically and adds the result to the corresponding Hamiltonian matrix element.

The resulting matrix is real and symmetric, making it suitable for the LAPACK symmetric eigenvalue solver.

## 3. Numerical Integration: Boole's Rule

The potential-energy matrix elements involve integrals that are evaluated numerically using **Boole's rule**, a Newton–Cotes numerical integration method.

Boole's rule approximates an integral using five equally spaced evaluation points across four subintervals.

For a single integration panel with spacing h, the approximation is:

```text
Integral ≈ (2*h/45) * [7*f(x0) + 32*f(x1) + 12*f(x2) + 32*f(x3) + 7*f(x4)]
```

The implementation uses the coefficients:

| Evaluation point | Weight |
|---|---:|
| First | 7 |
| Second | 32 |
| Third | 12 |
| Fourth | 32 |
| Fifth | 7 |

For the potential matrix, the integrand is:

```text
f(x) = phi_i(x) * V(x) * phi_j(x)
```

The algorithm evaluates the integrand at five points per panel and accumulates the contributions across the spatial domain.

The integration spacing is:

```text
dx = (x_max - x_min) / (numel - 1)
```

where numel = 250 is the matrix dimension.

The accumulated numerical integral is multiplied by the Boole's rule factor and then divided by the domain width before being added to the Hamiltonian matrix.

## 4. Eigenvalue Problem: LAPACK DSYEV

After constructing the Hamiltonian matrix, the program calculates its eigenvalues and eigenvectors using the LAPACK routine **DSYEV**.

The eigenvalue problem is:

```text
H * c_n = E_n * c_n
```

where:

- H is the Hamiltonian matrix.
- E_n is an energy eigenvalue.
- c_n is the corresponding eigenvector containing the expansion coefficients of the wavefunction.

### 4.1 LAPACK Configuration

The implementation uses the following DSYEV configuration:

| Parameter | Value | Purpose |
|---|---|---|
| JOBZ | 'V' | Calculate eigenvalues and eigenvectors |
| UPLO | 'U' | Use the upper triangular portion of the symmetric matrix |
| N | 250 | Matrix dimension |
| LDA | 250 | Leading matrix dimension |
| LWORK | Workspace query | Determine the required workspace size |

The solver is first called with LWORK = -1 to query the optimal workspace size.

The program then allocates the workspace and performs the actual eigenvalue calculation.

DSYEV returns the eigenvalues in ascending order and overwrites the input matrix with the corresponding eigenvectors when JOBZ = 'V'.

The implementation uses these eigenvectors to reconstruct the spatial wavefunctions.

### 4.2 Energy Levels

The Hamiltonian matrix contains an unused zero-index row and column. Since the index-zero basis function is identically zero, this produces an artificial zero eigenvalue.

The program skips this unused eigenvalue and exports the next five energy levels:

```text
E_1, E_2, E_3, E_4, E_5
```

These correspond to eigenvalues at indices 1 through 5 in the C++ implementation.

## 5. Wavefunction Reconstruction

Once the eigenvectors have been calculated, the program reconstructs the corresponding wavefunctions using the sine basis expansion.

The wavefunction associated with energy level E_n is represented as:

```text
psi_n(x) = sum(i = 1 to 249) [c_i,n * phi_i(x)]
```

where c_i,n is the coefficient associated with basis function i in eigenvector n.

Substituting the sine basis functions gives:

```text
psi_n(x) = sum(i = 1 to 249) [
    c_i,n * sin(i * pi * (x - x_min) / D)
]
```

The implementation reconstructs the first five nonzero wavefunctions.

### Spatial resolution

The wavefunctions are evaluated at 2,000 spatial points.

The output coordinate spacing is:

```text
dx_fine = (x_max - x_min) / 2000
```

The coordinate values are calculated starting from x_min and proceeding in uniform increments.

The final output point is one increment below x_max.

The reconstructed wavefunctions can be used to investigate the spatial structure of the electron's quantum states.

## 6. Output and Data Export

The program exports the calculated eigenvalues and wavefunction values into:

`quantum_results.txt`

The file contains two sections.

### 6.1 Energy Eigenvalues

The first section contains the five selected energy eigenvalues.

Each energy entry is followed by five NaN placeholder fields in the current output format. These placeholders are not calculated physical quantities.

### 6.2 Wavefunction Data

The second section contains 2,000 spatial data points.

Each row contains:

| Column | Description |
|---|---|
| 1 | Spatial coordinate x |
| 2 | First reconstructed wavefunction |
| 3 | Second reconstructed wavefunction |
| 4 | Third reconstructed wavefunction |
| 5 | Fourth reconstructed wavefunction |
| 6 | Fifth reconstructed wavefunction |

The exported data can be imported into external plotting or numerical analysis software for visualization of the energy eigenstates and their corresponding spatial wavefunctions.

No precomputed numerical results or plots are included in this repository.

## 7. Implementation Details

The project is written in C++ and uses the standard library together with LAPACK.

Its main components include:

**`QuantumWell` class**

Represents the quantum system and stores the Hamiltonian matrix, eigenvalues, numerical integration parameters, and spatial domain.

**`V()`**

Calculates the modified V-shaped potential energy as a function of position.

**`buildHamiltonian()`**

Initializes the kinetic-energy matrix and adds the potential-energy contributions.

**`computePotentialMatrix()`**

Evaluates the potential matrix elements numerically using composite Boole's rule.

**`solve()`**

Calls LAPACK DSYEV to calculate the eigenvalues and eigenvectors of the Hamiltonian.

**`outputResults()`**

Exports the selected energy eigenvalues and reconstructs the first five wavefunctions over the spatial domain.

The implementation uses:

- C++ object-oriented programming.
- Matrix-based Hamiltonian construction.
- Sine-function basis expansion.
- Numerical integration using Boole's rule.
- Symmetric matrix eigenvalue decomposition.
- LAPACK numerical routines.
- Wavefunction reconstruction and data export.

## 8. Requirements

The project requires:

- C++ compiler supporting C++11 or later.
- LAPACK library.
- BLAS library.
- Standard C++ library.

Unlike the previous projects, this implementation requires external numerical libraries.

## 9. Compilation and Execution

### Linux

Install the LAPACK and BLAS development libraries on Ubuntu or Debian:

```bash
sudo apt update
sudo apt install g++ liblapack-dev libblas-dev
```

Compile the project from the repository directory:

```bash
g++ -std=c++11 -O2 QuantumSpectralMethod.cpp -llapack -lblas -o quantum_spectral_method
```

Run the executable:

```bash
./quantum_spectral_method
```

The program generates `quantum_results.txt` in the current working directory.

**Platform note:** The source calls the Fortran LAPACK symbol `dsyev_` directly. Its symbol naming and calling convention must be compatible with the installed LAPACK implementation. Other operating systems or LAPACK distributions may require different linking or an appropriate LAPACK C interface.

## 10. Numerical Considerations and Limitations

The following implementation details are important when interpreting the calculated energy levels and wavefunctions.

- The computational domain extends from -2L to 4L, giving a total width of 6L.
- The sine basis functions vanish at both domain boundaries, imposing zero-valued boundary conditions at the finite endpoints.
- The index-zero basis function is identically zero and produces an artificial zero eigenvalue, which the output routine skips.
- The wavefunction reconstruction does not explicitly apply the normalization factor sqrt(2/D). Therefore, the exported wavefunction amplitudes should not automatically be interpreted as normalized probability amplitudes.
- The integration grid contains 249 intervals, whereas composite Boole integration requires groups of four intervals. The current loop integrates 248 intervals and leaves the final interval out.
- The numerical potential matrix is divided by D, while normalized sine basis functions would require a factor of 2/D.
- The kinetic-energy diagonal uses a denominator of 8*m_e*L^2, which corresponds to an effective box width of 2L. However, the sine basis functions use a domain width of 6L. The kinetic-energy matrix is therefore inconsistent with the spatial basis definition.

### Important note on physical accuracy

The project implements the structure of a spectral Hamiltonian method, but the inconsistencies between the kinetic-energy scaling, potential-matrix normalization, and spatial basis must be addressed before treating the calculated eigenvalues and wavefunctions as quantitatively accurate solutions of the stated Schrödinger problem.

These limitations do not change the fact that the project demonstrates Hamiltonian construction, numerical quadrature, and matrix eigenvalue computation. They identify areas for further numerical refinement.

## 11. Project Structure

The repository is organized as follows:

```text
QuantumSpectralMethod/
├── README.md
├── QuantumSpectralMethod.cpp
└── QuantumSpectralMethodPresentation.pptx
```

The PowerPoint presentation accompanies the source code.

## 12. References

1. **LAPACK – DSYEV Routine**

   Reference documentation for the symmetric eigenvalue solver used to calculate the Hamiltonian eigenvalues and eigenvectors.

   https://www.netlib.org/lapack/explore-html-3.6.1/d2/d8a/group__double_s__yeigen_ga442c43fca5493590f8f26cf42fed4044.html

2. P. V. Ubale, "Numerical Solution of Boole's Rule in Numerical Integration by Using General Quadrature Formula," *The Bulletin of Society for Mathematical Services and Standards*, vol. 2, pp. 1–4, 2012.

   https://www.researchgate.net/publication/289643150_Numerical_Solution_of_Booles_Rule_in_Numerical_Integration_by_Using_General_Quadrature_Formula

---

**Technologies and concepts:** C++ | Quantum Mechanics | Schrödinger Equation | Hamiltonian Matrix | Spectral Methods | Numerical Integration | Boole's Rule | Eigenvalue Decomposition | LAPACK | BLAS | Wavefunction Reconstruction | Scientific Computing
