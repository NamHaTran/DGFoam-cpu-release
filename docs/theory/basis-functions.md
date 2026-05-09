# Basis Functions

This page describes the modal basis functions used in DGFoam.

The implementation is located in:

```text
src/math/basisFunctions/basisFunctions.H
```

The basis-function utilities are used to evaluate:

- modal basis values,
- derivatives with respect to reference coordinates,
- number of basis functions for each cell type,
- high-order modal shell indices for sensors and limiters.

The supported DG cell types are:

- hexahedron,
- prism,
- pyramid,
- tetrahedron.

---

## 1. Role of basis functions in DG

In the Discontinuous Galerkin method, the solution inside each cell is represented by a polynomial expansion.

For a scalar variable \(q\):

\[
q_h(\boldsymbol{\eta}, t)
=
\sum_{m=0}^{N_p-1}
q_m(t)
\psi_m(\boldsymbol{\eta})
\]

where:

| Symbol | Meaning |
|---|---|
| \(q_h\) | DG approximation inside one cell |
| \(\boldsymbol{\eta}\) | Reference coordinate |
| \(q_m\) | Degree of freedom |
| \(\psi_m\) | Modal basis function |
| \(N_p\) | Number of basis functions |

For a vector of conservative variables:

\[
\mathbf{Q}_h(\boldsymbol{\eta}, t)
=
\sum_{m=0}^{N_p-1}
\mathbf{Q}_m(t)
\psi_m(\boldsymbol{\eta})
\]

The basis functions are evaluated on reference cells.  
The physical-cell derivatives are obtained by applying the geometric transformation from reference coordinates to physical coordinates.

---

## 2. Reference coordinates

The basis functions are defined in reference coordinates:

\[
\boldsymbol{\eta}
=
(\eta_1, \eta_2, \eta_3)
\]

In the implementation, these coordinates are stored in an OpenFOAM `vector`.

For hexahedral cells, the code names them as:

\[
(x,y,z)
\in [-1,1]^3
\]

For prism, pyramid, and tetrahedral cells, the code uses collapsed coordinates:

\[
(\eta_1,\eta_2,\eta_3)
\]

The collapsed-coordinate formulation allows simplex and mixed cell types to be represented using tensor-product-like Jacobi polynomial expressions.

---

## 3. Polynomial basis and Jacobi polynomials

DGFoam uses modal basis functions based on Legendre and Jacobi polynomials.

Legendre polynomials are a special case of Jacobi polynomials:

\[
P_n(x)
=
P_n^{0,0}(x)
\]

The implementation uses:

```cpp
boost::math::jacobi
boost::math::jacobi_prime
```

to evaluate:

\[
P_n^{\alpha,\beta}(\eta)
\]

and its derivative:

\[
\frac{d}{d\eta}P_n^{\alpha,\beta}(\eta)
\]

The computed output arrays are:

| Output array | Meaning |
|---|---|
| `basis` | Basis-function values |
| `dBasis_dx` or `dBasis_deta1` | Derivative with respect to first reference coordinate |
| `dBasis_dy` or `dBasis_deta2` | Derivative with respect to second reference coordinate |
| `dBasis_dz` or `dBasis_deta3` | Derivative with respect to third reference coordinate |

---

## 4. Number of basis functions

The function:

```cpp
getNumBasis(pOrder, type)
```

returns the number of modal basis functions for a given polynomial order and cell type.

The number of basis functions depends on the index constraints used by each reference-cell topology.

---

## 5. Hexahedral basis

The hexahedral basis is evaluated by:

```cpp
computeHexBasisAndDerivatives
```

The reference domain is:

\[
(x,y,z) \in [-1,1]^3
\]

The basis is constructed from tensor products of Legendre polynomials:

\[
\psi_{i,j,k}(x,y,z)
=
P_i(x)P_j(y)P_k(z)
\]

with the index constraint:

\[
i+j+k \le p
\]

The implemented loop ordering is:

\[
i = 0,\ldots,p
\]

\[
j = 0,\ldots,p-i
\]

\[
k = 0,\ldots,p-i-j
\]

Therefore, the number of basis functions is:

\[
N_p
=
\sum_{i=0}^{p}
\sum_{j=0}^{p-i}
\sum_{k=0}^{p-i-j}
1
\]

which is equivalent to:

\[
N_p
=
\frac{(p+1)(p+2)(p+3)}{6}
\]

The derivatives are:

\[
\frac{\partial \psi_{i,j,k}}{\partial x}
=
P_i'(x)P_j(y)P_k(z)
\]

\[
\frac{\partial \psi_{i,j,k}}{\partial y}
=
P_i(x)P_j'(y)P_k(z)
\]

\[
\frac{\partial \psi_{i,j,k}}{\partial z}
=
P_i(x)P_j(y)P_k'(z)
\]

> Note: The source comments describe an \(L^2\)-orthonormal scaling, but the current implementation sets the normalization factor to `1.0`.

---

## 6. Prism basis

The prism basis is evaluated by:

```cpp
computePrismBasisAndDerivatives
```

The prism basis combines:

- a Legendre polynomial in the \(\eta_1\) direction,
- a triangular collapsed basis in the \((\eta_2,\eta_3)\) directions.

The basis has the form:

\[
\psi_{i,j,k}(\eta_1,\eta_2,\eta_3)
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
\left(
\frac{1-\eta_3}{2}
\right)^j
P_k^{2j+1,0}(\eta_3)
\]

with index constraints:

\[
0 \le i \le p
\]

\[
0 \le j \le p
\]

\[
0 \le k \le p-j
\]

The implemented loop ordering is:

\[
i = 0,\ldots,p
\]

\[
j = 0,\ldots,p
\]

\[
k = 0,\ldots,p-j
\]

Therefore, the number of basis functions is:

\[
N_p
=
\sum_{i=0}^{p}
\sum_{j=0}^{p}
\sum_{k=0}^{p-j}
1
\]

which is equivalent to:

\[
N_p
=
(p+1)\frac{(p+1)(p+2)}{2}
\]

or:

\[
N_p
=
\frac{(p+1)^2(p+2)}{2}
\]

Define:

\[
S_j(\eta_3)
=
\left(
\frac{1-\eta_3}{2}
\right)^j
\]

Then:

\[
\psi_{i,j,k}
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
S_j(\eta_3)
P_k^{2j+1,0}(\eta_3)
\]

The derivative with respect to \(\eta_3\) is:

\[
\frac{\partial \psi_{i,j,k}}{\partial \eta_3}
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
\left[
S_j(\eta_3)
\frac{d}{d\eta_3}
P_k^{2j+1,0}(\eta_3)
+
P_k^{2j+1,0}(\eta_3)
\frac{dS_j}{d\eta_3}
\right]
\]

with:

\[
\frac{dS_j}{d\eta_3}
=
-\frac{j}{2}
\left(
\frac{1-\eta_3}{2}
\right)^{j-1}
\]

for \(j>0\), and zero for \(j=0\).

> Note: The source comments describe an \(L^2\)-orthonormal scaling, but the current implementation sets the normalization factor to `1.0`.

---

## 7. Pyramid basis

The pyramid basis is evaluated by:

```cpp
computePyramidBasisAndDerivatives
```

The pyramid basis uses a collapsed-coordinate formulation:

\[
\psi_{i,j,k}(\eta_1,\eta_2,\eta_3)
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
\left(
\frac{1-\eta_3}{2}
\right)^{i+j}
P_k^{2(i+j)+2,0}(\eta_3)
\]

with index ranges:

\[
0 \le k \le p
\]

\[
0 \le i \le p-k
\]

\[
0 \le j \le p-k
\]

The implemented loop ordering is:

\[
k = 0,\ldots,p
\]

\[
i = 0,\ldots,p-k
\]

\[
j = 0,\ldots,p-k
\]

Therefore, the number of basis functions is:

\[
N_p
=
\sum_{k=0}^{p}
\sum_{i=0}^{p-k}
\sum_{j=0}^{p-k}
1
\]

or:

\[
N_p
=
\sum_{k=0}^{p}
(p-k+1)^2
\]

Define:

\[
S_{i,j}(\eta_3)
=
\left(
\frac{1-\eta_3}{2}
\right)^{i+j}
\]

Then:

\[
\psi_{i,j,k}
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
S_{i,j}(\eta_3)
P_k^{2(i+j)+2,0}(\eta_3)
\]

The derivative with respect to \(\eta_3\) is:

\[
\frac{\partial \psi_{i,j,k}}{\partial \eta_3}
=
P_i^{0,0}(\eta_1)
P_j^{0,0}(\eta_2)
\left[
\frac{dS_{i,j}}{d\eta_3}
P_k^{2(i+j)+2,0}(\eta_3)
+
S_{i,j}
\frac{d}{d\eta_3}
P_k^{2(i+j)+2,0}(\eta_3)
\right]
\]

with:

\[
\frac{dS_{i,j}}{d\eta_3}
=
-\frac{i+j}{2}
\left(
\frac{1-\eta_3}{2}
\right)^{i+j-1}
\]

for \(i+j>0\), and zero for \(i+j=0\).

> Note: The source comments describe an \(L^2\)-orthonormal scaling, but the current implementation sets the normalization factor to `1.0`.

---

## 8. Tetrahedral basis

The tetrahedral basis is evaluated by:

```cpp
computeTetBasisAndDerivatives
```

The tetrahedral basis uses a collapsed-coordinate formulation:

\[
\psi_{i,j,k}(\eta_1,\eta_2,\eta_3)
=
P_i^{0,0}(\eta_1)
\left(
\frac{1-\eta_2}{2}
\right)^i
P_j^{2i+1,0}(\eta_2)
\left(
\frac{1-\eta_3}{2}
\right)^{i+j}
P_k^{2i+2j+2,0}(\eta_3)
\]

with the index constraint:

\[
i+j+k \le p
\]

The implemented loop ordering is:

\[
i = 0,\ldots,p
\]

\[
j = 0,\ldots,p-i
\]

\[
k = 0,\ldots,p-i-j
\]

Therefore, the number of basis functions is:

\[
N_p
=
\sum_{i=0}^{p}
\sum_{j=0}^{p-i}
\sum_{k=0}^{p-i-j}
1
\]

which is equivalent to:

\[
N_p
=
\frac{(p+1)(p+2)(p+3)}{6}
\]

Define:

\[
S_i(\eta_2)
=
\left(
\frac{1-\eta_2}{2}
\right)^i
\]

\[
S_{i,j}(\eta_3)
=
\left(
\frac{1-\eta_3}{2}
\right)^{i+j}
\]

Then:

\[
\psi_{i,j,k}
=
P_i^{0,0}(\eta_1)
S_i(\eta_2)
P_j^{2i+1,0}(\eta_2)
S_{i,j}(\eta_3)
P_k^{2i+2j+2,0}(\eta_3)
\]

The derivatives include product-rule contributions from the collapsed factors and the Jacobi polynomial derivatives.

> Note: The source comments describe an \(L^2\)-orthonormal scaling, but the current implementation sets the normalization factor to `1.0`.

---

## 9. High-order modal shells

The function:

```cpp
highOrderModeIndices
```

returns the indices of modal basis functions located in the highest polynomial shells.

This is useful for:

- modal sensors,
- troubled-cell indicators,
- limiters,
- artificial-diffusion sensors.

The shell definition depends on the cell topology.

For hexahedron and tetrahedron:

\[
\text{shell}(i,j,k)
=
i+j+k
\]

For prism:

\[
\text{shell}(i,j,k)
=
\max(i, j+k)
\]

For pyramid:

\[
\text{shell}(i,j,k)
=
\max(i,j)+k
\]

If `nShells = 1`, the function selects only the highest-order shell.

If `nShells > 1`, the function selects multiple high-order shells.

This avoids duplicating basis-ordering logic in sensors and limiters.

---

## 10. Basis-function ordering

The basis functions are stored in the same order as the nested loops used in the implementation.

For hexahedron and tetrahedron:

```text
for i
    for j
        for k
```

with:

\[
i+j+k \le p
\]

For prism:

```text
for i
    for j
        for k
```

with:

\[
k \le p-j
\]

For pyramid:

```text
for k
    for i
        for j
```

with:

\[
i,j \le p-k
\]

This ordering is important because the DoF index in the DG field corresponds directly to this modal basis ordering.

---

## 11. Implementation summary

The basis-function utilities provide the following functions:

| Function | Purpose |
|---|---|
| `getNumBasis` | Return number of basis functions for a cell type and polynomial order |
| `highOrderModeIndices` | Return selected high-order modal indices |
| `computeHexBasisAndDerivatives` | Evaluate hexahedral basis and derivatives |
| `computePrismBasisAndDerivatives` | Evaluate prism basis and derivatives |
| `computePyramidBasisAndDerivatives` | Evaluate pyramid basis and derivatives |
| `computeTetBasisAndDerivatives` | Evaluate tetrahedral basis and derivatives |

These functions are low-level mathematical utilities.  
They are used by higher-level DG mesh, cell, and field classes to prepare the data required for volume and surface integration.

---

## 12. Summary

The basis-function layer provides the polynomial representation used by DGFoam.

For each cell, DGFoam needs:

\[
\psi_m(\boldsymbol{\eta})
\]

\[
\frac{\partial \psi_m}{\partial \eta_1},
\quad
\frac{\partial \psi_m}{\partial \eta_2},
\quad
\frac{\partial \psi_m}{\partial \eta_3}
\]

These values are evaluated at Gauss points and then used to compute:

- solution values,
- gradients,
- volume integrals,
- surface integrals,
- mass projection,
- high-order modal sensors.

The current implementation supports hexahedron, prism, pyramid, and tetrahedron cell types.
