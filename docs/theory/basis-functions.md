# Basis Functions

This page describes the modal basis functions used in DGFoam.

The implementation is located in:

```text
src/math/basisFunctions/basisFunctions.H
```

The basis-function utilities are used to evaluate:

- modal basis values,
- derivatives with respect to collapsed or reference coordinates,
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
| \(\boldsymbol{\eta}\) | Collapsed coordinate |
| \(q_m\) | Degree of freedom |
| \(\psi_m\) | Modal basis function |
| \(N_p\) | Number of basis functions (degree of freedom) |

For a vector of dependent variables:

\[
\mathbf{Q}_h(\boldsymbol{\eta}, t)
=
\sum_{m=0}^{N_p-1}
\mathbf{Q}_m(t)
\psi_m(\boldsymbol{\eta})
\]

The basis functions are evaluated in collapsed coordinates.  
The physical-cell derivatives are obtained by applying the geometric transformation from collapsed coordinates to physical coordinates.

---

## 2. Coordinate systems

DGFoam uses three coordinate systems when evaluating basis functions and integrals.

The first one is the physical coordinate system:

\[
\mathbf{x}
=
(x,y,z)
\]

This is the real coordinate system of the computational mesh. The actual mesh cells are located in this space.

The second one is the element reference coordinate system:

\[
\boldsymbol{\xi}
=
(\xi_1,\xi_2,\xi_3)
\]

This is where the standard reference element for each cell type is defined, such as the reference hexahedron, prism, pyramid, or tetrahedron.

The third one is the collapsed coordinate system:

\[
\boldsymbol{\eta}
=
(\eta_1,\eta_2,\eta_3)
\]

This is the coordinate system where the modal basis functions are built and evaluated. In this space, DGFoam uses the reference hexahedral domain:

\[
\boldsymbol{\eta}
\in
[-1,1]^3
\]

The non-hexahedral elements are connected to this collapsed hexahedral coordinate system by reference-coordinate transformations. For example, prism, pyramid, and tetrahedral reference elements are mapped through collapsed-coordinate transformations between \(\boldsymbol{\eta}\)-space and \(\boldsymbol{\xi}\)-space.

This design lets DGFoam use a common hexahedral integration domain for all supported cell types. Cell integrals are evaluated in \(\boldsymbol{\eta}\)-space and then transformed to the physical cell using the appropriate reference and geometric Jacobians.

Conceptually:

```text
collapsed coordinate eta
        ↓
element reference coordinate xi
        ↓
physical coordinate x
```

For hexahedral cells, the collapsed coordinate and element reference coordinate are the same. For prism, pyramid, and tetrahedral cells, the collapsed-coordinate formulation allows these element types to be represented using tensor-product-like Jacobi polynomial expressions.

---

## 3. Polynomial basis and Jacobi polynomials

DGFoam uses modal basis functions based on Legendre and Jacobi polynomials.

Legendre polynomials are a special case of Jacobi polynomials:

\[
P_n(\eta)
=
P_n^{0,0}(\eta)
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

---

## 4. Hexahedral basis

The hexahedral basis is evaluated by:

```cpp
computeHexBasisAndDerivatives
```

The reference domain is:

\[
(\eta_1,\eta_2,\eta_3) \in [-1,1]^3
\]

The basis is constructed from tensor products of Legendre polynomials:

\[
\psi_{i,j,k}(\eta_1,\eta_2,\eta_3)
=
P_i(\eta_1)P_j(\eta_2)P_k(\eta_3)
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
\frac{\partial \psi_{i,j,k}}{\partial \eta_1}
=
P_i'(\eta_1)P_j(\eta_2)P_k(\eta_3)
\]

\[
\frac{\partial \psi_{i,j,k}}{\partial \eta_2}
=
P_i(\eta_1)P_j'(\eta_2)P_k(\eta_3)
\]

\[
\frac{\partial \psi_{i,j,k}}{\partial \eta_3}
=
P_i(\eta_1)P_j(\eta_2)P_k'(\eta_3)
\]

---

## 5. Prism basis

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

---

## 6. Pyramid basis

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

---

## 7. Tetrahedral basis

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

---

## 8. Summary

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
