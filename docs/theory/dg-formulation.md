# DG Formulation

This page describes the Discontinuous Galerkin formulation used as the numerical foundation of DGFoam.

The purpose of this page is to explain the mathematical structure behind the solver implementation:

```text
transport equation
      ↓
local polynomial approximation
      ↓
weak formulation
      ↓
volume and surface integrals
      ↓
semi-discrete DoF equations
      ↓
time integration
```

This page focuses on the general DG formulation.  
Equation-specific details for `DGCompressibleFoam` are described in the governing-equations section.

---

## 1. Transport equation

Consider a general transport equation:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}(\mathbf{U}, \nabla \mathbf{U})
=
\mathbf{Src}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}\) | Dependent variable, or vector of dependent variables |
| \(\mathbf{F}\) | Total flux |
| \(\mathbf{Src}\) | Source term |

The flux can be separated into convective and diffusive parts:

\[
\mathbf{F}
=
\mathbf{F}_{c}(\mathbf{U})
+
\mathbf{F}_{d}(\mathbf{U}, \nabla \mathbf{U})
\]

Therefore, the equation can also be written as:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}_{c}(\mathbf{U})
+
\nabla \cdot \mathbf{F}_{d}(\mathbf{U}, \nabla \mathbf{U})
=
\mathbf{Src}
\]

In this convention, any physical minus signs in viscous or diffusive terms are
included inside \(\mathbf{F}_{d}\) itself.

Depending on the equation being solved, \(\mathbf{U}\) may represent one transported variable or a collection of dependent variables, such as velocity, pressure, density, energy, or other fields.

In DGFoam, the dependent variables are approximated locally inside each cell.

---

## 2. Mesh partition

The physical domain \(\Omega\) is divided into non-overlapping cells:

\[
\Omega
=
\bigcup_{e=1}^{N_{el}} \Omega_e
\]

where:

| Symbol | Meaning |
|---|---|
| \(\Omega\) | Computational domain |
| \(\Omega_e\) | One mesh cell or element |
| \(N_{el}\) | Number of cells |

The cells do not overlap:

\[
\Omega_i \cap \Omega_j = \emptyset
\quad
\text{for}
\quad
i \ne j
\]

The boundary of a cell is denoted as:

\[
\partial \Omega_e
\]

In DGFoam, the cell and face geometry is built from the OpenFOAM mesh, then extended with DG-specific information such as reference coordinates, Gauss points, basis functions, Jacobians, and face-normal data.

---

## 3. Local approximation space

In DG methods, the solution is approximated independently inside each cell.

For a polynomial order \(p\), the local approximation space in cell \(\Omega_e\) is:

\[
V_h^p(\Omega_e)
=
\left\{
q_h:
q_h|_{\Omega_e}
\in
\mathcal{P}^{p}(\Omega_e)
\right\}
\]

where:

| Symbol | Meaning |
|---|---|
| \(V_h^p\) | DG approximation space |
| \(\mathcal{P}^{p}\) | Polynomial space of order \(p\) |
| \(q_h\) | Approximate solution |

For each cell, the approximate solution is expanded using local basis functions:

\[
\mathbf{U}_h(\mathbf{x}, t)
=
\sum_{j=0}^{N_p-1}
\mathbf{U}_{j}^{e}(t)
\phi_j^{e}(\mathbf{x})
\quad
\text{for}
\quad
\mathbf{x} \in \Omega_e
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}_h\) | DG approximation of the dependent variable |
| \(\mathbf{U}_{j}^{e}\) | DoF coefficient in cell \(e\) |
| \(\phi_j^{e}\) | Local basis function |
| \(N_p\) | Number of basis functions or DoFs in the cell |

Because the basis is local to each cell, two neighbouring cells may have different solution values on the same face.  
This discontinuity is one of the main features of DG methods.

---

## 4. Test functions

In the Galerkin formulation, the test functions are chosen from the same local polynomial space as the trial solution.

For each cell \(\Omega_e\), use:

\[
\phi_i^{e}(\mathbf{x}),
\quad
i = 0, 1, ..., N_p-1
\]

as test functions.

The governing equation is multiplied by \(\phi_i^e\) and integrated over the cell.

---

## 5. Weak form in one cell

Starting from:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}
=
\mathbf{Src}
\]

multiply by \(\phi_i^e\) and integrate over \(\Omega_e\):

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
+
\int_{\Omega_e}
\phi_i^e
\nabla \cdot \mathbf{F}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i^e
\mathbf{Src}_h
\, d\Omega
\]

Apply integration by parts to the flux-divergence term:

\[
\int_{\Omega_e}
\phi_i^e
\nabla \cdot \mathbf{F}_h
\, d\Omega
=
\int_{\partial \Omega_e}
\phi_i^e
\mathbf{F}_h \cdot \mathbf{n}
\, d\Gamma
-
\int_{\Omega_e}
\nabla \phi_i^e
\cdot
\mathbf{F}_h
\, d\Omega
\]

Substituting this into the weak form gives:

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
-
\int_{\Omega_e}
\nabla \phi_i^e
\cdot
\mathbf{F}_h
\, d\Omega
+
\int_{\partial \Omega_e}
\phi_i^e
\mathbf{F}_h \cdot \mathbf{n}
\, d\Gamma
=
\int_{\Omega_e}
\phi_i^e
\mathbf{Src}_h
\, d\Omega
\]

The physical face flux is replaced by a numerical flux:

\[
\mathbf{F}_h \cdot \mathbf{n}
\quad
\rightarrow
\quad
\mathbf{F}^{*}
\cdot \mathbf{n}
\]

Therefore, the DG weak form becomes:

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
-
\int_{\Omega_e}
\nabla \phi_i^e
\cdot
\mathbf{F}_h
\, d\Omega
+
\int_{\partial \Omega_e}
\phi_i^e
\mathbf{F}^{*}
\cdot \mathbf{n}
\, d\Gamma
=
\int_{\Omega_e}
\phi_i^e
\mathbf{Src}_h
\, d\Omega
\]

This equation is written for every basis function \(\phi_i^e\) in every cell.

---

## 6. Mass matrix

Substitute the local approximation:

\[
\mathbf{U}_h(\mathbf{x}, t)
=
\sum_{j=0}^{N_p-1}
\mathbf{U}_{j}^{e}(t)
\phi_j^{e}(\mathbf{x})
\]

into the time-derivative term:

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
=
\sum_{j=0}^{N_p-1}
\left(
\int_{\Omega_e}
\phi_i^e
\phi_j^e
\, d\Omega
\right)
\frac{d\mathbf{U}_{j}^{e}}{dt}
\]

Define the local mass matrix:

\[
M_{ij}^{e}
=
\int_{\Omega_e}
\phi_i^e
\phi_j^e
\, d\Omega
\]

DGFoam uses an orthogonal basis. Therefore, different basis functions are orthogonal inside each cell:

\[
M_{ij}^{e}
=
0
\quad
\text{for}
\quad
i \ne j
\]

As a result, the local mass matrix is diagonal:

\[
\mathbf{M}^{e}
=
\text{diag}
\left(
M_{00}^{e},
M_{11}^{e},
...,
M_{N_p-1,N_p-1}^{e}
\right)
\]

Then the time term becomes:

\[
\sum_{j=0}^{N_p-1}
M_{ij}^{e}
\frac{d\mathbf{U}_{j}^{e}}{dt}
\]

In matrix form:

\[
\mathbf{M}^{e}
\frac{d\mathbf{U}^{e}}{dt}
=
\mathbf{R}^{e}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}^{e}\) | Local mass matrix of cell \(e\) |
| \(\mathbf{U}^{e}\) | Vector of DoFs in cell \(e\) |
| \(\mathbf{R}^{e}\) | Local residual vector |

Because \(\mathbf{M}^{e}\) is diagonal, solving

\[
\mathbf{M}^{e}
\frac{d\mathbf{U}^{e}}{dt}
=
\mathbf{R}^{e}
\]

is straightforward: each DoF is divided by its corresponding diagonal mass entry. In DGFoam, this mass-matrix operation or mass projection is handled by built-in DG components.

---

## 7. Volume residual

The volume residual comes from the cell integral:

\[
\int_{\Omega_e}
\nabla \phi_i^e
\cdot
\mathbf{F}_h
\, d\Omega
\]

Using Gauss quadrature:

\[
\int_{\Omega_e}
\nabla \phi_i^e
\cdot
\mathbf{F}_h
\, d\Omega
\approx
\sum_{g=1}^{N_g}
w_g
\left[
\nabla \phi_i^e(\mathbf{x}_g)
\cdot
\mathbf{F}_h(\mathbf{x}_g)
\right]
J_g
\]

where:

| Symbol | Meaning |
|---|---|
| \(N_g\) | Number of cell Gauss points |
| \(w_g\) | Gauss weight |
| \(\mathbf{x}_g\) | Cell Gauss-point location |
| \(J_g\) | Jacobian determinant or geometric scaling |

Conceptually, the volume computation is:

```text
for each cell:
    for each cell Gauss point:
        evaluate basis functions
        evaluate basis gradients
        evaluate solution
        evaluate flux
        accumulate volume residual
```

In implementation, this contribution is handled by built-in PDE-term classes and volume-integration operators.

---

## 8. Surface residual

The surface residual comes from the face integral:

\[
\int_{\partial \Omega_e}
\phi_i^e
\mathbf{F}^{*}
\cdot \mathbf{n}
\, d\Gamma
\]

For a cell with faces \(f\), this can be written as:

\[
\sum_{f \in \partial \Omega_e}
\int_{f}
\phi_i^e
\mathbf{F}^{*}
\cdot \mathbf{n}_{f}
\, d\Gamma
\]

Using face Gauss quadrature:

\[
\sum_{f \in \partial \Omega_e}
\sum_{g=1}^{N_{g,f}}
w_{f,g}
\phi_i^e(\mathbf{x}_{f,g})
\left[
\mathbf{F}^{*}(\mathbf{x}_{f,g})
\cdot
\mathbf{n}_{f,g}
\right]
J_{f,g}
\]

where:

| Symbol | Meaning |
|---|---|
| \(N_{g,f}\) | Number of Gauss points on face \(f\) |
| \(w_{f,g}\) | Face Gauss weight |
| \(\mathbf{x}_{f,g}\) | Face Gauss-point location |
| \(\mathbf{n}_{f,g}\) | Face normal at the Gauss point |
| \(J_{f,g}\) | Face geometric scaling |

Conceptually:

```text
for each face:
    evaluate owner-side state
    evaluate neighbour-side or boundary state
    compute numerical flux
    accumulate surface residual
```

In DGFoam, face values, boundary states, and numerical fluxes are handled by reusable DG field, boundary, and flux-solver classes.

---

## 9. Numerical flux

Because the DG solution is discontinuous across faces, the face flux cannot be evaluated from a single state.

For an internal face, two states exist:

\[
\mathbf{U}^{-}
\quad
\text{and}
\quad
\mathbf{U}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}^{-}\) | Owner-side state |
| \(\mathbf{U}^{+}\) | Neighbour-side state |

The numerical flux is written as:

\[
\mathbf{F}^{*}
=
\mathbf{F}^{*}
\left(
\mathbf{U}^{-},
\mathbf{U}^{+},
\mathbf{n}
\right)
\]

The numerical flux has two main roles:

1. couple neighbouring cells,
2. provide stable upwind information for wave propagation.

For compressible flows, the convective numerical flux may be based on approximate Riemann solvers such as:

- Rusanov,
- HLL,
- HLLC,
- Roe.

The exact available fluxes depend on the implemented DGFoam flux-solver classes.

---

## 10. Boundary faces

For a boundary face, there is no neighbouring cell.

Therefore, the external state is constructed from the boundary condition:

\[
\mathbf{U}^{+}_{b}
=
\mathcal{B}
\left(
\mathbf{U}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}^{-}\) | Internal boundary-face state |
| \(\mathbf{U}^{+}_{b}\) | Boundary or ghost state |
| \(\mathcal{B}\) | Boundary-condition operator |

The numerical flux is then computed as:

\[
\mathbf{F}^{*}
=
\mathbf{F}^{*}
\left(
\mathbf{U}^{-},
\mathbf{U}^{+}_{b},
\mathbf{n}
\right)
\]

This is why boundary conditions in DGFoam are closely connected to face states and numerical fluxes.

---

## 11. Semi-discrete residual form

Combining the mass matrix, volume residual, surface residual, and source residual gives:

\[
\mathbf{M}^{e}
\frac{d\mathbf{U}^{e}}{dt}
=
\mathbf{R}^{e}
\]

The local residual can be written as:

\[
\mathbf{R}^{e}
=
\mathbf{R}_{vol}^{e}
-
\mathbf{R}_{surf}^{e}
+
\mathbf{R}_{src}^{e}
\]

A practical implementation often stores the residual in the form:

\[
\frac{d\mathbf{U}^{e}}{dt}
=
(\mathbf{M}^{e})^{-1}
\mathbf{R}^{e}
\]

or applies an equivalent mass-projection operation.

In DGFoam, this structure maps naturally to:

```text
volume contribution
surface contribution
source contribution
mass projection
time update
```

---

## 12. Convective and diffusive separation

For compressible Navier-Stokes equations, the residual is often separated into:

\[
\mathbf{R}^{e}
=
\mathbf{R}_{c}^{e}
+
\mathbf{R}_{d}^{e}
+
\mathbf{R}_{s}^{e}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{R}_{c}^{e}\) | Convective residual |
| \(\mathbf{R}_{d}^{e}\) | Diffusive or viscous residual |
| \(\mathbf{R}_{s}^{e}\) | Source residual |

The convective part mainly depends on:

\[
\mathbf{F}_{c}(\mathbf{U})
\]

The diffusive part depends on:

\[
\mathbf{F}_{d}(\mathbf{U}, \nabla \mathbf{U})
\]

The source part depends on:

\[
\mathbf{Src}(\mathbf{U}, \mathbf{x}, t)
\]

In DGFoam, these terms are intended to be handled by built-in DG classes so that new equations can reuse the same assembly structure.

---

## 13. Auxiliary equations for gradients

Diffusive terms require gradients.

For example, a viscous flux may depend on:

\[
\nabla \mathbf{U}
\]

or on primitive gradients such as:

\[
\nabla \mathbf{u},
\quad
\nabla T,
\quad
\nabla p
\]

In a DG method, these gradients may be reconstructed using auxiliary equations.

A general auxiliary gradient equation can be written as:

\[
\mathbf{S}
=
\nabla \mathbf{U}
\]

In weak form, for each test function \(\phi_i\):

\[
\int_{\Omega_e}
\phi_i
\mathbf{S}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i
\nabla \mathbf{U}_h
\, d\Omega
\]

After integration by parts:

\[
\int_{\Omega_e}
\phi_i
\mathbf{S}_h
\, d\Omega
=
\int_{\partial \Omega_e}
\phi_i
\mathbf{U}^{*}
\mathbf{n}
\, d\Gamma
-
\int_{\Omega_e}
\nabla \phi_i
\mathbf{U}_h
\, d\Omega
\]

where \(\mathbf{U}^{*}\) is a numerical trace for the variable.

This type of auxiliary reconstruction is useful for viscous and thermal terms.

---

## 14. Time integration

After spatial discretization, the global system can be written as:

\[
\mathbf{M}
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{R}(\mathbf{U}_h)
\]

For explicit time integration:

\[
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}_h)
\]

A single explicit update can be written as:

\[
\mathbf{U}_h^{n+1}
=
\mathbf{U}_h^{n}
+
\Delta t
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}_h^{n})
\]

For multi-stage Runge-Kutta methods, the residual is evaluated several times within one time step.

Conceptually:

```text
for each stage:
    compute residual
    apply mass projection
    update stage solution
```

The time-integration details are handled by DGFoam time-discretization classes.

---

## 15. Implementation map in DGFoam

The DG formulation maps to DGFoam components as follows:

| Mathematical concept | DGFoam implementation concept |
|---|---|
| Cell \(\Omega_e\) | DG geometric cell |
| Face \(f\) | DG geometric face |
| Basis function \(\phi_i\) | Reference-cell basis function |
| DoF coefficient \(\mathbf{U}_i^e\) | DG field degree of freedom |
| Cell Gauss integral | Volume integration operator |
| Face Gauss integral | Surface integration operator |
| Numerical flux \(\mathbf{F}^{*}\) | Flux-solver class |
| Boundary trace \(\mathbf{U}_b^+\) | Boundary-field class |
| Residual \(\mathbf{R}\) | PDE-term assembly |
| Mass matrix \(\mathbf{M}\) | Mass projection |
| Time update | Time-discretization class |

This design allows DGFoam to keep the solver workflow readable while delegating the detailed numerical operations to built-in classes.

---

## 16. Summary

The DG formulation used by DGFoam can be summarized as:

\[
\mathbf{U}_h
=
\sum_{j=0}^{N_p-1}
\mathbf{U}_j \phi_j
\]

\[
\mathbf{M}
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{R}_{vol}
-
\mathbf{R}_{surf}
+
\mathbf{R}_{src}
\]

\[
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}_h)
\]

The main solver does not need to manually implement every mathematical operation.  
Instead, DGFoam organizes the formulation into reusable components for:

- mesh geometry,
- basis functions,
- Gauss integration,
- field storage,
- boundary conditions,
- numerical fluxes,
- PDE terms,
- mass projection,
- time integration.
