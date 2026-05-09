# DG Formulation

This page describes the Discontinuous Galerkin formulation used as the numerical foundation of DGFoam.

The purpose of this page is to explain the mathematical structure behind the solver implementation:

```text
conservation law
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

## 1. Conservation-law form

Consider a general conservation law:

\[
\frac{\partial \mathbf{Q}}{\partial t}
+
\nabla \cdot \mathbf{F}(\mathbf{Q}, \nabla \mathbf{Q})
=
\mathbf{S}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}\) | Conservative variable vector |
| \(\mathbf{F}\) | Total flux |
| \(\mathbf{S}\) | Source term |

The flux can be separated into convective and diffusive parts:

\[
\mathbf{F}
=
\mathbf{F}_{c}(\mathbf{Q})
-
\mathbf{F}_{v}(\mathbf{Q}, \nabla \mathbf{Q})
\]

Therefore, the equation can also be written as:

\[
\frac{\partial \mathbf{Q}}{\partial t}
+
\nabla \cdot \mathbf{F}_{c}(\mathbf{Q})
-
\nabla \cdot \mathbf{F}_{v}(\mathbf{Q}, \nabla \mathbf{Q})
=
\mathbf{S}
\]

In DGFoam, the conservative variables are approximated locally inside each cell.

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
\mathbf{Q}_h(\mathbf{x}, t)
=
\sum_{j=0}^{N_p-1}
\mathbf{Q}_{j}^{e}(t)
\phi_j^{e}(\mathbf{x})
\quad
\text{for}
\quad
\mathbf{x} \in \Omega_e
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}_h\) | DG approximation of the conservative variable |
| \(\mathbf{Q}_{j}^{e}\) | DoF coefficient in cell \(e\) |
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
\frac{\partial \mathbf{Q}}{\partial t}
+
\nabla \cdot \mathbf{F}
=
\mathbf{S}
\]

multiply by \(\phi_i^e\) and integrate over \(\Omega_e\):

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{Q}_h}{\partial t}
\, d\Omega
+
\int_{\Omega_e}
\phi_i^e
\nabla \cdot \mathbf{F}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i^e
\mathbf{S}_h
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
\frac{\partial \mathbf{Q}_h}{\partial t}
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
\mathbf{S}_h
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
\frac{\partial \mathbf{Q}_h}{\partial t}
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
\mathbf{S}_h
\, d\Omega
\]

This equation is written for every basis function \(\phi_i^e\) in every cell.

---

## 6. Mass matrix

Substitute the local approximation:

\[
\mathbf{Q}_h(\mathbf{x}, t)
=
\sum_{j=0}^{N_p-1}
\mathbf{Q}_{j}^{e}(t)
\phi_j^{e}(\mathbf{x})
\]

into the time-derivative term:

\[
\int_{\Omega_e}
\phi_i^e
\frac{\partial \mathbf{Q}_h}{\partial t}
\, d\Omega
=
\sum_{j=0}^{N_p-1}
\left(
\int_{\Omega_e}
\phi_i^e
\phi_j^e
\, d\Omega
\right)
\frac{d\mathbf{Q}_{j}^{e}}{dt}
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

Then the time term becomes:

\[
\sum_{j=0}^{N_p-1}
M_{ij}^{e}
\frac{d\mathbf{Q}_{j}^{e}}{dt}
\]

In matrix form:

\[
\mathbf{M}^{e}
\frac{d\mathbf{Q}^{e}}{dt}
=
\mathbf{R}^{e}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}^{e}\) | Local mass matrix of cell \(e\) |
| \(\mathbf{Q}^{e}\) | Vector of DoFs in cell \(e\) |
| \(\mathbf{R}^{e}\) | Local residual vector |

In DGFoam, the mass-matrix operation or mass projection is handled by built-in DG components.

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
\mathbf{Q}^{-}
\quad
\text{and}
\quad
\mathbf{Q}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}^{-}\) | Owner-side state |
| \(\mathbf{Q}^{+}\) | Neighbour-side state |

The numerical flux is written as:

\[
\mathbf{F}^{*}
=
\mathbf{F}^{*}
\left(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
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
\mathbf{Q}^{+}_{b}
=
\mathcal{B}
\left(
\mathbf{Q}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}^{-}\) | Internal boundary-face state |
| \(\mathbf{Q}^{+}_{b}\) | Boundary or ghost state |
| \(\mathcal{B}\) | Boundary-condition operator |

The numerical flux is then computed as:

\[
\mathbf{F}^{*}
=
\mathbf{F}^{*}
\left(
\mathbf{Q}^{-},
\mathbf{Q}^{+}_{b},
\mathbf{n}
\right)
\]

This is why boundary conditions in DGFoam are closely connected to face states and numerical fluxes.

---

## 11. Semi-discrete residual form

Combining the mass matrix, volume residual, surface residual, and source residual gives:

\[
\mathbf{M}^{e}
\frac{d\mathbf{Q}^{e}}{dt}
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

depending on the sign convention used in the implementation.

A practical implementation often stores the residual in the form:

\[
\frac{d\mathbf{Q}^{e}}{dt}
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
\mathbf{F}_{c}(\mathbf{Q})
\]

The diffusive part depends on:

\[
\mathbf{F}_{v}(\mathbf{Q}, \nabla \mathbf{Q})
\]

The source part depends on:

\[
\mathbf{S}(\mathbf{Q}, \mathbf{x}, t)
\]

In DGFoam, these terms are intended to be handled by built-in DG classes so that new equations can reuse the same assembly structure.

---

## 13. Auxiliary equations for gradients

Diffusive terms require gradients.

For example, a viscous flux may depend on:

\[
\nabla \mathbf{Q}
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
\mathbf{G}
=
\nabla \mathbf{Q}
\]

In weak form, for each test function \(\phi_i\):

\[
\int_{\Omega_e}
\phi_i
\mathbf{G}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i
\nabla \mathbf{Q}_h
\, d\Omega
\]

After integration by parts:

\[
\int_{\Omega_e}
\phi_i
\mathbf{G}_h
\, d\Omega
=
\int_{\partial \Omega_e}
\phi_i
\mathbf{Q}^{*}
\mathbf{n}
\, d\Gamma
-
\int_{\Omega_e}
\nabla \phi_i
\mathbf{Q}_h
\, d\Omega
\]

where \(\mathbf{Q}^{*}\) is a numerical trace for the variable.

This type of auxiliary reconstruction is useful for viscous and thermal terms.

---

## 14. Time integration

After spatial discretization, the global system can be written as:

\[
\mathbf{M}
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{R}(\mathbf{Q}_h)
\]

For explicit time integration:

\[
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{Q}_h)
\]

A single explicit update can be written as:

\[
\mathbf{Q}_h^{n+1}
=
\mathbf{Q}_h^{n}
+
\Delta t
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{Q}_h^{n})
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
| DoF coefficient \(\mathbf{Q}_i^e\) | DG field degree of freedom |
| Cell Gauss integral | Volume integration operator |
| Face Gauss integral | Surface integration operator |
| Numerical flux \(\mathbf{F}^{*}\) | Flux-solver class |
| Boundary trace \(\mathbf{Q}_b^+\) | Boundary-field class |
| Residual \(\mathbf{R}\) | PDE-term assembly |
| Mass matrix \(\mathbf{M}\) | Mass projection |
| Time update | Time-discretization class |

This design allows DGFoam to keep the solver workflow readable while delegating the detailed numerical operations to built-in classes.

---

## 16. Summary

The DG formulation used by DGFoam can be summarized as:

\[
\mathbf{Q}_h
=
\sum_{j=0}^{N_p-1}
\mathbf{Q}_j \phi_j
\]

\[
\mathbf{M}
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{R}_{vol}
-
\mathbf{R}_{surf}
+
\mathbf{R}_{src}
\]

\[
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{Q}_h)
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
