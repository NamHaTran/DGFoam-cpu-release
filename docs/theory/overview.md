# Theory Overview

This page gives a high-level overview of the numerical method used in DGFoam.

DGFoam is a **Discontinuous Galerkin (DG)** CFD solver framework developed on top of OpenFOAM.  
The current focus is compressible flow simulation and high-order CFD solver development.

The purpose of this section is not to provide a complete mathematical derivation.  
Instead, it explains the main ideas required to understand the solver structure and the implementation flow.

---

## 1. Governing equations

DGFoam is designed to solve conservation laws.

For compressible flow, the main target is the compressible Navier-Stokes-Fourier system.  
In conservative form, it can be written as:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}_{c}(\mathbf{U})
-
\nabla \cdot \mathbf{F}_{v}(\mathbf{U}, \nabla \mathbf{U})
=
\mathbf{Q}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}\) | Conservative variable vector |
| \(\mathbf{F}_{c}\) | Convective flux |
| \(\mathbf{F}_{v}\) | Viscous or diffusive flux |
| \(\mathbf{Q}\) | Source term |

For three-dimensional compressible flow, the conservative variables are commonly written as:

\[
\mathbf{U}
=
\begin{bmatrix}
\rho \\
\rho u \\
\rho v \\
\rho w \\
\rho E_c
\end{bmatrix}
\]

or equivalently:

\[
\mathbf{U}
=
\begin{bmatrix}
\rho \\
\rho \mathbf{u} \\
E
\end{bmatrix}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\rho\) | Density |
| \(\mathbf{u} = (u,v,w)\) | Velocity vector |
| \(E_c\) | Total energy per unit mass |
| \(E = \rho E_c\) | Total energy per unit volume |

---

## 2. From finite volume to DG

In a classical finite volume method, each cell usually stores one mean value of the solution.

For example, for density:

\[
\text{cell } i
\quad \rightarrow \quad
\rho_i
\]

In the DG method, the solution inside each cell is represented by a local polynomial expansion.

For a scalar field such as density:

\[
\rho_h(\mathbf{x})
=
\sum_{j=0}^{N_p-1}
\rho_j \phi_j(\mathbf{x})
\]

where:

| Symbol | Meaning |
|---|---|
| \(\rho_h\) | Approximate DG solution |
| \(\phi_j\) | Local basis function |
| \(\rho_j\) | Degree of freedom |
| \(N_p\) | Number of basis functions or DoFs in the cell |

This means each cell stores multiple **degrees of freedom (DoFs)** instead of only one cell-mean value.

The first DoF often represents the mean component.  
Higher-order DoFs represent spatial variation inside the cell.

---

## 3. Local polynomial approximation

In DGFoam, each cell has its own local polynomial approximation.

For a general variable \(q\), the approximation in one cell can be written as:

\[
q_h(\mathbf{x}, t)
=
\sum_{j=0}^{N_p-1}
q_j(t)\phi_j(\mathbf{x})
\]

where the basis functions describe the spatial shape and the coefficients \(q_j\) are the DoFs advanced by the solver.

Conceptually:

\[
\text{cell solution}
=
\text{basis functions}
+
\text{degrees of freedom}
\]

This local representation allows DGFoam to achieve high-order spatial accuracy.

For each cell, the solver needs:

- reference-cell coordinates,
- basis functions,
- basis-function gradients,
- Gauss points,
- Gauss weights,
- geometric transformation from reference cell to physical cell.

---

## 4. Weak formulation

The DG method is based on the weak form of the governing equations.

Starting from:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}
=
\mathbf{Q}
\]

the equation is multiplied by a test function \(\phi_i\) and integrated over a cell \(\Omega_e\):

\[
\int_{\Omega_e}
\phi_i
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
+
\int_{\Omega_e}
\phi_i
\nabla \cdot \mathbf{F}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i \mathbf{Src}_h
\, d\Omega
\]

After integration by parts:

\[
\int_{\Omega_e}
\phi_i
\frac{\partial \mathbf{U}_h}{\partial t}
\, d\Omega
-
\int_{\Omega_e}
\nabla \phi_i \cdot \mathbf{F}_h
\, d\Omega
+
\int_{\partial \Omega_e}
\phi_i
\mathbf{F}^{*}
\cdot \mathbf{n}
\, d\Gamma
=
\int_{\Omega_e}
\phi_i \mathbf{Src}_h
\, d\Omega
\]

where:

| Symbol | Meaning |
|---|---|
| \(\Omega_e\) | Current cell |
| \(\partial \Omega_e\) | Boundary of the current cell |
| \(\mathbf{n}\) | Outward unit normal vector |
| \(\mathbf{F}^{*}\) | Numerical flux |

This process converts the original partial differential equation into equations for the DoFs.

Conceptually:

```text
PDE in physical space
        ↓
weak form over each cell
        ↓
volume integrals + surface integrals
        ↓
semi-discrete equations for DoFs
```

---

## 5. Volume terms

Volume terms are evaluated inside each cell.

A typical volume integral has the form:

\[
\int_{\Omega_e}
\nabla \phi_i \cdot \mathbf{F}_h
\, d\Omega
\]

In practice, DGFoam evaluates this integral using Gauss quadrature:

\[
\int_{\Omega_e}
\nabla \phi_i \cdot \mathbf{F}_h
\, d\Omega
\approx
\sum_{g=1}^{N_g}
w_g
\left[
\nabla \phi_i(\mathbf{x}_g)
\cdot
\mathbf{F}_h(\mathbf{x}_g)
\right]
J_g
\]

where:

| Symbol | Meaning |
|---|---|
| \(N_g\) | Number of Gauss points |
| \(w_g\) | Gauss weight |
| \(\mathbf{x}_g\) | Gauss-point location |
| \(J_g\) | Jacobian determinant or geometric factor |

Conceptually:

```text
for each cell:
    for each cell Gauss point:
        evaluate basis functions
        evaluate solution
        evaluate fluxes
        accumulate volume contribution
```

Volume terms are mainly related to:

- convective flux contribution,
- viscous or diffusive flux contribution,
- source terms.

---

## 6. Surface terms

Surface terms are evaluated on cell faces.

A typical surface integral has the form:

\[
\int_{\partial \Omega_e}
\phi_i
\mathbf{F}^{*}
\cdot \mathbf{n}
\, d\Gamma
\]

Using face Gauss quadrature:

\[
\int_{\partial \Omega_e}
\phi_i
\mathbf{F}^{*}
\cdot \mathbf{n}
\, d\Gamma
\approx
\sum_{f \in \partial \Omega_e}
\sum_{g=1}^{N_{g,f}}
w_{f,g}
\phi_i(\mathbf{x}_{f,g})
\left[
\mathbf{F}^{*}(\mathbf{x}_{f,g})
\cdot
\mathbf{n}_{f,g}
\right]
J_{f,g}
\]

Because the DG solution is discontinuous between neighbouring cells, each internal face has two states:

\[
\mathbf{U}^{-}
\quad \text{and} \quad
\mathbf{U}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}^{-}\) | Owner-side or internal-side state |
| \(\mathbf{U}^{+}\) | Neighbour-side or external-side state |

The physical flux at the face is replaced by a numerical flux:

\[
\mathbf{F}^{*}
=
\mathbf{F}^{*}(\mathbf{U}^{-}, \mathbf{U}^{+}, \mathbf{n})
\]

Conceptually:

```text
for each face:
    get owner-side value
    get neighbour-side or boundary value
    compute numerical flux
    add contribution to owner cell
    add contribution to neighbour cell
```

---

## 7. Numerical flux

The numerical flux is one of the most important components in a DG solver.

For compressible flows, the numerical flux must correctly handle wave propagation, shocks, and discontinuities.

A general numerical flux can be written as:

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

Common convective numerical fluxes include:

- Rusanov flux,
- HLL flux,
- HLLC flux,
- Roe flux.

In DGFoam, flux solvers are implemented as separate numerical components so that different flux formulations can be tested and extended.

---

## 8. Viscous terms

For Navier-Stokes equations, viscous terms require gradients of the solution.

The viscous flux depends on:

\[
\mathbf{F}_{v}
=
\mathbf{F}_{v}(\mathbf{U}, \nabla \mathbf{U})
\]

In DG methods, gradient handling is more complex than in standard finite volume methods because the solution is discontinuous across faces.

A DG viscous discretization usually needs:

- cell-local gradients,
- face values,
- treatment of jumps across faces,
- boundary-condition contribution,
- stable surface terms.

In DGFoam, viscous-term handling is separated from the main solver structure as much as possible, so that the formulation can be modified or improved.

---

## 9. Time integration

After spatial discretization, the governing equations become a system of ordinary differential equations:

\[
\mathbf{M}
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{R}(\mathbf{U}_h)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}\) | Mass matrix |
| \(\mathbf{U}_h\) | Vector of DG DoFs |
| \(\mathbf{R}(\mathbf{U}_h)\) | Residual from volume and surface terms |

For explicit methods:

\[
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}_h)
\]

The time integration method advances the DoFs from one time level to the next.

Conceptually:

```text
current solution
      ↓
compute residual
      ↓
apply mass-matrix inverse or projection
      ↓
update solution
```

For multi-stage methods, this process is repeated for each stage.

---

## 10. Boundary conditions

In DG methods, boundary conditions are applied through face states.

For a boundary face, there is no neighbouring cell.  
Therefore, the solver must construct an external state from the boundary condition.

This can be written as:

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
| \(\mathbf{U}^{+}_{b}\) | External or ghost boundary state |
| \(\mathcal{B}\) | Boundary-condition operator |

Then the numerical flux is computed using:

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

This makes boundary conditions an important part of the surface-flux calculation.

---

## 11. Overall DG algorithm

A simplified DGFoam algorithm can be written as:

```text
read mesh and fields
create DG mesh
create DG fields
initialize solution

for each time step:

    update time-step size

    for each time-integration stage:

        update boundary conditions

        compute auxiliary variables if needed

        compute volume terms

        compute surface numerical fluxes

        assemble residual

        apply mass projection

        update DoFs

    synchronize primary and conservative variables

    write results
```

This algorithm explains why DGFoam needs several major components:

- DG mesh classes,
- DG field classes,
- basis-function evaluation,
- Gauss integration,
- flux solvers,
- PDE-term classes,
- boundary-condition classes,
- time-discretization classes,
- post-processing utilities.

---

## 12. Relation to OpenFOAM

DGFoam reuses useful OpenFOAM infrastructure, including:

- mesh format,
- case directory structure,
- dictionaries,
- field input/output,
- build system,
- parallel infrastructure where applicable.

However, DGFoam does not use the standard OpenFOAM finite volume discretization directly for the main DG operators.

Instead, DGFoam introduces its own DG-specific data structures and numerical operators.

This means:

```text
OpenFOAM provides the infrastructure.
DGFoam provides the DG discretization and solver framework.
```

---

## 13. Documentation roadmap

The theory documentation is divided into several pages:

- **Governing Equations**  
  Conservative form of the equations solved by DGFoam.

- **DG Formulation**  
  Weak form, cell integrals, face integrals, and semi-discrete equations.

- **Basis Functions**  
  Polynomial representation inside each cell.

- **Gauss Integration**  
  Numerical integration over cells and faces.

- **Numerical Flux**  
  Convective flux solvers and face coupling.

- **Viscous Terms**  
  Treatment of gradients and diffusion terms.

- **Time Integration**  
  Time advancement of DG degrees of freedom.

These pages should be read together with the developer guide, because the implementation follows the structure of the numerical method.
