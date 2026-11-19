# Governing Equations

This page describes the governing equations solved by `DGCompressibleFoam`.

`DGCompressibleFoam` is a density-based Discontinuous Galerkin solver for compressible flow.  
The solver advances the conservative variables:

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

| Symbol | Code field | Meaning |
|---|---|---|
| \(\rho\) | `rho` | Density |
| \(\rho \mathbf{u}\) | `rhoU` | Momentum |
| \(E\) | `E` | Total energy per unit volume |

Primitive variables are reconstructed from the conservative variables:

\[
\rho, \rho \mathbf{u}, E
\quad
\rightarrow
\quad
p, T, \mathbf{u}
\]

where:

| Symbol | Code field | Meaning |
|---|---|---|
| \(p\) | `p` | Pressure |
| \(T\) | `T` | Temperature |
| \(\mathbf{u}\) | `U` | Velocity |

The primitive variables are used for thermodynamic reconstruction, flux evaluation, viscous terms, and boundary-condition treatment.

---

## 1. Conservative form

The governing equations are written in conservative form as:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}_{c}(\mathbf{U})
+
\nabla \cdot \mathbf{F}_{d}(\mathbf{U}, \nabla \mathbf{U})
=
\mathbf{S}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}\) | Conservative state vector |
| \(\mathbf{F}_{c}\) | Convective flux |
| \(\mathbf{F}_{d}\) | Diffusive flux |
| \(\mathbf{S}\) | Source term |

The equation system is separated into:

\[
\text{mass equation}
\]

\[
\text{momentum equation}
\]

\[
\text{total-energy equation}
\]

In the implementation, these residuals are assembled separately.  
This makes the solver structure easier to read and easier to extend.

---

## 2. Built-in equation-term classes

In `DGCompressibleFoam`, the governing equations are not assembled by writing every convective, diffusive, source, and boundary contribution directly inside the main solver file.

Instead, DGFoam separates these contributions into built-in DG classes and operators.

Conceptually, each equation residual is assembled from several term types:

| Term type | Role |
|---|---|
| Convective term | Computes inviscid flux contribution |
| Diffusive term | Computes viscous, thermal, and diffusion contribution |
| Source term | Computes body-force or model source contribution |
| Auxiliary equation | Reconstructs gradients required by diffusive terms |
| Boundary term | Constructs boundary face states and boundary fluxes |
| Mass projection | Applies the DG mass-matrix projection |
| Time discretization | Advances the conservative DoFs in time |

The residual can be viewed as:

\[
\mathbf{R}(\mathbf{U})
=
\mathbf{R}_{c}(\mathbf{U})
+
\mathbf{R}_{d}(\mathbf{U}, \nabla \mathbf{U})
+
\mathbf{R}_{s}(\mathbf{U})
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{R}_{c}\) | Convective residual contribution |
| \(\mathbf{R}_{d}\) | Diffusive residual contribution |
| \(\mathbf{R}_{s}\) | Source residual contribution |

For a flux \(\mathbf{F}\) and a source \(\mathbf{S}\), the implementation uses
the weak residual convention:

\[
R(\mathbf{F}, \mathbf{S})
=
\int_{K} \mathbf{F} \cdot \nabla \phi \, dV
-
\int_{\partial K} \phi \mathbf{F}^{*}\cdot\mathbf{n}\, dS
+
\int_{K} \phi \mathbf{S}\, dV
\]

This is the residual used by the time integrator in
\(\mathbf{M}d\mathbf{U}/dt=\mathbf{R}\).

This separation is important for development.

The main solver controls the solution workflow:

```text
create fields
update boundary conditions
solve auxiliary equations
assemble residuals
advance solution
write results
```

The detailed discretization of each term is handled by reusable DG components.

This means that new equations or models should normally be implemented by adding or modifying specific term classes, instead of rewriting the entire solver.

---

## 3. Mass conservation

The mass equation is:

\[
\frac{\partial \rho}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u}
+
\mathbf{m}_{D}
\right)
=
0
\]

where:

| Symbol | Meaning |
|---|---|
| \(\rho \mathbf{u}\) | Convective mass flux |
| \(\mathbf{m}_{D}\) | Self-diffusive mass flux |

If self-diffusion is disabled:

\[
\mathbf{m}_{D} = \mathbf{0}
\]

and the equation reduces to:

\[
\frac{\partial \rho}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u}
\right)
=
0
\]

If artificial diffusion is enabled, an additional stabilization flux may be added:

\[
\mathbf{F}_{\rho}^{AV}
=
-\mu_{AV} \nabla \rho
\]

where \(\mu_{AV}\) is the artificial-viscosity or artificial-diffusion coefficient.

The mass residual is assembled by combining:

\[
R_{\rho}
=
R_{\rho,c}
+
R_{\rho,d}
+
R_{\rho,AV}
\]

where:

| Symbol | Meaning |
|---|---|
| \(R_{\rho,c}\) | Convective mass residual |
| \(R_{\rho,d}\) | Diffusive mass residual |
| \(R_{\rho,AV}\) | Artificial-diffusion mass residual |

---

## 4. Momentum conservation

The momentum equation is:

\[
\frac{\partial (\rho \mathbf{u})}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u} \otimes \mathbf{u}
+
p \mathbf{I}
-
\boldsymbol{\tau}
+
\boldsymbol{\tau}_{mD}
\right)
=
\rho \mathbf{g}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\rho \mathbf{u} \otimes \mathbf{u}\) | Convective momentum flux |
| \(p \mathbf{I}\) | Pressure flux |
| \(\boldsymbol{\tau}\) | Viscous stress tensor |
| \(\boldsymbol{\tau}_{mD}\) | Self-diffusion momentum correction |
| \(\rho \mathbf{g}\) | Gravity source term |

The Newtonian viscous stress tensor is:

\[
\boldsymbol{\tau}
=
\mu
\left[
\nabla \mathbf{u}
+
(\nabla \mathbf{u})^{T}
-
\frac{2}{3}
\left(
\nabla \cdot \mathbf{u}
\right)
\mathbf{I}
\right]
\]

If self-diffusion is disabled:

\[
\boldsymbol{\tau}_{mD} = \mathbf{0}
\]

If artificial diffusion is enabled, an additional stabilization flux may be added:

\[
\mathbf{F}_{\rho \mathbf{u}}^{AV}
=
-\mu_{AV} \nabla (\rho \mathbf{u})
\]

The momentum residual is assembled from:

\[
\mathbf{R}_{\rho \mathbf{u}}
=
\mathbf{R}_{\rho \mathbf{u},c}
+
\mathbf{R}_{\rho \mathbf{u},d}
+
\mathbf{R}_{\rho \mathbf{u},s}
+
\mathbf{R}_{\rho \mathbf{u},AV}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{R}_{\rho \mathbf{u},c}\) | Convective and pressure residual |
| \(\mathbf{R}_{\rho \mathbf{u},d}\) | Viscous and diffusion residual |
| \(\mathbf{R}_{\rho \mathbf{u},s}\) | Source residual |
| \(\mathbf{R}_{\rho \mathbf{u},AV}\) | Artificial-diffusion residual |

---

## 5. Total-energy conservation

The total energy per unit volume is:

\[
E
=
\rho E_c
\]

where:

\[
E_c
=
e
+
E_k
\]

and:

\[
E_k
=
\frac{1}{2}
\mathbf{u} \cdot \mathbf{u}
\]

Here:

| Symbol | Meaning |
|---|---|
| \(e\) | Internal energy per unit mass |
| \(E_k\) | Kinetic energy per unit mass |
| \(E_c\) | Total energy per unit mass |
| \(E\) | Total energy per unit volume |

The implemented total-energy equation is:

\[
\frac{\partial E}{\partial t}
+
\nabla \cdot
\left[
(E + p)\mathbf{u}
+
\mathbf{F}_{E,d}
\right]
=
\rho \mathbf{u} \cdot \mathbf{g}
\]

where, without self-diffusion, the diffusive energy flux contains viscous work
and heat conduction:

\[
\mathbf{F}_{E,d}
=
-\boldsymbol{\tau} \cdot \mathbf{u}
-
\kappa \nabla T
\]

The important physical components are:

| Component | Meaning |
|---|---|
| \(-\boldsymbol{\tau} \cdot \mathbf{u}\) | Viscous work contribution |
| \(-\kappa \nabla T\) | Heat-conduction contribution |

If self-diffusion is enabled, additional energy-diffusion terms are included.  
The code uses the total momentum diffusive flux
\(-\boldsymbol{\tau}+\boldsymbol{\tau}_{mD}\), so the energy diffusive flux is:

\[
\mathbf{F}_{E,d}
=
\left(
-\boldsymbol{\tau}
+
\boldsymbol{\tau}_{mD}
\right)
\cdot \mathbf{u}
-
\kappa \nabla T
+
e\mathbf{m}_{D}
\]

The full equation in Sambasivam's thesis, Eq. (3.64), contains
\(+E_k\nabla\cdot\mathbf{m}_{D}\) on the right-hand side. The current CPU
and GPU solvers omit this **entire term**, following the shock calculations
in Section 7.4, printed page 151. By the product rule,

\[
E_k\nabla\cdot\mathbf{m}_{D}
=\nabla\cdot(E_k\mathbf{m}_{D})-\mathbf{m}_{D}\cdot\nabla E_k.
\]

Consequently, the current implementation assembles neither the
left-hand-side flux \(-E_k\mathbf{m}_{D}\) nor the right-hand-side source
\(-\mathbf{m}_{D}\cdot\nabla E_k\). It retains the internal-energy flux
\(e\mathbf{m}_{D}\) and the work of the full molecular stress.
The definition \(E=\rho(e+E_k)\) is unchanged.

This is a model modification motivated by the convergence difficulty
reported in that thesis, not an algebraic rearrangement of its full equation
or a demonstrated high-Mach asymptotic approximation. It applies whenever
self-diffusion is enabled; there is no Mach-number switch.
See [Adding Self-Diffusion](../developer-guide-gpu/adding-self-diffusion.md)
for the derivation, the distinction from disabling only the source, and the
consequences for energy conservation.

The energy residual is assembled from:

\[
R_{E}
=
R_{E,c}
+
R_{E,d}
+
R_{E,s}
+
R_{E,AV}
\]

where:

| Symbol | Meaning |
|---|---|
| \(R_{E,c}\) | Convective energy residual |
| \(R_{E,d}\) | Viscous, thermal, and diffusion residual |
| \(R_{E,s}\) | Source residual |
| \(R_{E,AV}\) | Artificial-diffusion residual |

---

## 6. Self-diffusion model

DGFoam can optionally include the Franz-Durst self-diffusion model.

The self-diffusive mass flux is:

\[
\mathbf{m}_{D}
=
-D_0\mu
\left(
\frac{\nabla p}{p}
-
\frac{1}{2}
\frac{\nabla T}{T}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{m}_{D}\) | Self-diffusive mass flux |
| \(D_0\) | Dimensionless coefficient from `mixture.selfDiffusion.D0` |
| \(\mu\) | Dynamic viscosity |
| \(p\) | Pressure |
| \(T\) | Temperature |

Setting \(D_0=1\) recovers the coefficient \(\mu\); in general,
\(D\rho=D_0\mu\). Conversion to the density-gradient form assumes
\(p=\rho RT\) with constant \(R\).

The self-diffusion model affects the three conservation equations.

### Mass equation

\[
\nabla \cdot \mathbf{m}_{D}
\]

is added to the left-hand side of the mass equation.

### Momentum equation

The self-diffusion momentum correction is:

\[
\boldsymbol{\tau}_{mD}
=
\mathbf{m}_{D} \otimes \mathbf{u}
+
\mathbf{u} \otimes \mathbf{m}_{D}
-
\frac{2}{3}
(\mathbf{m}_{D} \cdot \mathbf{u})
\mathbf{I}
\]

### Energy equation

In addition to the work of the self-diffusion stress
\(\boldsymbol{\tau}_{mD}\cdot\mathbf{u}\), the energy equation receives
the self-diffusion flux:

\[
e\mathbf{m}_{D}
\]

There is no additional kinetic mass-diffusion volume source. Both parts
of the original \(+E_k\nabla\cdot\mathbf{m}_{D}\) contribution are omitted,
as explained in Section 5.

The self-diffusion option is controlled by the thermophysical model.

---

## 7. Auxiliary gradient equations

Diffusive terms require gradients such as:

\[
\nabla \rho,
\quad
\nabla(\rho \mathbf{u}),
\quad
\nabla E,
\quad
\nabla \mathbf{u},
\quad
\nabla T,
\quad
\nabla p
\]

The time integration advances the conservative variables:

\[
\rho,
\quad
\rho \mathbf{u},
\quad
E
\]

Therefore, `DGCompressibleFoam` reconstructs auxiliary gradients for the conservative variables:

\[
\mathbf{S}_{\rho}
=
\nabla \rho
\]

\[
\mathbf{S}_{\rho \mathbf{u}}
=
\nabla(\rho \mathbf{u})
\]

\[
\mathbf{S}_{E}
=
\nabla E
\]

These auxiliary fields are not independent physical unknowns advanced in time.  
They are reconstructed at each stage and used to compute diffusive fluxes.

The velocity gradient can be reconstructed from conservative gradients as:

\[
\nabla \mathbf{u}
=
\frac{
\nabla(\rho \mathbf{u})
-
\mathbf{u} \otimes \nabla \rho
}
{\rho}
\]

Then the thermodynamic model reconstructs:

\[
\nabla T,
\quad
\nabla p
\]

from the conservative gradients and primitive variables.

---

## 8. Thermodynamic closure

The conservative equations require a thermodynamic closure to compute:

\[
p,
\quad
T,
\quad
e,
\quad
\mu,
\quad
\kappa,
\quad
a,
\quad
\gamma
\]

from:

\[
\rho,
\quad
\rho \mathbf{u},
\quad
E
\]

Conceptually:

```text
conservative variables
        ↓
velocity reconstruction
        ↓
thermodynamic model
        ↓
primitive and transport properties
```

or:

\[
\rho, \rho \mathbf{u}, E
\quad
\rightarrow
\quad
\mathbf{u}, p, T, e, \mu, \kappa, a, \gamma
\]

The exact equation of state and transport models depend on the selected `dgThermo` model.

The solver uses the thermophysical model instead of hard-coding the equation of state directly inside the main time loop.

---

## 9. Boundary-condition form

In a DG method, boundary conditions are applied through face states.

For an internal face, there are two states:

\[
\mathbf{U}^{-}
\quad \text{and} \quad
\mathbf{U}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}^{-}\) | Owner-side state |
| \(\mathbf{U}^{+}\) | Neighbour-side state |

For a boundary face, there is no neighbour cell.  
Therefore, the boundary-condition system constructs an external or ghost state:

\[
\mathbf{U}^{+}_{b}
=
\begin{bmatrix}
\rho_b \\
\rho \mathbf{u}_b \\
E_b
\end{bmatrix}
\]

The numerical flux is then evaluated from:

\[
\mathbf{U}^{-}
\quad \text{and} \quad
\mathbf{U}^{+}_{b}
\]

Conceptually:

```text
internal conservative state
        +
boundary condition
        ↓
boundary conservative state
        ↓
boundary primitive state
        ↓
numerical flux
```

This keeps the conservative variables as the main solved variables while allowing boundary conditions and flux solvers to use primitive variables when needed.

---

## 10. Semi-discrete DG form

After DG spatial discretization, the governing equations become a system of ordinary differential equations for the DoFs:

\[
\mathbf{M}
\frac{d\mathbf{U}_{h}}{dt}
=
\mathbf{R}(\mathbf{U}_{h})
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}\) | DG mass matrix |
| \(\mathbf{U}_{h}\) | DG approximation of the conservative variables |
| \(\mathbf{R}(\mathbf{U}_{h})\) | Residual from volume, surface, and source terms |

For explicit time integration:

\[
\frac{d\mathbf{U}_{h}}{dt}
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}_{h})
\]

In the code, the mass projection or inverse-mass operation is handled by DG built-in components.

---

## 11. Solver workflow

A simplified `DGCompressibleFoam` workflow is:

```text
create mesh
create DG mesh
create conservative fields
create primitive fields
create DG fields
create thermophysical model

for each time step:

    compute or update deltaT

    for each time-integration stage:

        prepare stage fields

        update boundary conditions

        solve auxiliary gradient equations

        reconstruct primitive and thermodynamic fields

        assemble mass residual

        assemble momentum residual

        assemble energy residual

        apply mass projection

        update conservative DoFs

    synchronize conservative and primitive fields

    write results
```

The important point is that the solver file mainly controls the workflow.  
The numerical details are delegated to built-in classes for:

- field storage,
- mesh geometry,
- boundary states,
- numerical fluxes,
- PDE terms,
- auxiliary equations,
- mass projection,
- time discretization,
- post-processing.

---

## 12. Equation summary

With self-diffusion, the main system can be summarized as:

\[
\frac{\partial \rho}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u}
+
\mathbf{m}_{D}
\right)
=
0
\]

\[
\frac{\partial (\rho \mathbf{u})}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u} \otimes \mathbf{u}
+
p \mathbf{I}
-
\boldsymbol{\tau}
+
\boldsymbol{\tau}_{mD}
\right)
=
\rho \mathbf{g}
\]

\[
\frac{\partial E}{\partial t}
+
\nabla \cdot
\left[
(E+p)\mathbf{u}
+
\mathbf{F}_{E,d}
\right]
=
\rho \mathbf{u} \cdot \mathbf{g}
\]

If self-diffusion is disabled:

\[
\mathbf{m}_{D} = \mathbf{0}
\]

\[
\boldsymbol{\tau}_{mD} = \mathbf{0}
\]

and the system reduces to the standard compressible Navier-Stokes-Fourier equations with optional gravity and artificial diffusion.

---

## 13. Implementation map

The equation components are organized in the solver and libraries as follows:

| Component | Role |
|---|---|
| Conservative fields | Store \(\rho\), \(\rho \mathbf{u}\), and \(E\) |
| Primitive fields | Store \(p\), \(T\), and \(\mathbf{u}\) |
| Thermophysical model | Reconstruct primitive and transport properties |
| Auxiliary gradient equations | Compute gradients required by diffusive terms |
| Convective-term classes | Assemble inviscid residuals |
| Diffusive-term classes | Assemble viscous, thermal, and diffusion residuals |
| Source-term classes | Assemble gravity and model source terms |
| Boundary-field classes | Build boundary states and boundary flux inputs |
| Flux-solver classes | Compute numerical fluxes across faces |
| Mass-projection classes | Apply the DG mass-matrix operation |
| Time-discretization classes | Advance conservative DoFs in time |

The base CPU/GPU applications use shared system/interface, stage and
run-control classes in `src/DGCore/compressible/solver/` and
`gSrc/DGCore/compressible/solver/`. Application adapters invoke the physical
residual definitions in `stateResiduals/` (CPU) and `NSFEqns/` (GPU).
Auxiliary gradient DoFs are recomputed algebraically, with residual assembly
and diagonal mass inversion sharing that storage. They are not RK unknowns.
See [Solver Structure](../developer-guide/solver-structure.md).

A new solver should reuse the existing built-in classes whenever possible.  
Only equation-specific parts should be modified or extended.
