# Numerical Flux

This page describes the role of numerical fluxes in DGFoam.

In a Discontinuous Galerkin method, the solution is discontinuous between neighbouring cells.  
Therefore, a unique physical flux cannot be obtained directly from one continuous state at a face.

Instead, DGFoam computes a **numerical flux** from the two face states:

\[
\mathbf{Q}^{-}
\quad \text{and} \quad
\mathbf{Q}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{Q}^{-}\) | Minus state, usually the owner-cell side |
| \(\mathbf{Q}^{+}\) | Plus state, usually the neighbour-cell or boundary side |
| \(\mathbf{n}\) | Unit normal vector on the face |
| \(\mathbf{F}^{*}\) | Numerical flux |

The numerical flux is a key part of the surface integral in the DG weak form.

---

## 1. Numerical flux in the DG weak form

For a conservation law:

\[
\frac{\partial \mathbf{Q}}{\partial t}
+
\nabla \cdot \mathbf{F}
=
\mathbf{S}
\]

the DG weak form contains the surface term:

\[
\int_{\partial \Omega_e}
\phi_i
\mathbf{F}^{*}
\cdot
\mathbf{n}
\, d\Gamma
\]

The numerical flux replaces the physical face flux:

\[
\mathbf{F}(\mathbf{Q}) \cdot \mathbf{n}
\quad
\rightarrow
\quad
\mathbf{F}^{*}(\mathbf{Q}^{-}, \mathbf{Q}^{+}, \mathbf{n})
\]

This replacement is necessary because the DG solution has two possible values on an internal face:

\[
\mathbf{Q}^{-}
\ne
\mathbf{Q}^{+}
\]

The numerical flux has two main purposes:

1. couple neighbouring cells,
2. provide stable information transfer across faces.

---

## 2. Minus and plus states

For an internal face, DGFoam follows the common DG convention:

\[
\mathbf{Q}^{-}
=
\text{owner-side state}
\]

\[
\mathbf{Q}^{+}
=
\text{neighbour-side state}
\]

For a boundary face, there is no neighbour cell.  
In that case, the plus state is constructed from the boundary condition:

\[
\mathbf{Q}^{+}
=
\mathbf{Q}^{+}_{b}
\]

where:

\[
\mathbf{Q}^{+}_{b}
=
\mathcal{B}(\mathbf{Q}^{-})
\]

and \(\mathcal{B}\) represents the boundary-condition operator.

Conceptually:

```text
internal face:
    minus state = owner cell
    plus state  = neighbour cell

boundary face:
    minus state = internal cell
    plus state  = boundary or ghost state
```

---

## 3. Convective and diffusive numerical fluxes

For compressible Navier-Stokes equations, the total flux can be separated into:

\[
\mathbf{F}
=
\mathbf{F}_{c}
-
\mathbf{F}_{v}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{F}_{c}\) | Convective flux |
| \(\mathbf{F}_{v}\) | Viscous or diffusive flux |

DGFoam separates numerical flux solvers into flux families:

\[
\text{convective flux solvers}
\]

and:

\[
\text{diffusive flux solvers}
\]

The convective numerical flux is generally written as:

\[
\mathbf{F}_{c}^{*}
=
\mathbf{F}_{c}^{*}
(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\mathbf{n}
)
\]

The diffusive numerical flux is generally written as:

\[
\mathbf{F}_{v}^{*}
=
\mathbf{F}_{v}^{*}
(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\nabla \mathbf{Q}^{-},
\nabla \mathbf{Q}^{+},
\mathbf{n}
)
\]

The exact form depends on the selected flux solver and the PDE term being assembled.

---

## 4. Convective flux for compressible flow

For the compressible Euler or Navier-Stokes equations, the convective flux in the normal direction is:

\[
\mathbf{F}_{c}(\mathbf{Q}) \cdot \mathbf{n}
=
\begin{bmatrix}
\rho u_n \\
\rho \mathbf{u} u_n + p \mathbf{n} \\
(E+p)u_n
\end{bmatrix}
\]

where:

\[
u_n
=
\mathbf{u} \cdot \mathbf{n}
\]

and:

| Symbol | Meaning |
|---|---|
| \(\rho\) | Density |
| \(\mathbf{u}\) | Velocity vector |
| \(u_n\) | Normal velocity |
| \(p\) | Pressure |
| \(E\) | Total energy per unit volume |

Since there are two face states, the numerical flux must decide how waves travel across the face.

A general approximate Riemann flux can be written as:

\[
\mathbf{F}_{c}^{*}
=
\mathcal{R}
\left(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\mathbf{n}
\right)
\]

where \(\mathcal{R}\) is the selected Riemann or approximate Riemann solver.

---

## 5. Central flux

A central flux uses the average of the physical fluxes from both sides:

\[
\mathbf{F}_{central}^{*}
=
\frac{1}{2}
\left[
\mathbf{F}_{c}(\mathbf{Q}^{-})
+
\mathbf{F}_{c}(\mathbf{Q}^{+})
\right]
\]

For the normal flux:

\[
\mathbf{F}_{central}^{*} \cdot \mathbf{n}
=
\frac{1}{2}
\left[
\mathbf{F}_{c}(\mathbf{Q}^{-})\cdot\mathbf{n}
+
\mathbf{F}_{c}(\mathbf{Q}^{+})\cdot\mathbf{n}
\right]
\]

This flux is simple and low-dissipation, but by itself it may be unstable for shock-dominated compressible flows.

In DGFoam, central schemes are part of the approximate Riemann flux-solver structure.

---

## 6. Lax-Friedrichs or Rusanov-type flux

A common stabilizing flux is the local Lax-Friedrichs or Rusanov flux:

\[
\mathbf{F}_{LF}^{*}
=
\frac{1}{2}
\left[
\mathbf{F}_{c}(\mathbf{Q}^{-})
+
\mathbf{F}_{c}(\mathbf{Q}^{+})
\right]
-
\frac{1}{2}
\lambda_{\max}
\left(
\mathbf{Q}^{+}
-
\mathbf{Q}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\lambda_{\max}\) | Maximum wave-speed estimate at the face |
| \(\mathbf{Q}^{+}-\mathbf{Q}^{-}\) | Jump in conservative variables |

For compressible flow, a typical wave-speed estimate is:

\[
\lambda_{\max}
=
\max
\left(
|u_n^{-}| + a^{-},
|u_n^{+}| + a^{+}
\right)
\]

where \(a\) is the speed of sound.

The dissipative term:

\[
-\frac{1}{2}
\lambda_{\max}
\left(
\mathbf{Q}^{+}
-
\mathbf{Q}^{-}
\right)
\]

adds upwind stabilization.

This type of flux is robust and simple, but it can be more dissipative than contact-resolving schemes.

---

## 7. Contact-resolving approximate Riemann solvers

For compressible flows, contact waves are important in shock-tube problems, shear layers, and many compressible-flow benchmarks.

DGFoam includes contact-resolving approximate Riemann-solver families such as:

- AUSM,
- HLLC,
- HLLE,
- Roe.

These solvers are designed to provide better wave-resolution properties than a purely central or scalar-dissipation flux.

A general contact-resolving flux can be written as:

\[
\mathbf{F}_{CR}^{*}
=
\mathcal{R}_{CR}
\left(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\mathbf{n}
\right)
\]

where \(\mathcal{R}_{CR}\) represents the selected contact-resolving method.

The main idea is to include more information about the characteristic wave structure of the compressible equations.

---

## 8. Exact Riemann flux solver

DGFoam also contains an exact Toro-type Riemann flux solver.

Conceptually, an exact Riemann solver computes the interface flux by solving the one-dimensional Riemann problem normal to the face:

\[
\mathbf{Q}(x,0)
=
\begin{cases}
\mathbf{Q}^{-}, & x < 0 \\
\mathbf{Q}^{+}, & x > 0
\end{cases}
\]

The exact interface state is then used to compute the flux:

\[
\mathbf{F}^{*}
=
\mathbf{F}(\mathbf{Q}^{*})
\]

where \(\mathbf{Q}^{*}\) is the solution state at the interface.

Exact Riemann solvers are useful for verification and one-dimensional benchmark problems, but they are usually more expensive than approximate solvers.

---

## 9. Diffusive numerical flux

Diffusive terms require gradients.

For a diffusion-type flux:

\[
\mathbf{F}_{v}
=
\mathbf{F}_{v}(\mathbf{Q}, \nabla \mathbf{Q})
\]

a DG method needs a stable face treatment for:

\[
\mathbf{Q}^{-},
\quad
\mathbf{Q}^{+},
\quad
\nabla \mathbf{Q}^{-},
\quad
\nabla \mathbf{Q}^{+}
\]

A central diffusive flux can use averaged quantities:

\[
\mathbf{F}_{v}^{*}
=
\frac{1}{2}
\left[
\mathbf{F}_{v}^{-}
+
\mathbf{F}_{v}^{+}
\right]
\]

A penalty term can be added to control jumps:

\[
\mathbf{F}_{v}^{*}
=
\frac{1}{2}
\left[
\mathbf{F}_{v}^{-}
+
\mathbf{F}_{v}^{+}
\right]
-
\sigma
\left(
\mathbf{Q}^{+}
-
\mathbf{Q}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\sigma\) | Penalty coefficient |
| \(\mathbf{Q}^{+}-\mathbf{Q}^{-}\) | Jump across the face |

In DGFoam, the `centralPenalty` solver is the diffusive flux-solver family reserved for diffusive terms.

---

## 10. Face-normal treatment

The numerical flux depends on the face normal vector.

For compressible flow, it is common to decompose the velocity into normal and tangential parts:

\[
u_n
=
\mathbf{u}\cdot\mathbf{n}
\]

\[
\mathbf{u}
=
u_n\mathbf{n}
+
u_{t1}\mathbf{t}_1
+
u_{t2}\mathbf{t}_2
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{n}\) | Unit normal |
| \(\mathbf{t}_1, \mathbf{t}_2\) | Tangential unit vectors |
| \(u_n\) | Normal velocity |
| \(u_{t1}, u_{t2}\) | Tangential velocity components |

DGFoam provides utility functions in the base flux-solver class to:

- construct an orthonormal basis from the face normal,
- decompose velocity into normal and tangential components.

This is useful because many Riemann solvers are naturally written in a one-dimensional normal coordinate system.

---

## 11. Runtime-selectable flux solvers

DGFoam uses a base class for numerical flux solvers:

```cpp
dgFluxSolver
```

This base class defines a runtime-selectable interface.

The main concepts are:

| Concept | Meaning |
|---|---|
| `equationType` | Tells the solver which equation is being handled |
| `fluxType` | Tells whether the solver is convective, diffusive, or both |
| `computeFlux` | Computes numerical flux on face Gauss fields |
| `reset` | Clears internal state or cache if needed |
| `read` | Reads settings from dictionary |

The equation types include:

```text
massTransport
momentumTransport
energyTransport
scalarTransport
auxiliaryEqn
```

The flux types include:

```text
convective
diffusive
both
```

This design allows the same high-level PDE-term assembly code to call a selected flux solver through a common interface.

---

## 12. Flux-solver directory structure

The DGFoam flux solvers are organized as:

```text
src/DGMethod/dgFluxSolvers/
├── dgFluxSolver/
├── convectiveFluxSolver/
│   ├── approximateRiemannFluxSolver/
│   │   ├── centralSchemes/
│   │   │   ├── central/
│   │   │   └── LaxFriedrichs/
│   │   └── contactResolvingSchemes/
│   │       ├── AUSM/
│   │       ├── HLLC/
│   │       ├── HLLE/
│   │       └── Roe/
│   └── exactRiemannFluxSolver/
│       └── ExactToro/
└── diffusiveFluxSolver/
    └── centralPenalty/
```

This separation reflects the mathematical structure:

\[
\mathbf{F}^{*}
=
\mathbf{F}_{c}^{*}
-
\mathbf{F}_{v}^{*}
\]

where convective and diffusive terms may require different numerical treatments.

---

## 13. How flux solvers connect to face fields

In DGFoam, numerical flux solvers operate on `faceGaussField` data.

At each face Gauss point, the solver has access to:

\[
\mathbf{Q}^{-}_{f,g}
\]

\[
\mathbf{Q}^{+}_{f,g}
\]

and the face normal:

\[
\mathbf{n}_{f,g}
\]

The numerical flux is written back to a face Gauss field:

\[
\mathbf{F}^{*}_{f,g}
\]

Conceptually:

```text
minus face state
plus face state
face normal
        ↓
flux solver
        ↓
numerical flux on face Gauss points
```

The surface integral then uses this flux field:

\[
\int_{\partial\Omega_e}
\phi_i
\mathbf{F}^{*}
\cdot
\mathbf{n}
\, d\Gamma
\]

or a normal-projected version of this contribution, depending on the flux-field type.

---

## 14. Numerical flux in residual assembly

The residual assembly flow is:

```text
update face states
        ↓
compute numerical flux
        ↓
surface integration
        ↓
add contribution to residual
```

Mathematically, for cell \(\Omega_e\):

\[
\mathbf{R}_{surf}^{e}
=
\sum_{f \in \partial \Omega_e}
\int_{f}
\phi_i
\mathbf{F}^{*}
\cdot
\mathbf{n}
\, d\Gamma
\]

Using Gauss quadrature:

\[
\mathbf{R}_{surf}^{e}
\approx
\sum_{f \in \partial \Omega_e}
\sum_{g=1}^{N_{g,f}}
J_{2D,f,g}
w_{f,g}
\phi_i(\mathbf{x}_{f,g})
\left[
\mathbf{F}^{*}_{f,g}
\cdot
\mathbf{n}_{f,g}
\right]
\]

This is why numerical flux solvers are directly connected to the face integration layer.

---

## 15. Choosing a flux solver

A flux solver should be selected based on the problem type.

For smooth flows:

```text
central or low-dissipation flux may be useful
```

For shock-dominated compressible flows:

```text
upwind or approximate Riemann flux is usually safer
```

For contact discontinuities:

```text
contact-resolving schemes such as HLLC, Roe, or AUSM may improve resolution
```

For viscous or diffusive terms:

```text
central-penalty type flux is usually needed for stability
```

A practical development strategy is:

1. start with a robust flux,
2. validate on simple benchmark cases,
3. compare with less dissipative or more contact-resolving fluxes,
4. tune limiters or artificial diffusion if shocks are present.

---

## 16. Adding a new flux solver

A new flux solver should follow the existing `dgFluxSolver` interface.

The general development steps are:

```text
1. Create a new derived flux-solver class.
2. Register it with the runtime selection table.
3. Implement computeFlux for scalar or vector faceGaussField data.
4. Read required coefficients from dictionary.
5. Test first with a simple scalar or one-dimensional problem.
6. Then connect it to mass, momentum, or energy terms.
```

The new class should clearly define:

| Item | Meaning |
|---|---|
| equation type | Which equation the solver supports |
| flux type | Convective, diffusive, or both |
| input state | Conservative or primitive variables required |
| output flux | Stored quantity in the output faceGaussField |
| wave speed | If the method uses an upwind dissipation term |
| boundary behavior | How boundary plus states are interpreted |

---

## 17. Summary

The numerical flux layer is the mechanism that connects discontinuous cell solutions across faces.

The key idea is:

\[
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\mathbf{n}
\quad
\rightarrow
\quad
\mathbf{F}^{*}
\]

For convective terms:

\[
\mathbf{F}_{c}^{*}
=
\mathbf{F}_{c}^{*}
(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\mathbf{n}
)
\]

For diffusive terms:

\[
\mathbf{F}_{v}^{*}
=
\mathbf{F}_{v}^{*}
(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\nabla\mathbf{Q}^{-},
\nabla\mathbf{Q}^{+},
\mathbf{n}
)
\]

In DGFoam, this functionality is organized into built-in flux-solver classes so that the main solver can stay focused on the global solution workflow.
