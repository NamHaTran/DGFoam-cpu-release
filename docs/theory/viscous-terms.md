# Viscous Terms

This page describes how viscous, thermal, and diffusion-related terms are treated in DGFoam.

In the compressible Navier-Stokes-Fourier equations, the inviscid part depends mainly on the conservative variables, while the viscous part depends on gradients.

For example:

\[
\mathbf{F}_{v}
=
\mathbf{F}_{v}
\left(
\mathbf{Q},
\nabla \mathbf{Q}
\right)
\]

or, more physically:

\[
\mathbf{F}_{v}
=
\mathbf{F}_{v}
\left(
\rho,
\mathbf{u},
T,
\nabla \mathbf{u},
\nabla T
\right)
\]

This makes viscous terms more complex than convective terms in a DG method.

---

## 1. Why viscous terms need special treatment

For a conservation law with viscous terms:

\[
\frac{\partial \mathbf{Q}}{\partial t}
+
\nabla \cdot \mathbf{F}_{c}(\mathbf{Q})
-
\nabla \cdot \mathbf{F}_{v}(\mathbf{Q}, \nabla \mathbf{Q})
=
\mathbf{S}
\]

the viscous part contains gradients:

\[
\nabla \mathbf{Q}
\]

However, the DG solution is discontinuous between cells.  
Therefore, gradients and face values require special numerical treatment.

In DGFoam, viscous terms are handled using:

- auxiliary gradient reconstruction,
- cell Gauss-point gradients,
- face Gauss-point states,
- diffusive numerical fluxes,
- `dgDiffusiveTerm`,
- diffusive flux solvers such as `centralPenalty`.

---

## 2. Conservative and primitive gradients

`DGCompressibleFoam` advances conservative variables:

\[
\rho,
\quad
\rho \mathbf{u},
\quad
E
\]

but the viscous stress and heat flux require primitive gradients:

\[
\nabla \mathbf{u},
\quad
\nabla T,
\quad
\nabla p
\]

Therefore, DGFoam first reconstructs conservative gradients:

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

Then primitive gradients are reconstructed from these conservative gradients.

For the velocity gradient:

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

The thermophysical model then updates:

\[
\nabla T,
\quad
\nabla p
\]

using the equation of state, energy model, and transport model.

---

## 3. Auxiliary gradient equation

A general auxiliary gradient relation is:

\[
\mathbf{G}
=
\nabla C
\]

where \(C\) is a conservative field such as \(\rho\), \(\rho\mathbf{u}\), or \(E\).

The weak form can be written as:

\[
\int_{\Omega_e}
\phi_i
\mathbf{G}_h
\, d\Omega
=
\int_{\Omega_e}
\phi_i
\nabla C_h
\, d\Omega
\]

After integration by parts:

\[
\int_{\Omega_e}
\phi_i
\mathbf{G}_h
\, d\Omega
=
\int_{\partial\Omega_e}
\phi_i
C^{*}
\mathbf{n}
\, d\Gamma
-
\int_{\Omega_e}
C_h
\nabla \phi_i
\, d\Omega
\]

In DGFoam, this can be written in modal form as:

\[
\mathbf{M}
\mathbf{G}
=
\mathbf{R}_{G}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}\) | Local DG mass matrix |
| \(\mathbf{G}\) | Modal coefficients of the reconstructed gradient |
| \(\mathbf{R}_{G}\) | Auxiliary gradient residual |

The code comments in `solveAuxiliaryEqn.H` describe this as:

\[
\mathbf{M}\mathbf{S}
=
-
\int_{\Omega}
C \nabla \phi
\, d\Omega
+
\int_{\partial\Omega}
\phi C^{*}\mathbf{n}
\, dS
\]

where \(C\) is \(\rho\), \(\rho\mathbf{u}\), or \(E\).

---

## 4. Central trace for auxiliary gradients

For internal and processor faces, the auxiliary gradient equation uses a central face state:

\[
C^{*}
=
\frac{1}{2}
\left(
C^{-}
+
C^{+}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(C^{-}\) | Owner-side value |
| \(C^{+}\) | Neighbour-side value |
| \(C^{*}\) | Central trace |

For physical boundary faces, the middle state is supplied by the boundary-condition path:

\[
C^{*}
=
C^{mid}
\]

This is important because the boundary condition must provide the correct external information for the gradient reconstruction.

---

## 5. Newtonian viscous stress

For compressible Navier-Stokes equations, the Newtonian viscous stress tensor is:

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

where:

| Symbol | Meaning |
|---|---|
| \(\boldsymbol{\tau}\) | Viscous stress tensor |
| \(\mu\) | Dynamic viscosity |
| \(\mathbf{u}\) | Velocity vector |
| \(\mathbf{I}\) | Identity tensor |

The velocity divergence is:

\[
\nabla \cdot \mathbf{u}
=
\mathrm{tr}(\nabla \mathbf{u})
\]

In code form, this corresponds to:

```text
tau = mu*(gradU + gradU^T - 2/3 tr(gradU) I)
```

This stress tensor is used in the momentum and energy diffusive fluxes.

---

## 6. Momentum diffusive flux

The momentum equation can be written as:

\[
\frac{\partial (\rho \mathbf{u})}{\partial t}
+
\nabla \cdot
\left(
\rho \mathbf{u}\otimes\mathbf{u}
+
p\mathbf{I}
+
\mathbf{F}_{m,d}
\right)
=
\rho\mathbf{g}
\]

For the standard Navier-Stokes-Fourier case:

\[
\mathbf{F}_{m,d}
=
-\boldsymbol{\tau}
\]

When self-diffusion is enabled, DGFoam adds a molecular momentum-diffusion contribution:

\[
\mathbf{F}_{m,d}
=
-\boldsymbol{\tau}
+
\boldsymbol{\tau}_{mD}
\]

where:

\[
\boldsymbol{\tau}_{mD}
=
\mathbf{m}_{D}\otimes\mathbf{u}
+
\mathbf{u}\otimes\mathbf{m}_{D}
-
\frac{2}{3}
(\mathbf{m}_{D}\cdot\mathbf{u})
\mathbf{I}
\]

The momentum diffusive flux is assembled using `dgDiffusiveTerm`.

---

## 7. Heat conduction

The thermal heat flux is:

\[
\mathbf{q}
=
-\kappa \nabla T
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{q}\) | Heat flux |
| \(\kappa\) | Thermal conductivity |
| \(T\) | Temperature |

In the total-energy equation, the heat-conduction contribution appears together with the viscous-work contribution.

The temperature gradient is not advanced directly.  
It is reconstructed by the thermophysical model after the conservative gradients and \(\nabla \mathbf{u}\) are available.

---

## 8. Energy diffusive flux

The total-energy diffusive flux contains viscous work and heat conduction.

In DGFoam, the energy diffusive flux is assembled in the form:

\[
\mathbf{F}_{E,d}
=
\mathbf{F}_{m,d}\cdot\mathbf{u}
-
\kappa\nabla T
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{F}_{m,d}\) | Momentum diffusive flux |
| \(\mathbf{u}\) | Velocity |
| \(-\kappa\nabla T\) | Heat-conduction flux |

For the standard case without self-diffusion:

\[
\mathbf{F}_{m,d}
=
-\boldsymbol{\tau}
\]

so:

\[
\mathbf{F}_{E,d}
=
-\boldsymbol{\tau}\cdot\mathbf{u}
-
\kappa\nabla T
\]

When self-diffusion is enabled, DGFoam adds extra energy-diffusion terms:

\[
\mathbf{F}_{E,d}
=
\mathbf{F}_{m,d}\cdot\mathbf{u}
-
\kappa\nabla T
+
(e - E_k)\mathbf{m}_{D}
\]

where:

\[
E_k
=
\frac{1}{2}
\mathbf{u}\cdot\mathbf{u}
\]

and \(e\) is the internal energy per unit mass.

---

## 9. Self-diffusive mass flux

DGFoam can optionally include the Franz-Durst self-diffusion model.

The self-diffusive mass flux is:

\[
\mathbf{m}_{D}
=
-\mu
\left(
\frac{\nabla p}{p}
-
\frac{1}{2}
\frac{\nabla T}{T}
\right)
\]

This flux affects:

- mass diffusion,
- molecular momentum diffusion,
- energy diffusion,
- additional kinetic-energy correction terms.

In the mass equation, it appears as:

\[
\nabla \cdot \mathbf{m}_{D}
\]

In the momentum equation, it contributes through:

\[
\boldsymbol{\tau}_{mD}
\]

In the energy equation, it contributes through:

\[
(e - E_k)\mathbf{m}_{D}
\]

and a kinetic correction term related to:

\[
\mathbf{m}_{D}\cdot\nabla E_k
\]

---

## 10. Kinetic-energy correction for self-diffusion

When self-diffusion is enabled, the total-energy equation contains a correction associated with:

\[
E_k \nabla\cdot\mathbf{m}_{D}
\]

Using the product rule:

\[
E_k \nabla\cdot\mathbf{m}_{D}
=
\nabla\cdot(E_k\mathbf{m}_{D})
-
\mathbf{m}_{D}\cdot\nabla E_k
\]

Therefore:

\[
-
E_k \nabla\cdot\mathbf{m}_{D}
=
-
\nabla\cdot(E_k\mathbf{m}_{D})
+
\mathbf{m}_{D}\cdot\nabla E_k
\]

DGFoam handles this by:

1. including a conservative flux contribution related to \(E_k\mathbf{m}_{D}\),
2. adding a volume correction term:

\[
\mathbf{m}_{D}\cdot\nabla E_k
\]

where:

\[
\nabla E_k
=
\mathbf{u}\cdot\nabla\mathbf{u}
\]

This separation allows the divergence part to be handled by the same diffusive-term machinery.

---

## 11. Artificial diffusion

DGFoam can also add artificial diffusion for stabilization.

For a scalar conservative field \(C\), artificial diffusion has the form:

\[
\mathbf{F}_{AV}
=
-\mu_{AV}\nabla C
\]

For mass:

\[
\mathbf{F}_{\rho,AV}
=
-\mu_{AV}\nabla\rho
\]

For momentum:

\[
\mathbf{F}_{\rho\mathbf{u},AV}
=
-\mu_{AV}\nabla(\rho\mathbf{u})
\]

For energy:

\[
\mathbf{F}_{E,AV}
=
-\mu_{AV}\nabla E
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mu_{AV}\) | Artificial-diffusion coefficient |

These terms are assembled as additional `dgDiffusiveTerm` objects when artificial diffusion is enabled.

---

## 12. Diffusive PDE term class

The built-in class:

```cpp
dgDiffusiveTerm
```

represents a diffusive DG PDE term.

It stores:

| Item | Meaning |
|---|---|
| term name | Name of the PDE term |
| equation type | Mass, momentum, energy, scalar, or auxiliary equation |
| flux type | Diffusive flux type |
| basis field | Basis functions for the current cell |
| state field | Solution field at Gauss points |
| flux field | Diffusive flux at Gauss points |
| flux solver | Numerical flux solver selected by the manager |

The class supports two valid compile-time combinations:

| State type | Flux type | Typical use |
|---|---|---|
| scalar | vector | Scalar diffusion |
| vector | tensor | Momentum diffusion |

This matches the mathematical structure:

\[
\nabla \cdot \mathbf{F}_{d}
\]

where a scalar equation has a vector diffusive flux, and a vector equation has a tensor diffusive flux.

---

## 13. Diffusive numerical flux

After the cell Gauss diffusive flux is computed, DGFoam still needs a face flux.

For a diffusive term, a generic numerical flux can be written as:

\[
\mathbf{F}_{d}^{*}
=
\mathbf{F}_{d}^{*}
\left(
\mathbf{Q}^{-},
\mathbf{Q}^{+},
\nabla\mathbf{Q}^{-},
\nabla\mathbf{Q}^{+},
\mathbf{n}
\right)
\]

A central diffusive flux uses:

\[
\mathbf{F}_{d}^{*}
=
\frac{1}{2}
\left(
\mathbf{F}_{d}^{-}
+
\mathbf{F}_{d}^{+}
\right)
\]

A penalty contribution may be added to control jumps:

\[
\mathbf{F}_{d}^{*}
=
\frac{1}{2}
\left(
\mathbf{F}_{d}^{-}
+
\mathbf{F}_{d}^{+}
\right)
-
\sigma
\left(
\mathbf{Q}^{+}
-
\mathbf{Q}^{-}
\right)
\]

where \(\sigma\) is a penalty coefficient.

In DGFoam, the diffusive flux-solver directory contains `centralPenalty`, which is reserved for numerical flux solvers used by `dgDiffusiveTerm`.

---

## 14. Surface contribution of viscous terms

The DG weak form includes the surface contribution:

\[
\int_{\partial\Omega_e}
\phi_i
\mathbf{F}_{d}^{*}\cdot\mathbf{n}
\,d\Gamma
\]

Using Gauss integration:

\[
\sum_{f \in \partial\Omega_e}
\sum_{g=1}^{N_{g,f}}
J_{2D,f,g}
w_{f,g}
\phi_i^{-}(\mathbf{x}_{f,g})
\left[
\mathbf{F}_{d,f,g}^{*}
\cdot
\mathbf{n}_{f,g}
\right]
\]

The surface flux is computed by calling:

```text
dgDiffusiveTerm::updateFlux()
```

which delegates the face-flux computation to the selected `dgFluxSolver`.

---

## 15. Residual assembly workflow

The viscous-term workflow in `DGCompressibleFoam` can be summarized as:

```text
solve auxiliary gradients
        ↓
reconstruct grad(U), grad(T), grad(p)
        ↓
compute viscous stress and heat flux at cell Gauss points
        ↓
create dgDiffusiveTerm
        ↓
update diffusive numerical flux on faces
        ↓
add diffusive term to dgResidual
        ↓
compute residual
        ↓
add residual to time discretization
```

For momentum:

```text
gradU
    ↓
tau
    ↓
momentum diffusive flux
    ↓
dgDiffusiveTerm
```

For energy:

```text
gradU, gradT
    ↓
viscous work + heat conduction
    ↓
energy diffusive flux
    ↓
dgDiffusiveTerm
```

For artificial diffusion:

```text
conservative gradient
    ↓
-muAV * gradient
    ↓
dgDiffusiveTerm
```

---

## 16. Implementation map

The viscous-term implementation is connected to the following components:

| Component | Role |
|---|---|
| `solveAuxiliaryEqn.H` | Reconstructs conservative gradients and primitive gradients |
| `dgMassProjection` | Solves the local mass projection for auxiliary gradients |
| `dgDiffusiveTerm` | Represents diffusive PDE terms |
| `centralPenalty` | Diffusive flux-solver family |
| `dgResidual` | Combines convective, diffusive, and source terms |
| `assembleMomentumEqnResiduals.H` | Builds momentum viscous flux |
| `assembleEnergyEqnResiduals.H` | Builds energy viscous and thermal flux |
| `thermo->updateGradient()` | Updates thermodynamic gradients such as \(\nabla T\) and \(\nabla p\) |

---

## 17. Summary

Viscous terms in DGFoam are based on the following chain:

\[
\rho,\rho\mathbf{u},E
\quad
\rightarrow
\quad
\nabla\rho,\nabla(\rho\mathbf{u}),\nabla E
\quad
\rightarrow
\quad
\nabla\mathbf{u},\nabla T,\nabla p
\]

Then:

\[
\nabla\mathbf{u}
\quad
\rightarrow
\quad
\boldsymbol{\tau}
\]

\[
\nabla T
\quad
\rightarrow
\quad
-\kappa\nabla T
\]

and the diffusive fluxes are assembled into residuals using:

\[
\mathbf{M}
\frac{d\mathbf{Q}_h}{dt}
=
\mathbf{R}_{c}
+
\mathbf{R}_{d}
+
\mathbf{R}_{s}
\]

The key implementation idea is:

```text
gradients are reconstructed first,
diffusive fluxes are evaluated second,
diffusive numerical fluxes are computed on faces,
then the diffusive residual is added to the time update.
```
