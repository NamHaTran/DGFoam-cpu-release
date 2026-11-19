# Gradient Estimation

This page describes how DGFoam estimates gradients for the discontinuous
Galerkin solution.

The focus is the Local Discontinuous Galerkin (LDG) auxiliary-gradient
procedure used by `DGCompressibleFoam`.  Viscous and thermal fluxes use the
resulting gradients later, but their physical modelling is not the main topic
of this chapter.

---

## 1. Role of the auxiliary gradient

DGFoam advances the conservative variable vector:

\[
\mathbf{U}
=
\begin{bmatrix}
\rho \\
\rho \mathbf{u} \\
E
\end{bmatrix}
\]

For a general conservation law:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}(\mathbf{U}, \nabla \mathbf{U})
=
\mathbf{Src}
\]

the residual assembly may need gradients of the conservative fields.  In a DG
method, \(\mathbf{U}_h\) is discontinuous between cells, so the gradient cannot
be treated as a single globally continuous quantity.

DGFoam therefore introduces an auxiliary variable:

\[
\mathbf{S}
=
\nabla \mathbf{U}
\]

and computes \(\mathbf{S}\) through an LDG auxiliary equation.  The auxiliary
solve is local to each cell after its right-hand side has been assembled from
cell and face contributions.

---

## 2. Conservative fields used in DGFoam

In the implementation, the conservative vector is stored as three DG fields:

| Mathematical field | Code field | Meaning |
|---|---|---|
| \(\rho\) | `rho` | Density |
| \(\rho \mathbf{u}\) | `rhoU` | Momentum |
| \(E\) | `E` | Total energy per unit volume |

Their auxiliary gradients are:

| Gradient | Code field | Field type |
|---|---|---|
| \(\nabla \rho\) | `SRho` | `dgField<vector>` |
| \(\nabla(\rho \mathbf{u})\) | `SRhoU` | `dgField<tensor>` |
| \(\nabla E\) | `SE` | `dgField<vector>` |

Together these fields represent:

\[
\mathbf{S}
=
\nabla \mathbf{U}
=
\begin{bmatrix}
\nabla \rho \\
\nabla(\rho \mathbf{u}) \\
\nabla E
\end{bmatrix}
\]

The code comments describe this compactly as:

```cpp
// Conservative gradients S = grad(C), with C = (rho, rhoU, E).
```

In this comment, `C` is only a code-level placeholder for one conservative
field from \(\mathbf{U}\).  In the notation below, the same quantity is written
as \(U_\alpha\), a component or block of \(\mathbf{U}\).

---

## 3. Scalar auxiliary equation

Consider one conservative component or block \(U_\alpha\), where \(U_\alpha\)
may be \(\rho\), one component of \(\rho\mathbf{u}\), or \(E\).  DGFoam
estimates:

\[
\mathbf{S}_{U_\alpha}
=
\nabla U_\alpha
\]

Inside one cell \(\Omega_e\), the DG approximation is expanded as:

\[
U_{\alpha,h}(\mathbf{x})
=
\sum_j U_{\alpha,j}^e \phi_j^e(\mathbf{x})
\]

and the auxiliary gradient is also represented in the local polynomial space:

\[
\mathbf{S}_{U_\alpha,h}(\mathbf{x})
=
\sum_j \mathbf{S}_{U_\alpha,j}^e \phi_j^e(\mathbf{x})
\]

The defining relation is projected against each test function \(\phi_i^e\):

\[
\int_{\Omega_e}
\phi_i^e
\mathbf{S}_{U_\alpha,h}
\, d\Omega
=
\int_{\Omega_e}
\phi_i^e
\nabla U_{\alpha,h}
\, d\Omega
\]

After integration by parts:

\[
\int_{\Omega_e}
\phi_i^e
\mathbf{S}_{U_\alpha,h}
\, d\Omega
=
-
\int_{\Omega_e}
U_{\alpha,h}
\nabla \phi_i^e
\, d\Omega
+
\int_{\partial \Omega_e}
\phi_i^e
U_\alpha^*
\mathbf{n}
\, d\Gamma
\]

where \(U_\alpha^*\) is the LDG face trace used by the gradient equation.

---

## 4. Modal system

For each cell, the auxiliary equation has the form:

\[
\mathbf{M}^e
\mathbf{S}_{U_\alpha}^e
=
\mathbf{R}_{S,U_\alpha}^e
\]

with:

\[
\mathbf{R}_{S,U_\alpha}^e
=
-
\int_{\Omega_e}
U_{\alpha,h}
\nabla \boldsymbol{\phi}^e
\, d\Omega
+
\int_{\partial \Omega_e}
\boldsymbol{\phi}^e
U_\alpha^*
\mathbf{n}
\, d\Gamma
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}^e\) | Local DG mass matrix |
| \(\mathbf{S}_{U_\alpha}^e\) | Modal coefficients of \(\nabla U_\alpha\) in cell \(e\) |
| \(\mathbf{R}_{S,U_\alpha}^e\) | Auxiliary-gradient residual |
| \(\boldsymbol{\phi}^e\) | Vector of local basis/test functions |

This is the form implemented in `solveAuxiliaryEqn.H`:

\[
\mathbf{M}\mathbf{S}
=
-
\int_{\Omega}
U_\alpha \nabla \phi
\, dV
+
\int_{\partial\Omega}
\phi U_\alpha^* \mathbf{n}
\, dS
\]

The same projection is applied to `rho`, `rhoU`, and `E`, producing `SRho`,
`SRhoU`, and `SE`.

---

## 5. LDG face trace

The face trace \(U_\alpha^*\) provides the single value needed by the surface
term in the auxiliary equation.

For internal and processor faces, DGFoam uses a central LDG trace:

\[
U_\alpha^*
=
\frac{1}{2}
\left(
U_\alpha^-
+
U_\alpha^+
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(U_\alpha^-\) | Owner-side face value |
| \(U_\alpha^+\) | Neighbour-side or processor-side face value |

For physical boundary faces, the face trace is supplied by the boundary-condition
path.  In code, this value is available through the face middle state prepared
before the auxiliary residual is assembled.

Conceptually:

```text
internal face:
    U* = 0.5*(U- + U+)

boundary face:
    U* = boundary middle state
```

This choice lets the gradient projection use the same DG discontinuous solution
on both sides of an internal face while still respecting boundary-condition
states on domain boundaries.

---

## 6. Boundary conditions for the auxiliary equation

The auxiliary-gradient equation does not use the same boundary treatment as a
convective or diffusive numerical flux.

For a physical boundary face, DGFoam does not form \(U_\alpha^*\) by taking a
minus state, a plus state, and passing them through a flux solver.  Instead, the
boundary-condition update supplies the state that should appear directly in the
surface term of the auxiliary equation:

\[
U_\alpha^*
=
U_{\alpha,b}^{mid}
\]

so the boundary contribution is:

\[
\int_{\partial\Omega_e \cap \Gamma_b}
\phi_i^e
U_{\alpha,b}^{mid}
\mathbf{n}
\, d\Gamma
\]

This is different from the internal-face rule:

\[
U_\alpha^*
=
\frac{1}{2}
\left(
U_\alpha^-
+
U_\alpha^+
\right)
\]

The practical meaning is:

```text
internal or processor face:
    read U- and U+
    compute U* = 0.5*(U- + U+)

physical boundary face:
    read the BC-provided middle state
    use it directly as U*
```

In the base CPU solver, `stage.prepare(equations)` calls the application's
`updateBoundary(cellI)` hook before the auxiliary solve.  That update fills the conservative boundary traces for
`rho`, `rhoU`, and `E`, and the auxiliary residual later reads them from
`faceGaussField::midValues()`.

Therefore the LDG auxiliary equation applies boundary conditions through the
state in its projection surface term.  It is not selecting a separate
`dgFluxSolver`, and it is not computing a boundary numerical flux from a
left/right Riemann-style pair.

---

## 7. Cell-local solve

The auxiliary residual is assembled first.  DGFoam then solves the local mass
projection:

\[
\mathbf{S}_{U_\alpha}^e
=
\left(\mathbf{M}^e\right)^{-1}
\mathbf{R}_{S,U_\alpha}^e
\]

In the solver workflow:

1. `auxEqnResidual` assembles the weak LDG gradient equation.
2. Residual assembly writes directly into the `SRho`, `SRhoU`, and `SE` DoFs.
3. `dgMassProjection::solve(cellI, false)` applies diagonal inverse mass in
   place for all cells, deferring interpolation.
4. A separate all-cell pass interpolates retained Gauss storage, followed by
   conservative-gradient synchronization.
5. `SRhoU` and `SE` without persistent Gauss storage are evaluated through
   `gaussField(cellI)` at their consumers; processor-adjacent cells retain
   communication storage. Keep temporary handles alive during expression use.

The result is a DG representation of \(\nabla \mathbf{U}\) that can be evaluated
at cell Gauss points and face Gauss points during later residual assembly.

---

## 8. Primitive gradients derived from conservative gradients

The LDG auxiliary solve estimates conservative gradients.  It does not solve a
separate DG equation for every primitive gradient.

After `SRho`, `SRhoU`, and `SE` are available, DGFoam reconstructs the primitive
velocity gradient pointwise:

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

In code this derived field is `gradU`.

The thermophysical model then completes the chain rules for additional
thermodynamic gradients, for example:

\[
\nabla T,
\qquad
\nabla p
\]

through:

```cpp
thermo->updateGradient(cellI);
```

Thus the gradient pipeline is:

```text
rho, rhoU, E
    -> LDG auxiliary solve
SRho, SRhoU, SE
    -> pointwise conservative-to-primitive reconstruction
gradU
    -> thermophysical chain rules
gradT, gradp, ...
```

---

## 9. Position in one explicit stage

Within one explicit stage of `DGCompressibleFoam`, gradient estimation happens
after the conservative and primitive stage fields have been prepared and before
the flux residuals are assembled:

```text
prepare conservative and primitive stage fields
apply/update boundary states
solve LDG auxiliary gradients
reconstruct primitive and thermodynamic gradients
assemble flux and source residuals
advance conservative DoFs
```

This ordering ensures that the residual sees gradient fields consistent with the
current stage state \(\mathbf{U}\).

---

## 10. Implementation map

| Component | Role |
|---|---|
| `src/DGCore/compressible/NSFEqns/createNSFConservativeFields.H` | Creates `rho`, `rhoU`, `E`, and auxiliary fields `SRho`, `SRhoU`, `SE` |
| Application `solver/dgCompressibleEquations.C` | Implements the `updateGradients()` hook |
| `solveAuxiliaryEqn.H` | Drives the LDG auxiliary-gradient update |
| `solveConservativeGradientContext.H` | Projects core and registered additional conservative fields |
| `auxEqnResidual` | Assembles the weak gradient residual |
| `dgMassProjection` | Solves the local mass projection for auxiliary fields |
| `gradU` | Stores the pointwise primitive velocity gradient |
| `thermo->updateGradient()` | Reconstructs thermodynamic gradients from conservative gradients |

The key idea is that DGFoam computes gradients by solving the auxiliary relation
\(\mathbf{S} = \nabla \mathbf{U}\) in the DG space, rather than by directly
differentiating a globally continuous field.
