# Numerical Flux

This page describes the role of numerical fluxes in DGFoam.

In a Discontinuous Galerkin method, the solution is discontinuous between neighbouring cells.  
Therefore, a unique physical flux cannot be obtained directly from one continuous state at a face.

Instead, DGFoam computes a **numerical flux** from the two face states:

\[
\mathbf{U}^{-}
\quad \text{and} \quad
\mathbf{U}^{+}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{U}^{-}\) | Minus state, usually the owner-cell side |
| \(\mathbf{U}^{+}\) | Plus state, usually the neighbour-cell or boundary side |
| \(\mathbf{n}\) | Unit normal vector on the face |
| \(\mathbf{F}^{*}\) | Numerical flux |

The numerical flux is a key part of the surface integral in the DG weak form.

---

## 1. Numerical flux in the DG weak form

For a conservation law:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}
=
\mathbf{Src}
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
\mathbf{F}(\mathbf{U}) \cdot \mathbf{n}
\quad
\rightarrow
\quad
\mathbf{F}^{*}(\mathbf{U}^{-}, \mathbf{U}^{+}, \mathbf{n})
\]

This replacement is necessary because the DG solution has two possible values on an internal face:

\[
\mathbf{U}^{-}
\ne
\mathbf{U}^{+}
\]

The numerical flux has two main purposes:

1. couple neighbouring cells,
2. provide stable information transfer across faces.

---

## 2. Minus and plus states

For an internal face, DGFoam follows the common DG convention:

\[
\mathbf{U}^{-}
=
\text{owner-side state}
\]

\[
\mathbf{U}^{+}
=
\text{neighbour-side state}
\]

For a boundary face, there is no neighbour cell.  
In that case, the plus state is constructed from the boundary condition:

\[
\mathbf{U}^{+}
=
\mathbf{U}^{+}_{b}
\]

where:

\[
\mathbf{U}^{+}_{b}
=
\mathcal{B}(\mathbf{U}^{-})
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
\mathbf{U}^{-},
\mathbf{U}^{+},
\mathbf{n}
)
\]

The diffusive numerical flux is generally written as:

\[
\mathbf{F}_{v}^{*}
=
\mathbf{F}_{v}^{*}
(
\mathbf{U}^{-},
\mathbf{U}^{+},
\nabla \mathbf{U}^{-},
\nabla \mathbf{U}^{+},
\mathbf{n}
)
\]

The exact form depends on the selected flux solver and the PDE term being assembled.

---

## 4. Convective flux for compressible flow

For the compressible Euler or Navier-Stokes equations, the convective flux in the normal direction is:

\[
\mathbf{F}_{c}(\mathbf{U}) \cdot \mathbf{n}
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
\mathbf{U}^{-},
\mathbf{U}^{+},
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
\mathbf{F}_{c}(\mathbf{U}^{-})
+
\mathbf{F}_{c}(\mathbf{U}^{+})
\right]
\]

For the normal flux:

\[
\mathbf{F}_{central}^{*} \cdot \mathbf{n}
=
\frac{1}{2}
\left[
\mathbf{F}_{c}(\mathbf{U}^{-})\cdot\mathbf{n}
+
\mathbf{F}_{c}(\mathbf{U}^{+})\cdot\mathbf{n}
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
\mathbf{F}_{c}(\mathbf{U}^{-})
+
\mathbf{F}_{c}(\mathbf{U}^{+})
\right]
-
\frac{1}{2}
\lambda_{\max}
\left(
\mathbf{U}^{+}
-
\mathbf{U}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\lambda_{\max}\) | Maximum wave-speed estimate at the face |
| \(\mathbf{U}^{+}-\mathbf{U}^{-}\) | Jump in conservative variables |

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
\mathbf{U}^{+}
-
\mathbf{U}^{-}
\right)
\]

adds upwind stabilization.

This type of flux is robust and simple, but it can be more dissipative than contact-resolving schemes.

---

## 7. Contact-resolving approximate Riemann solvers

For compressible flows, contact waves are important in shock-tube problems, shear layers, and many compressible-flow benchmarks.

DGFoam includes contact-resolving approximate Riemann-solver families such as AUSM, HLLC, HLLE, and Roe. These solvers are designed to provide better wave-resolution properties than a purely central or scalar-dissipation flux.

### 7.1 Face-local notation

Most compressible Riemann solvers are written in a one-dimensional coordinate system aligned with the face normal. For each side \(K=L,R\):

\[
\mathbf{V}_K
=
\begin{bmatrix}
\rho_K \\
\rho_K u_K \\
\rho_K v_K \\
\rho_K w_K \\
E_K
\end{bmatrix},
\quad
u_K=\mathbf{u}_K\cdot\mathbf{n}
\]

\[
\mathbf{f}_K
=
\begin{bmatrix}
\rho_K u_K \\
\rho_K u_K^2+p_K \\
\rho_K u_K v_K \\
\rho_K u_K w_K \\
u_K(E_K+p_K)
\end{bmatrix}
\]

where \(u_K\) is the normal velocity and \(v_K,w_K\) are tangential velocity components in the face-local frame. After computing the local flux, DGFoam rotates the momentum component back to Cartesian coordinates.

### 7.2 AUSM

The AUSM family splits the Euler flux into an advective Mach-number part and a pressure part. DGFoam exposes this as the `AUSM` solver with variants `AUSM0`, `AUSM1`, `AUSM2`, and `AUSM3`.

Define:

\[
c_A=\frac{1}{2}(a_L+a_R),
\quad
M_L=\frac{u_L}{c_A},
\quad
M_R=\frac{u_R}{c_A}
\]

The split Mach functions used by the implementation are:

\[
M_1^{\pm}(M)
=
\frac{1}{2}(M \pm |M|)
\]

\[
M_2^{+}(M)
=
\frac{1}{4}(M+1)^2,
\quad
M_2^{-}(M)
=
-\frac{1}{4}(M-1)^2
\]

\[
M_4^{\pm}(M)
=
\begin{cases}
M_1^{\pm}(M), & |M|\ge 1, \\
M_2^{+}(M)\left[1-16\beta M_2^{-}(M)\right], & |M|<1,\ +, \\
M_2^{-}(M)\left[1+16\beta M_2^{+}(M)\right], & |M|<1,\ -
\end{cases}
\]

The pressure split is:

\[
P_5^{\pm}(M)
=
\begin{cases}
\dfrac{1}{M\pm\epsilon}M_1^{\pm}(M), & |M|\ge 1, \\
M_2^{+}(M)\left[(2-M)-16\alpha M M_2^{-}(M)\right], & |M|<1,\ +, \\
M_2^{-}(M)\left[(-2-M)+16\alpha M M_2^{+}(M)\right], & |M|<1,\ -
\end{cases}
\]

The interface Mach number and pressure are:

\[
\bar{M}
=
M_4^{+}(M_L)
+
M_4^{-}(M_R)
+
M_p
\]

\[
\bar{p}
=
p_L P_5^{+}(M_L)
+
p_R P_5^{-}(M_R)
+
p_u
\]

where \(M_p\) is the optional pressure-difference Mach correction and \(p_u\) is the optional velocity-difference pressure correction used by the selected AUSM variant.

The final flux is upwinded by the sign of \(\bar{M}\):

\[
\mathbf{f}_{AUSM}^{*}
=
\begin{cases}
\begin{bmatrix}
c_A\bar{M}\rho_L \\
c_A\bar{M}\rho_L u_L+\bar{p} \\
c_A\bar{M}\rho_L v_L \\
c_A\bar{M}\rho_L w_L \\
c_A\bar{M}(E_L+p_L)
\end{bmatrix},
& \bar{M}\ge 0, \\
\begin{bmatrix}
c_A\bar{M}\rho_R \\
c_A\bar{M}\rho_R u_R+\bar{p} \\
c_A\bar{M}\rho_R v_R \\
c_A\bar{M}\rho_R w_R \\
c_A\bar{M}(E_R+p_R)
\end{bmatrix},
& \bar{M}<0.
\end{cases}
\]

If the input state is non-physical or the split state is non-finite, the implementation falls back to a local Rusanov flux.

### 7.3 HLLE

HLLE uses only the two bounding signal speeds \(S_L\) and \(S_R\). It is robust, but it does not explicitly restore the contact wave.

\[
\mathbf{f}_{HLLE}^{*}
=
\begin{cases}
\mathbf{f}_L, & S_L \ge 0, \\
\mathbf{f}_R, & S_R \le 0, \\
\dfrac{
S_R\mathbf{f}_L
-
S_L\mathbf{f}_R
+
S_LS_R(\mathbf{V}_R-\mathbf{V}_L)
}{S_R-S_L},
& S_L < 0 < S_R.
\end{cases}
\]

DGFoam supports Davis and Roe-Einfeldt estimates for \(S_L,S_R\). A common Davis form is:

\[
S_L=\min(u_L-a_L,\ u_R-a_R),
\quad
S_R=\max(u_L+a_L,\ u_R+a_R)
\]

### 7.4 HLLC

HLLC restores the contact wave by adding the middle wave speed \(S_*\). DGFoam computes:

\[
S_*
=
\frac{
p_R-p_L
+
\rho_L u_L(S_L-u_L)
-
\rho_R u_R(S_R-u_R)
}{
\rho_L(S_L-u_L)
-
\rho_R(S_R-u_R)
}
\]

For \(K=L,R\), define:

\[
C_K
=
\rho_K
\frac{S_K-u_K}{S_K-S_*}
\]

The HLLC star state can be written in face-local variables as:

\[
\mathbf{V}_{K*}
=
C_K
\begin{bmatrix}
1 \\
S_* \\
v_K \\
w_K \\
\dfrac{E_K}{\rho_K}
+
(S_*-u_K)
\left[
S_*+\dfrac{p_K}{\rho_K(S_K-u_K)}
\right]
\end{bmatrix}
\]

and the star flux is:

\[
\mathbf{f}_{K*}
=
\mathbf{f}_K
+
S_K
\left(
\mathbf{V}_{K*}
-
\mathbf{V}_K
\right)
\]

The selected HLLC flux is:

\[
\mathbf{f}_{HLLC}^{*}
=
\begin{cases}
\mathbf{f}_L, & S_L\ge 0, \\
\mathbf{f}_{L*}, & S_L\le 0\le S_*, \\
\mathbf{f}_{R*}, & S_*\le 0\le S_R, \\
\mathbf{f}_R, & S_R\le 0.
\end{cases}
\]

### 7.5 Roe

Roe's solver linearizes the Euler system with density-weighted averages. Define:

\[
\tilde{u}
=
\frac{\sqrt{\rho_L}u_L+\sqrt{\rho_R}u_R}
{\sqrt{\rho_L}+\sqrt{\rho_R}},
\quad
\tilde{v}
=
\frac{\sqrt{\rho_L}v_L+\sqrt{\rho_R}v_R}
{\sqrt{\rho_L}+\sqrt{\rho_R}}
\]

\[
\tilde{w}
=
\frac{\sqrt{\rho_L}w_L+\sqrt{\rho_R}w_R}
{\sqrt{\rho_L}+\sqrt{\rho_R}},
\quad
\tilde{H}
=
\frac{\sqrt{\rho_L}H_L+\sqrt{\rho_R}H_R}
{\sqrt{\rho_L}+\sqrt{\rho_R}}
\]

\[
\tilde{a}
=
\sqrt{
(\gamma-1)
\left[
\tilde{H}
-
\frac{1}{2}
(\tilde{u}^2+\tilde{v}^2+\tilde{w}^2)
\right]
}
\]

The Roe flux is:

\[
\mathbf{f}_{Roe}^{*}
=
\frac{1}{2}
\left(
\mathbf{f}_L+\mathbf{f}_R
\right)
-
\frac{1}{2}
\sum_{m=1}^{5}
\alpha_m
|\lambda_m|
\mathbf{r}_m
\]

with eigenvalues:

\[
\lambda
=
\left[
\tilde{u}-\tilde{a},
\tilde{u},
\tilde{u},
\tilde{u},
\tilde{u}+\tilde{a}
\right]
\]

where \(\alpha_m\) are wave strengths obtained by decomposing
\(\mathbf{V}_R-\mathbf{V}_L\) in the Roe eigenvector basis \(\mathbf{r}_m\). This is the least diffusive of the listed approximate solvers, but it is less robust near non-physical states than HLLE.

---

## 8. Exact Riemann flux solver

DGFoam also contains an exact Toro-type Riemann flux solver. It solves the local Euler Riemann problem in the face-normal direction, then reconstructs the Cartesian flux.

### 8.1 Local Riemann problem

Conceptually, an exact Riemann solver computes the interface flux by solving the one-dimensional Riemann problem normal to the face:

\[
\mathbf{U}(x,0)
=
\begin{cases}
\mathbf{U}^{-}, & x < 0 \\
\mathbf{U}^{+}, & x > 0
\end{cases}
\]

The local primitive states are:

\[
(\rho_L,u_L,v_L,w_L,p_L),
\quad
(\rho_R,u_R,v_R,w_R,p_R)
\]

### 8.2 Star pressure and star velocity

Toro's method solves the nonlinear pressure equation:

\[
f_L(p_*)+f_R(p_*)+u_R-u_L=0
\]

using Newton iteration:

\[
p_*^{(k+1)}
=
p_*^{(k)}
-
\frac{
f_L(p_*^{(k)})+f_R(p_*^{(k)})+u_R-u_L
}{
f'_L(p_*^{(k)})+f'_R(p_*^{(k)})
}
\]

After \(p_*\) is found, the star-region velocity is:

\[
u_*
=
\frac{1}{2}
\left(
u_L+u_R+f_R(p_*)-f_L(p_*)
\right)
\]

### 8.3 Interface sampling and flux

The exact solver samples the self-similar solution at the interface:

\[
\mathbf{V}_*
=
\mathbf{V}(\xi=0),
\quad
\xi=\frac{x}{t}
\]

The sampled state gives:

\[
E_*
=
\frac{p_*}{\gamma-1}
+
\frac{1}{2}\rho_*
\left(
u_*^2+v_*^2+w_*^2
\right)
\]

The exact interface flux is:

\[
\mathbf{f}_{Exact}^{*}
=
\begin{bmatrix}
\rho_*u_* \\
\rho_*u_*^2+p_* \\
\rho_*u_*v_* \\
\rho_*u_*w_* \\
u_*(E_*+p_*)
\end{bmatrix}
\]

The local momentum flux is rotated back to Cartesian form before being stored in the face flux field.

### 8.4 Fallbacks

Exact Riemann solvers are useful for verification and one-dimensional benchmark problems, but they are usually more expensive than approximate solvers. In DGFoam, `ExactToro` falls back to a local Rusanov flux if the vacuum criterion is triggered or the Newton solve does not converge.

---

## 9. Diffusive numerical flux

Diffusive terms require gradients.

For a diffusion-type flux:

\[
\mathbf{F}_{v}
=
\mathbf{F}_{v}(\mathbf{U}, \nabla \mathbf{U})
\]

a DG method needs a stable face treatment for:

\[
\mathbf{U}^{-},
\quad
\mathbf{U}^{+},
\quad
\nabla \mathbf{U}^{-},
\quad
\nabla \mathbf{U}^{+}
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
\mathbf{U}^{+}
-
\mathbf{U}^{-}
\right)
\]

where:

| Symbol | Meaning |
|---|---|
| \(\sigma\) | Penalty coefficient |
| \(\mathbf{U}^{+}-\mathbf{U}^{-}\) | Jump across the face |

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
\mathbf{U}^{-}_{f,g}
\]

\[
\mathbf{U}^{+}_{f,g}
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
\mathbf{U}^{-},
\mathbf{U}^{+},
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
\mathbf{U}^{-},
\mathbf{U}^{+},
\mathbf{n}
)
\]

For diffusive terms:

\[
\mathbf{F}_{v}^{*}
=
\mathbf{F}_{v}^{*}
(
\mathbf{U}^{-},
\mathbf{U}^{+},
\nabla\mathbf{U}^{-},
\nabla\mathbf{U}^{+},
\mathbf{n}
)
\]

In DGFoam, this functionality is organized into built-in flux-solver classes so that the main solver can stay focused on the global solution workflow.
