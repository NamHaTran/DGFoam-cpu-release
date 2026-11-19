# Time Integration

This page describes the explicit time-integration formulas used in DGFoam.

The conservative unknown advanced by `DGCompressibleFoam` is:

\[
\mathbf{U}
=
\begin{bmatrix}
\rho \\
\rho\mathbf{u} \\
E
\end{bmatrix}
\]

In the code, these blocks are stored as the registered DG fields:

| Mathematical field | Code field | Meaning |
|---|---|---|
| \(\rho\) | `rho` | Density |
| \(\rho\mathbf{u}\) | `rhoU` | Momentum |
| \(E\) | `E` | Total energy per unit volume |

Primitive fields such as \(p\), \(T\), and \(\mathbf{u}\) are reconstructed
from the conservative state.  They are not independently advanced by the time
scheme.

---

## 1. Semi-discrete DG system

For a conservation law with source term:

\[
\frac{\partial \mathbf{U}}{\partial t}
+
\nabla \cdot \mathbf{F}(\mathbf{U}, \nabla\mathbf{U})
=
\mathbf{Src}
\]

the DG spatial discretization gives:

\[
\mathbf{M}
\frac{d\mathbf{U}_h}{dt}
=
\mathbf{R}(\mathbf{U}_h, \mathbf{Src})
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{M}\) | DG mass matrix |
| \(\mathbf{U}_h\) | DG approximation of the conservative variables |
| \(\mathbf{Src}\) | Physical or model source term |
| \(\mathbf{R}(\mathbf{U}_h,\mathbf{Src})\) | DG residual from volume, surface, diffusive, and source terms |

For one cell \(\Omega_e\):

\[
\mathbf{M}^e
\frac{d\mathbf{U}^e}{dt}
=
\mathbf{R}^e(\mathbf{U}_h, \mathbf{Src})
\]

DGFoam applies explicit time schemes to the mass-projected residual:

\[
\mathbf{L}(\mathbf{U})
=
\mathbf{M}^{-1}
\mathbf{R}(\mathbf{U}, \mathbf{Src})
\]

so the semi-discrete ODE is written compactly as:

\[
\frac{d\mathbf{U}}{dt}
=
\mathbf{L}(\mathbf{U})
\]

In the implementation, the local inverse-mass operation uses the cell mass
matrix diagonal:

\[
\left[\mathbf{L}^e(\mathbf{U})\right]_i
=
\frac{R_i^e}{M_{ii}^e}
\]

and the time increment may be either global \(\Delta t\) or cell-local
\(\Delta t_e\).  The formulas below use \(\Delta t\); in local pseudo-time
stepping the same formulas are applied with \(\Delta t_e\).

---

## 2. Explicit Euler

Euler is the one-stage explicit method:

\[
\mathbf{U}^{n+1}
=
\mathbf{U}^{n}
+
\Delta t \mathbf{L}(\mathbf{U}^{n})
\]

It is first-order accurate in time.

| Scheme | Stages | Time order |
|---|---:|---:|
| `Euler` | 1 | 1 |

---

## 3. SSPRK2

DGFoam's `SSPRK2` scheme uses the two-stage Shu-Osher form:

\[
\mathbf{U}^{(1)}
=
\mathbf{U}^{n}
+
\Delta t \mathbf{L}(\mathbf{U}^{n})
\]

\[
\mathbf{U}^{n+1}
=
\frac{1}{2}\mathbf{U}^{n}
+
\frac{1}{2}
\left[
\mathbf{U}^{(1)}
+
\Delta t \mathbf{L}(\mathbf{U}^{(1)})
\right]
\]

Coefficient form:

| Stage | Convex combination | Residual coefficient |
|---:|---|---:|
| 1 | \(1\,\mathbf{U}^{n}\) | \(1\) |
| 2 | \(\frac{1}{2}\mathbf{U}^{n} + \frac{1}{2}\mathbf{U}^{(1)}\) | \(\frac{1}{2}\) |

| Scheme | Stages | Time order |
|---|---:|---:|
| `SSPRK2` | 2 | 2 |

---

## 4. SSPRK3

DGFoam's `SSPRK3` scheme uses the classical three-stage third-order SSPRK
method:

\[
\mathbf{U}^{(1)}
=
\mathbf{U}^{n}
+
\Delta t \mathbf{L}(\mathbf{U}^{n})
\]

\[
\mathbf{U}^{(2)}
=
\frac{3}{4}\mathbf{U}^{n}
+
\frac{1}{4}
\left[
\mathbf{U}^{(1)}
+
\Delta t \mathbf{L}(\mathbf{U}^{(1)})
\right]
\]

\[
\mathbf{U}^{n+1}
=
\frac{1}{3}\mathbf{U}^{n}
+
\frac{2}{3}
\left[
\mathbf{U}^{(2)}
+
\Delta t \mathbf{L}(\mathbf{U}^{(2)})
\right]
\]

Coefficient form:

| Stage | Convex combination | Residual coefficient |
|---:|---|---:|
| 1 | \(1\,\mathbf{U}^{n}\) | \(1\) |
| 2 | \(\frac{3}{4}\mathbf{U}^{n} + \frac{1}{4}\mathbf{U}^{(1)}\) | \(\frac{1}{4}\) |
| 3 | \(\frac{1}{3}\mathbf{U}^{n} + \frac{2}{3}\mathbf{U}^{(2)}\) | \(\frac{2}{3}\) |

| Scheme | Stages | Time order |
|---|---:|---:|
| `SSPRK3` | 3 | 3 |

---

## 5. Classical RK4

The `RK4` scheme is the classical four-stage fourth-order Runge-Kutta method.
Define:

\[
\mathbf{L}_1
=
\mathbf{L}(\mathbf{U}^{n})
\]

\[
\mathbf{L}_2
=
\mathbf{L}
\left(
\mathbf{U}^{n}
+
\frac{1}{2}\Delta t \mathbf{L}_1
\right)
\]

\[
\mathbf{L}_3
=
\mathbf{L}
\left(
\mathbf{U}^{n}
+
\frac{1}{2}\Delta t \mathbf{L}_2
\right)
\]

\[
\mathbf{L}_4
=
\mathbf{L}
\left(
\mathbf{U}^{n}
+
\Delta t \mathbf{L}_3
\right)
\]

The final update is:

\[
\mathbf{U}^{n+1}
=
\mathbf{U}^{n}
+
\frac{\Delta t}{6}
\left(
\mathbf{L}_1
+
2\mathbf{L}_2
+
2\mathbf{L}_3
+
\mathbf{L}_4
\right)
\]

Butcher tableau:

\[
\begin{array}{c|cccc}
0   & 0   & 0   & 0   & 0 \\
\frac{1}{2} & \frac{1}{2} & 0   & 0   & 0 \\
\frac{1}{2} & 0   & \frac{1}{2} & 0   & 0 \\
1   & 0   & 0   & 1   & 0 \\
\hline
    & \frac{1}{6} & \frac{1}{3} & \frac{1}{3} & \frac{1}{6}
\end{array}
\]

| Scheme | Stages | Time order |
|---|---:|---:|
| `RK4` | 4 | 4 |

---

## 6. SSPRK4

DGFoam's `SSPRK4` is a five-stage fourth-order SSP Runge-Kutta scheme.  The
implementation stores intermediate states and applies the following
coefficients.

First stage:

\[
\mathbf{U}^{(1)}
=
\mathbf{U}^{n}
+
0.391752226571890 \Delta t \mathbf{L}(\mathbf{U}^{n})
\]

Second stage:

\[
\mathbf{U}^{(2)}
=
0.444370493651235\mathbf{U}^{n}
+
0.555629506348765\mathbf{U}^{(1)}
+
0.368410593050371\Delta t \mathbf{L}(\mathbf{U}^{(1)})
\]

Third stage:

\[
\mathbf{U}^{(3)}
=
0.620101851488403\mathbf{U}^{n}
+
0.379898148511597\mathbf{U}^{(2)}
+
0.251891774247377\Delta t \mathbf{L}(\mathbf{U}^{(2)})
\]

Fourth stage:

\[
\mathbf{U}^{(4)}
=
0.178079954393132\mathbf{U}^{n}
+
0.821920045606868\mathbf{U}^{(3)}
+
0.544974750228521\Delta t \mathbf{L}(\mathbf{U}^{(3)})
\]

Final stage:

\[
\begin{aligned}
\mathbf{U}^{n+1}
=&
0.517231671970585\mathbf{U}^{(2)}
+
0.096059710526147\mathbf{U}^{(3)}
\\
&+
0.063692468666290\Delta t \mathbf{L}(\mathbf{U}^{(3)})
+
0.386708617503269\mathbf{U}^{(4)}
\\
&+
0.226007483236906\Delta t \mathbf{L}(\mathbf{U}^{(4)})
\end{aligned}
\]

Coefficient form:

| Stage | State coefficients | Residual coefficient |
|---:|---|---:|
| 1 | \(1\,\mathbf{U}^{n}\) | \(0.391752226571890\) |
| 2 | \(0.444370493651235\mathbf{U}^{n} + 0.555629506348765\mathbf{U}^{(1)}\) | \(0.368410593050371\) |
| 3 | \(0.620101851488403\mathbf{U}^{n} + 0.379898148511597\mathbf{U}^{(2)}\) | \(0.251891774247377\) |
| 4 | \(0.178079954393132\mathbf{U}^{n} + 0.821920045606868\mathbf{U}^{(3)}\) | \(0.544974750228521\) |
| 5 | \(0.517231671970585\mathbf{U}^{(2)} + 0.096059710526147\mathbf{U}^{(3)} + 0.386708617503269\mathbf{U}^{(4)}\) | \(0.063692468666290\mathbf{L}(\mathbf{U}^{(3)}) + 0.226007483236906\mathbf{L}(\mathbf{U}^{(4)})\) |

| Scheme | Stages | Time order |
|---|---:|---:|
| `SSPRK4` | 5 | 4 |

---

## 7. Source term in the residual

The source term is written as \(\mathbf{Src}\).  In the weak DG residual, its
cell contribution has the form:

\[
\mathbf{R}_{Src}^{e}
=
\int_{\Omega_e}
\boldsymbol{\phi}^{e}
\mathbf{Src}
\, d\Omega
\]

The full residual used by time integration is:

\[
\mathbf{R}
=
\mathbf{R}_{c}
+
\mathbf{R}_{d}
+
\mathbf{R}_{Src}
\]

where:

| Symbol | Meaning |
|---|---|
| \(\mathbf{R}_{c}\) | Convective residual contribution |
| \(\mathbf{R}_{d}\) | Diffusive residual contribution |
| \(\mathbf{R}_{Src}\) | Source residual contribution |

Thus every stage evaluates:

\[
\mathbf{L}^{(s)}
=
\mathbf{M}^{-1}
\mathbf{R}
\left(
\mathbf{U}^{(s)},
\mathbf{Src}^{(s)}
\right)
\]

If the source depends on the solution, it is evaluated from the current stage
state.

---

## 8. Solver workflow summary

The base CPU solver uses `dgCompressibleStage` and `dgCompressibleRunControl`
from `src/DGCore/compressible/solver/`, with application equation hooks and
`dgTimeDiscretization`. The GPU equivalents live in
`gSrc/DGCore/compressible/solver/`; mathematical equations stay in the
application adapters/kernels.  Conceptually, one time step is:

```text
save U^n

for each explicit stage:
    make primitive, boundary, and auxiliary-gradient data consistent
    assemble R(U, Src)
    apply the selected stage formula
    rebuild derived fields after U changes

write U^{n+1}
```

The important separation is:

| Layer | Responsibility |
|---|---|
| Residual assembly | Computes \(\mathbf{R}(\mathbf{U},\mathbf{Src})\) from the current stage state |
| Time scheme | Applies Euler, RK, or SSPRK coefficients to update \(\mathbf{U}\) |

---

## 9. Runtime selection

The time scheme is selected from `system/dgSchemes`:

```text
ddtSchemes
{
    scheme SSPRK3;
}
```

Available explicit schemes include:

| Dictionary name | Class |
|---|---|
| `Euler` | `dgEulerTimeScheme` |
| `RK4` | `dgRK4TimeScheme` |
| `SSPRK2` | `dgSSPRK2TimeScheme` |
| `SSPRK3` | `dgSSPRK3TimeScheme` |
| `SSPRK4` | `dgSSPRK4TimeScheme` |

All registered conservative fields use the same selected time scheme.
