# Hypersonic Flow Over a Wedge

This validation case considers a rarefied hypersonic flow of argon over a flat wedge. The free-stream Mach number is \(M_\infty = 10\), and the reference Knudsen number is \(Kn = 0.01\). The case is intended to assess the ability of `DGCompressibleFoam` to reproduce shock formation, near-wall pressure loading, and rarefied-wall effects for a high-speed compressible flow.

The reference DSMC data used for comparison were provided by Lofthouse [1].

![Hypersonic wedge problem description](../images/validations/wedge_Kn0.01/Kn0.01_description.png)

## 1. Case Setup

The DGFoam case is located at:

```text
tutorials/DGCompressibleFoam/validations/wedge_Kn0.01
```

Two DGFoam configurations are included:

- `Kn0.01_DGFoam`: isothermal wall without velocity slip.
- `Kn0.01_DGFoam_MaxwellSlip`: isothermal wall with Maxwell velocity slip enabled.

The computational mesh used in the DGFoam simulations is shown below.

![DGFoam mesh for the wedge case](../images/validations/wedge_Kn0.01/Kn0.01_mesh.png)

### 2. Gas Model

Argon is treated as a perfect gas. The pressure, temperature, and density are related by the ideal-gas equation of state:

\[
p = \rho R T
\]

where \(R\) is the specific gas constant of argon. The dynamic viscosity is modelled using Sutherland's law:

\[
\mu = A_s \frac{\sqrt{T}}{1 + T_s/T}
\]

The thermophysical properties used in the case are:

| Property | Value |
| --- | ---: |
| Gas | Argon |
| Molecular weight | 39.95 g/mol |
| \(C_p\) | 518.7 J/kg/K |
| \(A_s\) | \(1.93 \times 10^{-6}\) Pa.s.K\(^{-1/2}\) |
| \(T_s\) | 142 K |
| Prandtl number | 0.67 |
| Equation of state | ideal gas |
| Transport model | Sutherland |

The initial and free-stream state is:

| Variable | Value |
| --- | ---: |
| \(p_\infty\) | 1.17 Pa |
| \(T_\infty\) | 200 K |
| \(U_\infty\) | (2636.3877, 0, 0) m/s |
| \(M_\infty\) | 10 |
| Wall temperature | 500 K |

### 3. Numerical Settings

The simulation uses a first-order DG polynomial approximation:

```text
pOrder 1;
```

The time integration scheme is `SSPRK4`. This explicit strong-stability-preserving Runge-Kutta method is suitable for transient shock-dominated compressible flow calculations.

The main DG flux settings are:

- Convective terms use the Lax-Friedrichs flux for mass, momentum, and energy. This flux is robust and stable for strong shocks, but it is also relatively diffusive.
- Diffusive terms use a central flux for momentum and energy. This is a simple symmetric choice for viscous flux evaluation.

The case also demonstrates that DGFoam can reuse OpenFOAM function objects. Here, the OpenFOAM `sets` function object is used as `sampleLine` to monitor the pressure distribution along the wedge surface. The sampled field is `p_Mean`, and the sampling line follows the wedge wall from the leading edge region toward the downstream end.

## 4. Boundary Conditions

The no-slip case uses the following boundary-condition setup:

| Patch | Boundary condition |
| --- | --- |
| `inlet` | `compressible::fixedValue` with free-stream pressure, temperature, and velocity |
| `outlet2` | `compressible::RiemannInvariantBC` with free-stream reference state |
| `outlet1` | `compressible::zeroGradient` with non-reflective treatment |
| `wall` | `compressible::isothermoWall` at 500 K |
| `symmetryBottom` | `compressible::symmetry` |
| `symmetryZ0` | `compressible::symmetry` |
| `symmetryZ05` | `compressible::symmetry` |

For rarefied gas flows, a classical no-slip wall condition is often not sufficient to describe the near-wall physics. When the Knudsen number is not negligible, gas molecules do not fully equilibrate with the wall at the continuum no-slip limit, and velocity slip and temperature jump may appear at the surface.

DGFoam supports rarefied-wall corrections through Maxwell velocity slip and Smoluchowski temperature jump options in the isothermal-wall boundary condition. The relevant wall entries are:

```text
enableUSlip     yes;
USlipModel      Maxwell;
USlipCoefficients
{
    accommodationCoeff 1;
    thermalCreep yes;
}

enableTJump     yes;
TJumpModel      Smoluchowski;
TJumpCoefficients
{
    accommodationCoeff 1;
    useThermoGamma yes;
}
```

In the `Kn0.01_DGFoam_MaxwellSlip` case, Maxwell velocity slip is enabled with an accommodation coefficient of 1. The `thermalCreep` option includes the tangential thermal-gradient contribution to the slip velocity. The Smoluchowski temperature-jump model is also enabled, with the accommodation coefficient set to 1 and the thermodynamic heat-capacity ratio used through `useThermoGamma`.

## 5. Results

### 5.1 Pressure Along the Wedge Surface

The wall-pressure distribution is compared with the DSMC reference data below.

![Pressure distribution along the wedge surface](../images/validations/wedge_Kn0.01/Kn0.01_pressureOnSurface.png)

Both DGFoam simulations capture the main pressure-loading trend along the wedge. The pressure rises strongly near the leading region because of the attached shock and then decreases downstream along the expanding surface direction. The no-slip result follows the general DSMC trend, but it is more constrained near the wall and tends to deviate more from the DSMC pressure level in the rarefied near-wall region.

The Maxwell-slip result gives a better physical representation of the \(Kn = 0.01\) regime. Allowing tangential velocity slip relaxes the wall constraint and improves the agreement with DSMC, especially in the downstream part of the wedge where rarefaction effects remain visible. This behavior is consistent with the expectation that slip-wall modelling should outperform a classical no-slip wall for transitional rarefied hypersonic flow.

### 5.2 Density Contours

The density contours from DGFoam are compared with the DSMC solution for the no-slip and slip-wall simulations.

![Density contour comparison for no-slip wall](../images/validations/wedge_Kn0.01/Kn0.01_compareRhoContour.png)

*Density contour comparison for the no-slip wall case.*

![Density contour comparison for Maxwell-slip wall](../images/validations/wedge_Kn0.01/Kn0.01_compareRhoContour_slip.png)

*Density contour comparison for the Maxwell-slip wall case.*

The shock shape predicted by DGFoam agrees well with the DSMC result for both the no-slip and Maxwell-slip cases. The attached shock angle and the global compression region are captured correctly, showing that the DG discretization and numerical fluxes reproduce the dominant hypersonic-flow structure.

The main difference is the sharpness of the shock. In the DGFoam results, the shock is more smeared than in the DSMC contour. This is mainly caused by the coarser DGFoam mesh used in the validation run and by the dissipative nature of the Lax-Friedrichs convective flux. A shock is a very thin physical and numerical feature; if the local mesh resolution across the shock is insufficient, the discontinuity is distributed over several cells.

![Example of shock smearing on a coarse mesh](../images/validations/wedge_Kn0.01/Kn0.01_exampleOfSmearShock.png)

The figure above illustrates this effect. The density jump is not represented as a perfectly sharp interface on the DGFoam mesh. Instead, the shock transition is spread over a finite number of elements. A finer mesh near the shock or a less dissipative shock-capturing flux would reduce this smearing.

## 6. Conclusion

This validation demonstrates that DGFoam can simulate rarefied hypersonic argon flow over a wedge and reproduce the principal DSMC flow features at \(M_\infty = 10\) and \(Kn = 0.01\). The solver captures the attached shock structure, the pressure rise near the leading region, and the downstream pressure decrease along the wedge surface.

The Maxwell-slip wall condition improves the comparison with DSMC relative to the classical no-slip wall, confirming that rarefied-wall modelling is important for this Knudsen-number regime. The remaining differences are mainly related to shock smearing caused by mesh resolution and the diffusive Lax-Friedrichs flux. Overall, the case provides a useful validation of DGFoam for hypersonic compressible flow with rarefaction effects.

## 6. References

[1] A. J. Lofthouse, *Nonequilibrium Hypersonic Aerothermodynamics Using the Direct Simulation Monte Carlo and Navier-Stokes Models*, Ph.D. dissertation, Department of Aerospace Engineering, University of Michigan, 2008.
