# Thermal Physical Models

DGFoam fluid properties are set in:

```text
constant/thermophysicalProperties
```

This dictionary defines the thermodynamic closure, equation of state, transport law, and energy interpretation used by compressible solvers such as `DGCompressibleFoam`. The solver reads this file when it creates the `dgThermoConservative` object, then uses the selected models to reconstruct primitive variables and material properties from the conservative fields.

A typical ideal-gas setup is:

```text
dgThermo
{
    type            rhoBasedConservative;
    transport       Sutherland;
    thermo          constantCp;
    equationOfState idealGas;
    energy          sensibleInternalEnergy;
    selfDiffusion   false;
}

mixture
{
    specie
    {
        molWeight   28.97;
    }

    thermodynamics
    {
        Cp          1004.5;
    }

    transport
    {
        As          1.458e-06;
        S           110.4;
        Pr          0.72;
    }
}
```

The `dgThermo` subdictionary selects the model chain. The `mixture` subdictionary provides the coefficients required by those selected models.

---

## 1. `dgThermo` Entries

| Entry | Type | Required | Meaning |
|---|---|---|---|
| `type` | word | yes | top-level conservative thermophysical model |
| `transport` | word | yes | transport law for viscosity, conductivity, and Prandtl number |
| `thermo` | word | yes | caloric thermodynamic law |
| `equationOfState` | word | yes | pressure-density-temperature closure |
| `energy` | word | yes | stored thermodynamic energy model |
| `selfDiffusion` | bool | no | enable self-diffusion terms; default is `false` |

If `selfDiffusion` is enabled, the case must also provide:

```text
mixture
{
    selfDiffusion
    {
        D0  1.0;
    }
}
```

---

## 2. Available Models

These are the currently available thermal physical models:

| Category | Model | Purpose |
|---|---|---|
| Conservative thermo | `rhoBasedConservative` | Density-based conservative thermophysical reconstruction from `rho`, `rhoU`, and `E` |
| Equation of state | `idealGas` | Ideal-gas equation of state |
| Equation of state | `pengRobinson` | Peng-Robinson real-gas equation of state |
| Thermo law | `constantCp` | Constant heat-capacity thermodynamic law |
| Transport law | `Sutherland` | Sutherland-law viscosity with constant Prandtl number |
| Transport law | `powerVHS` | Variable-Hard-Sphere power-law transport model |
| Transport law | `constant` | Constant dynamic viscosity and Prandtl number |
| Energy model | `sensibleInternalEnergy` | Sensible internal-energy formulation |

At present, `rhoBasedConservative` supports internal-energy-based energy models. Real-gas equation-of-state support is available through `pengRobinson` with `constantCp`.

---

## 3. Conservative Thermo Model

### 3.1 `rhoBasedConservative`

`rhoBasedConservative` is the active conservative thermophysical model used by `DGCompressibleFoam`. It reconstructs velocity, pressure, temperature, speed of sound, viscosity, and thermal conductivity from the conservative fields.

```text
dgThermo
{
    type            rhoBasedConservative;
    transport       Sutherland;
    thermo          constantCp;
    equationOfState idealGas;
    energy          sensibleInternalEnergy;
}
```

The selected submodels must be compatible. Common combinations are:

| Case type | `equationOfState` | `thermo` | `transport` | `energy` |
|---|---|---|---|---|
| Ideal gas | `idealGas` | `constantCp` | `Sutherland` | `sensibleInternalEnergy` |
| Rarefied-gas transport | `idealGas` | `constantCp` | `powerVHS` | `sensibleInternalEnergy` |
| Real gas | `pengRobinson` | `constantCp` | `Sutherland` or `powerVHS` | `sensibleInternalEnergy` |

---

## 4. Equation of State Models

### 4.1 `idealGas`

Uses the ideal-gas relation with the gas constant computed from molecular weight.

```text
dgThermo
{
    equationOfState idealGas;
}

mixture
{
    specie
    {
        molWeight   28.97;
    }
}
```

| Entry | Subdictionary | Required | Meaning |
|---|---|---|---|
| `molWeight` | `mixture/specie` | yes | molecular weight |

### 4.2 `pengRobinson`

Uses a Peng-Robinson real-gas equation of state. It requires molecular weight, a reference ideal-gas heat capacity, and critical-property data.

```text
dgThermo
{
    equationOfState pengRobinson;
}

mixture
{
    specie
    {
        molWeight   44.01;
    }

    thermodynamics
    {
        Cp          846.0;
    }

    equationOfState
    {
        Tcrit           304.13;
        Pcrit           7.3773e6;
        AcentricFactor  0.22394;
    }
}
```

| Entry | Subdictionary | Required | Meaning |
|---|---|---|---|
| `molWeight` | `mixture/specie` | yes | molecular weight |
| `Cp` | `mixture/thermodynamics` | yes | reference ideal-gas heat capacity |
| `Tcrit` or `Tc` | `mixture/equationOfState` | yes | critical temperature |
| `Pcrit` or `Pc` | `mixture/equationOfState` | yes | critical pressure |
| `AcentricFactor` or `omega` | `mixture/equationOfState` | yes | acentric factor |

---

## 5. Thermo Law Models

### 5.1 `constantCp`

Uses constant heat capacity. The model computes `Cv` and `gamma` from `Cp` and the gas constant.

```text
dgThermo
{
    thermo          constantCp;
}

mixture
{
    specie
    {
        molWeight   28.97;
    }

    thermodynamics
    {
        Cp          1004.5;
    }
}
```

| Entry | Subdictionary | Required | Meaning |
|---|---|---|---|
| `molWeight` | `mixture/specie` | yes | molecular weight used to compute the gas constant |
| `Cp` | `mixture/thermodynamics` | yes | constant heat capacity at constant pressure |

---

## 6. Transport Models

### 6.1 `Sutherland`

Uses Sutherland's law for dynamic viscosity and a constant Prandtl number for thermal conductivity.

```text
dgThermo
{
    transport       Sutherland;
}

mixture
{
    transport
    {
        As          1.458e-06;
        S           110.4;
        Pr          0.72;
    }
}
```

| Entry | Subdictionary | Required | Meaning |
|---|---|---|---|
| `As` | `mixture/transport` | yes | Sutherland viscosity coefficient |
| `S` or `Ts` | `mixture/transport` | yes | Sutherland temperature |
| `Pr` | `mixture/transport` | yes | Prandtl number |

### 6.2 `powerVHS`

Uses a Variable-Hard-Sphere power law for viscosity and a constant Prandtl number for thermal conductivity.

```text
dgThermo
{
    transport       powerVHS;
}

mixture
{
    transport
    {
        molMass     28.97;
        dRef        4.17e-10;
        TRef        273.0;
        omega       0.74;
        Pr          0.72;
        kB          1.380649e-23;
        NA          6.02214076e23;
    }
}
```

| Entry | Subdictionary | Required | Meaning |
|---|---|---|---|
| `molMass` | `mixture/transport` | yes | molecular mass used by the VHS formulation |
| `dRef` | `mixture/transport` | yes | reference molecular diameter |
| `TRef` | `mixture/transport` | yes | reference temperature |
| `omega` | `mixture/transport` | yes | viscosity-temperature exponent |
| `Pr` | `mixture/transport` | yes | Prandtl number |
| `kB` | `mixture/transport` | yes | Boltzmann constant |
| `NA` | `mixture/transport` | yes | Avogadro constant |

### 6.3 `constant`

The runtime name is `constant`; its CPU class is `constantTransport`.
It uses constant dynamic viscosity and Prandtl number, with
`kappa = mu*Cp(T)/Pr`:

```foam
dgThermo
{
    transport constant;
}

mixture
{
    transport
    {
        mu  1.8e-5;
        Pr  0.72;
    }
}
```

Both entries are required. `mu` must be nonnegative and `Pr` strictly positive.
This model is registered for CPU and GPU in the shared thermo manifest.

---

## 7. Energy Model

### 7.1 `sensibleInternalEnergy`

Uses sensible internal energy as the thermodynamic energy variable. This is the energy model currently expected by `rhoBasedConservative`.

```text
dgThermo
{
    energy          sensibleInternalEnergy;
}
```

This model has no additional input entries beyond the selected thermo law and equation of state.

---

## 8. Consistency Checks

When preparing a case, check that:

- `constant/thermophysicalProperties` contains both `dgThermo` and `mixture`.
- The `dgThermo` model names match the available models listed above.
- The conservative initial fields in `0/` are consistent with the selected equation of state and heat capacity.
- The primitive state in `constant/boundaryConditions` uses the same fluid model as `constant/thermophysicalProperties`.
- `Cp` and `molWeight` give a positive `Cv = Cp - R`.
- Transport coefficients satisfy their model bounds; `constant` permits zero viscosity.

## 9. CPU/GPU model architecture

CPU models parse dictionaries, validate compatibility and pack coefficients.
`src/thermophysicalModels/modelIds/thermoModelManifest.H` assigns shared
family/model identities and GPU capabilities. `gpuThermoPhysicInterface`
validates and uploads selected configurations and supported-model tables.

Device policies live in `gSrc/thermophysicalModels/`. A selected conservative
policy owns the full reconstruction procedure and calls EOS, caloric,
transport and energy operations through their independent family dispatch.
Kernels specialize on the conservative procedure rather than every Cartesian
combination of submodels. Host runtime-selected objects are not passed to CUDA.

The GPU update interpolates conservative DoFs before reconstructing Gauss
values. Gradient reconstruction reads projected `SRho`, `SRhoU` and `SE`
DoFs and writes primitive gradients; `SRhoU` and `SE` do not need persistent
Gauss storage. See [the model extension guide](../cpu-gpu-communication/add-thermophysical-model-family-and-model.md).
